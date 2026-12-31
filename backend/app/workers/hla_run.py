"""Detached worker: one case's HLA typing (`python -m app.workers.hla_run RUN_ID`)."""
from __future__ import annotations

import os
import shutil
import signal
import subprocess
import sys
import threading
import time
import traceback
from datetime import datetime, timedelta, timezone
from pathlib import Path

from ..services import hla, job_host

TAIPEI = timezone(timedelta(hours=8))   # hosts run in UTC


class Cancelled(Exception):
    pass


class Worker:
    def __init__(self, run_id: str):
        self.run_id = run_id
        self.directory = hla.job_dir(run_id)
        self.job = hla.read_json(self.directory / "state.json")
        if not self.job:
            raise RuntimeError(f"HLA job not found: {run_id}")
        self.job["pid"] = os.getpid()
        self.work = self.directory / "work"
        self._lock = threading.Lock()
        self._stop = threading.Event()

    def save(self, **extra) -> None:
        with self._lock:
            self.job.update(updated=time.time(), **extra)
            hla.atomic_json(self.directory / "state.json", self.job)

    def beat(self) -> None:
        while not self._stop.wait(15):
            self.save()

    def check_cancel(self) -> None:
        if (self.directory / "cancel").exists():
            raise Cancelled("使用者已終止")

    def step(self, name: str) -> None:
        self.check_cancel()
        print(f"[hla] {hla.STEPS[name]} [{datetime.now(TAIPEI):%Y-%m-%d %H:%M:%S}]", flush=True)
        self.save(step=name, status="running")

    def run(self, argv: list[str]) -> None:
        self.check_cancel()
        proc = subprocess.Popen(argv, start_new_session=True, stdin=subprocess.DEVNULL)
        try:
            while proc.poll() is None:
                self.check_cancel()
                time.sleep(0.25)
        except BaseException:
            if proc.poll() is None:
                os.killpg(proc.pid, signal.SIGTERM)
                try:
                    proc.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
            raise
        if proc.returncode:
            raise RuntimeError(f"「{hla.STEPS.get(self.job['step'], self.job['step'])}」執行失敗（代碼 {proc.returncode}）")

    def execute(self) -> None:
        sid = self.job["sample_id"]
        wgs = self.job.get("test_type") != "WES"
        self.save(started=time.time())
        result = hla.type_bam(Path(self.job["bam_path"]), self.work, wgs=wgs,
                              run=self.run, step=self.step)
        result.update(sample_id=sid, test_type=self.job.get("test_type"), run_id=self.run_id,
                      source_vcf_path=self.job.get("source_vcf_path", ""), requested_by=self.job.get("requested_by", ""),
                      host=job_host.current(), completed_at=time.time(),
                      seconds=round(time.time() - self.job["started"]))
        self.step("publish")
        hla.publish(sid, result)
        self.save(status="completed", step="completed")


def main(run_id: str) -> int:
    worker = Worker(run_id)

    def interrupted(signum, frame):
        raise Cancelled("HLA 程式收到停止訊號")
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    worker.save()
    threading.Thread(target=worker.beat, daemon=True).start()
    try:
        with hla.slot(worker.check_cancel):
            worker.execute()
        return 0
    except Cancelled as exc:
        worker.save(status="cancelled", step="cancelled", error=str(exc))
        return 1
    except Exception as exc:
        traceback.print_exc()
        worker.save(status="failed", step="failed", error=str(exc))
        return 1
    finally:
        worker._stop.set()
        shutil.rmtree(worker.work, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1]))
