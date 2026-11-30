#!/usr/bin/env python3
"""Render and (optionally) install the ngs-ui systemd unit for DGM or DGX.

Default mode only PREVIEWS: it renders deploy/systemd/ngs-ui.service.in,
prints a diff against the installed unit, lists drop-ins that may override it,
and shows what would happen to the host settings file. Nothing is changed.

  --install   backs up the installed unit (*.bak-YYYYmmdd-HHMMSS), installs
              the rendered one, creates $NGS_UI_HOME/hosts/<host>.env from
              deploy/hosts/<host>.env.example when it does not exist yet
              (copying NGS_UI_EMR_CLIENT_ID from the running unit without
              printing it), and runs systemctl daemon-reload.
              It never restarts the service: run
              `sudo systemctl restart ngs-ui` yourself when ready.

Usage (on the host, as the service account; sudo asks for your password):
  python3 scripts/install_ngs_ui_service.py --host dgm
  python3 scripts/install_ngs_ui_service.py --host dgm --install
"""
from __future__ import annotations

import argparse
import datetime
import difflib
import getpass
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "deploy" / "systemd" / "ngs-ui.service.in"
UNIT_NAME = "ngs-ui.service"
UNIT_PATH = Path("/etc/systemd/system") / UNIT_NAME


def die(message: str) -> None:
    print("ERROR: " + message, file=sys.stderr)
    sys.exit(1)


def default_home() -> Path:
    if os.environ.get("NGS_UI_HOME"):
        return Path(os.environ["NGS_UI_HOME"])
    if REPO.name == "NGS-UI" and REPO.parent.name == "NGS_UI":
        return REPO.parent
    die("cannot infer NGS_UI_HOME from the repository location; pass --home")
    raise AssertionError


def default_python(home: Path) -> Path:
    for candidate in (REPO / ".venv" / "bin" / "python", home / "venv" / "bin" / "python"):
        if candidate.exists():
            return candidate
    die("no virtualenv found (.venv in the repo or venv in NGS_UI_HOME); pass --python")
    raise AssertionError


def systemctl_show(prop: str) -> str:
    try:
        return subprocess.run(
            ["systemctl", "show", UNIT_NAME, "-p", prop, "--value"],
            capture_output=True, text=True, check=False,
        ).stdout.strip()
    except OSError:
        return ""


def current_emr_client_id() -> str:
    env = systemctl_show("Environment")
    match = re.search(r"(?:^|\s)NGS_UI_EMR_CLIENT_ID=(\S*)", env)
    return match.group(1) if match else ""


def render(values: dict[str, str]) -> str:
    text = TEMPLATE.read_text(encoding="utf-8")
    for key, value in values.items():
        text = text.replace("@" + key + "@", value)
    left = sorted(set(re.findall(r"@[A-Z_]+@", text)))
    if left:
        die("template placeholders not filled: " + ", ".join(left))
    return text


def env_file_text(host: str, emr: str) -> str:
    example = REPO / "deploy" / "hosts" / f"{host}.env.example"
    if not example.is_file():
        die(f"missing {example}")
    text = example.read_text(encoding="utf-8")
    if emr:
        text = re.sub(r"^NGS_UI_EMR_CLIENT_ID=.*$", "NGS_UI_EMR_CLIENT_ID=" + emr, text, flags=re.M)
    return text


def sudo(*args: str) -> None:
    print("+ sudo " + " ".join(args))
    subprocess.run(["sudo", *args], check=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--host", required=True, choices=("dgm", "dgx"))
    ap.add_argument("--home", type=Path, help="NGS_UI_HOME (default: parent of this repo)")
    ap.add_argument("--python", type=Path, help="python of the NGS-UI virtualenv")
    ap.add_argument("--user", default=getpass.getuser())
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--install", action="store_true")
    args = ap.parse_args()

    home = args.home or default_home()
    python = args.python or default_python(home)
    env_file = home / "hosts" / f"{args.host}.env"
    rendered = render({
        "HOST": args.host,
        "USER": args.user,
        "REPO": str(REPO),
        "NGS_UI_HOME": str(home),
        "ENV_FILE": str(env_file),
        "PYTHON": str(python),
        "PORT": str(args.port),
    })

    print("=" * 72)
    print(("INSTALL" if args.install else "PREVIEW ONLY — nothing is changed") + f"  (host={args.host})")
    print("=" * 72)
    installed = systemctl_show("FragmentPath") or str(UNIT_PATH)
    old = Path(installed).read_text(encoding="utf-8") if Path(installed).is_file() else ""
    print(f"-- unit diff: {installed}")
    sys.stdout.writelines(difflib.unified_diff(
        old.splitlines(keepends=True), rendered.splitlines(keepends=True),
        fromfile=installed, tofile=installed + " (new)", n=1))
    print()

    dropins = [p for p in systemctl_show("DropInPaths").split() if p]
    if dropins:
        print("-- drop-ins (kept as they are; they apply on top of the new unit):")
        for path in dropins:
            print("   " + path)
            try:
                for line in Path(path).read_text(encoding="utf-8").splitlines():
                    key = line.split("=", 1)[0].strip()
                    if key in ("ExecStart", "Environment", "EnvironmentFile", "User", "WorkingDirectory"):
                        shown = re.sub(r"(NGS_UI_EMR_CLIENT_ID=)\S+", r"\1<hidden>", line)
                        print("      overrides: " + shown)
            except OSError as exc:
                print(f"      (cannot read: {exc})")
        print("   If a drop-in still sets ExecStart/Environment for the old layout,")
        print("   remove those lines after installing so the unit above is what runs.")
        print()

    emr = current_emr_client_id()
    if env_file.exists():
        print(f"-- host settings: {env_file} exists and is left unchanged")
    else:
        print(f"-- host settings: {env_file} will be created from deploy/hosts/{args.host}.env.example (mode 0640)")
        print("   NGS_UI_EMR_CLIENT_ID: " + ("copied from the current unit" if emr else "left empty (none in the current unit)"))
    print(f"-- python: {python}")

    if not args.install:
        print("\nRun again with --install to apply.")
        return 0

    if not Path(python).exists():
        die(f"python not found: {python}")
    if not env_file.exists():
        env_file.parent.mkdir(parents=True, exist_ok=True)
        tmp = env_file.with_name(env_file.name + ".tmp")
        tmp.write_text(env_file_text(args.host, emr), encoding="utf-8")
        os.chmod(tmp, 0o640)
        os.replace(tmp, env_file)
        print(f"created {env_file}")
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".service", encoding="utf-8") as handle:
        handle.write(rendered)
        staged = handle.name
    try:
        if UNIT_PATH.exists():
            sudo("cp", "-p", str(UNIT_PATH), f"{UNIT_PATH}.bak-{stamp}")
        sudo("install", "-m", "0644", staged, str(UNIT_PATH))
    finally:
        os.unlink(staged)
    sudo("systemctl", "daemon-reload")
    print(f"\ninstalled {UNIT_PATH}" + (f"  (backup: {UNIT_PATH}.bak-{stamp})" if old else ""))
    print("Not restarted. When no job is running:  sudo systemctl restart ngs-ui")
    if old:
        print(f"To undo:  sudo cp -p {UNIT_PATH}.bak-{stamp} {UNIT_PATH} && sudo systemctl daemon-reload")
    return 0


if __name__ == "__main__":
    sys.exit(main())
