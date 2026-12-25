#!/usr/bin/env python3
"""Render and (optionally) install the ngs-ui systemd units for DGM or DGX.

Default mode only PREVIEWS: it renders the templates in deploy/systemd/, prints
a diff against each installed unit, lists drop-ins that may override them, and
shows what would happen to the host settings file. Nothing is changed.

Units handled:
  ngs-ui.service              the web service (skip with --no-web)
  ngs-ui-worker.service       the Exomiser/LIRICAL RQ worker, with the web
                              service when it is installed here (or --worker)
  ngs-ui-redis.service        Redis from a container image, for a host without
                              a system Redis (DGX); with --redis, or when it is
                              already installed here.  Needs NGS_UI_REDIS_SIF
                              and NGS_UI_REDIS_DIR in hosts/<host>.env.
  ngs-ui-*-update.{service,timer}, ngs-ui-reference-sync.{service,timer}
                              scheduled jobs: with --timers every one already
                              installed on this host is re-rendered; --timer NAME
                              (e.g. --timer litvar2-update) adds one that is not
                              installed yet.

  --install   backs up each changed unit (*.bak-YYYYmmdd-HHMMSS), installs the
              rendered ones, creates $NGS_UI_HOME/hosts/<host>.env from
              deploy/hosts/<host>.env.example when it does not exist yet
              (copying NGS_UI_EMR_CLIENT_ID from the running unit without
              printing it), and runs systemctl daemon-reload.
              It never restarts the service and never enables, disables or
              starts a timer.

--host defaults to the host of the installed ngs-ui.service (its
EnvironmentFile hosts/<host>.env); pass it the first time.
--python defaults to NGS_UI_VENV_PYTHON in that host file, then the repo's
.venv, then $NGS_UI_HOME/venv.

--user-unit  renders the same units as systemd user units in
             ~/.config/systemd/user (no sudo): User= and RequiresMountsFor= are
             dropped and they are wanted by default.target.  The worker and
             Redis are added only with --worker / --redis.  They run after a
             reboot or logout only when lingering is on for the account
             (loginctl enable-linger).  Use --port 8766 to try it next to the
             running system service.

Usage (on the host, as the service account; sudo asks for your password):
  python3 scripts/install_ngs_ui_service.py --host dgm
  python3 scripts/install_ngs_ui_service.py --timers --install
  python3 scripts/install_ngs_ui_service.py --host dgm --user-unit --port 8766 --install
"""
from __future__ import annotations

import argparse
import datetime
import difflib
import getpass
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
UNIT_DIR = REPO / "deploy" / "systemd"
TEMPLATE = UNIT_DIR / "ngs-ui.service.in"
SYSTEM_DIR = Path("/etc/systemd/system")
USER_DIR = Path.home() / ".config" / "systemd" / "user"
USER_SCOPE = False      # --user-unit: systemd --user instead of the system manager
WEB_UNIT = "ngs-ui.service"
WORKER_UNIT = "ngs-ui-worker.service"
REDIS_UNIT = "ngs-ui-redis.service"
UNIT_PATH = SYSTEM_DIR / WEB_UNIT
HOSTS = ("dgm", "dgx")
TASKS = (
    "ngs-ui-file-index-update",
    "ngs-ui-litvar2-update",
    "ngs-ui-clinvar-update",
    "ngs-ui-secondary-index-update",
    "ngs-ui-tertiary-index-update",
    "ngs-ui-reference-sync",          # DGM only: local reference → datalake master
)


# Platform reference of each host: the settings page (data/host_settings.json,
# app.default_paths), unless hosts/<host>.env overrides it.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "backend"))
from app import default_paths  # noqa: E402  (standard library only)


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


def env_file_value(env_file: Path, key: str) -> str:
    try:
        for line in env_file.read_text(encoding="utf-8").splitlines():
            name, sep, value = line.strip().partition("=")
            if sep and name == key:
                return value.strip().strip('"').strip("'")
    except OSError:
        pass
    return ""


def default_python(home: Path, env_file: Path | None = None) -> Path:
    configured = env_file_value(env_file, "NGS_UI_VENV_PYTHON") if env_file else ""
    if configured:
        return Path(configured)
    for candidate in (REPO / ".venv" / "bin" / "python", home / "venv" / "bin" / "python"):
        if candidate.exists():
            return candidate
    die("no virtualenv found (.venv in the repo or venv in NGS_UI_HOME); pass --python")
    raise AssertionError


def systemctl(*args: str) -> list[str]:
    return ["systemctl", "--user", *args] if USER_SCOPE else ["systemctl", *args]


def unit_dir() -> Path:
    return USER_DIR if USER_SCOPE else SYSTEM_DIR


def systemctl_show(prop: str, unit: str = WEB_UNIT) -> str:
    try:
        return subprocess.run(
            systemctl("show", unit, "-p", prop, "--value"),
            capture_output=True, text=True, check=False,
        ).stdout.strip()
    except OSError:
        return ""


def installed_host() -> str:
    """Host of the installed web unit, from its EnvironmentFile hosts/<host>.env."""
    for match in re.finditer(r"(\S+)\.env\b", systemctl_show("EnvironmentFiles")):
        name = Path(match.group(1)).name
        if default_paths.HOST_RE.match(name):
            return name
    return ""


def current_emr_client_id() -> str:
    env = systemctl_show("Environment")
    match = re.search(r"(?:^|\s)NGS_UI_EMR_CLIENT_ID=(\S*)", env)
    return match.group(1) if match else ""


def user_unit_text(text: str) -> str:
    """A system unit rewritten for systemd --user: no User= (it is the
    account's own manager), no RequiresMountsFor= (system mount units), and
    started with the user's default.target."""
    lines = [line for line in text.splitlines()
             if not line.startswith(("User=", "RequiresMountsFor="))]
    text = "\n".join(lines) + "\n"
    return text.replace("WantedBy=multi-user.target", "WantedBy=default.target")


def render(values: dict[str, str], template: Path = TEMPLATE) -> str:
    text = template.read_text(encoding="utf-8")
    for key, value in values.items():
        text = text.replace("@" + key + "@", value)
    if USER_SCOPE:
        text = user_unit_text(text)
    left = sorted(set(re.findall(r"@[A-Z_]+@", text)))
    if left:
        die(f"{template.name}: template placeholders not filled: " + ", ".join(left))
    return text


def env_file_text(host: str, emr: str) -> str:
    example = REPO / "deploy" / "hosts" / f"{host}.env.example"
    if example.is_file():
        text = example.read_text(encoding="utf-8")
    else:   # a new host (e.g. b200): start from the offline standby template
        text = (REPO / "deploy" / "hosts" / "dgx.env.example").read_text(encoding="utf-8")
        text = re.sub(r"^NGS_UI_HOST=.*$", "NGS_UI_HOST=" + host, text, flags=re.M)
        text = re.sub(r"^# NGS-UI host settings for DGX.*$", f"# NGS-UI host settings for {host}.", text, count=1, flags=re.M)
    if emr:
        text = re.sub(r"^NGS_UI_EMR_CLIENT_ID=.*$", "NGS_UI_EMR_CLIENT_ID=" + emr, text, flags=re.M)
    return text


def task_name(value: str) -> str:
    name = value.removesuffix(".service").removesuffix(".timer")
    if not name.startswith("ngs-ui-"):
        name = "ngs-ui-" + name
    if name not in TASKS:
        die(f"unknown timer {value!r}; choose from: " + ", ".join(t.removeprefix("ngs-ui-") for t in TASKS))
    return name


def is_installed(unit: str) -> bool:
    return (unit_dir() / unit).is_file() or bool(systemctl_show("FragmentPath", unit))


def unit_plan(names: list[str], values: dict[str, str]) -> list[dict]:
    """[{unit, path, old, new}] for every unit to render, in install order."""
    plan = []
    for unit in names:
        template = UNIT_DIR / (unit + ".in")
        if not template.is_file():
            template = UNIT_DIR / unit          # timers have no placeholders
        if not template.is_file():
            die(f"missing template for {unit}")
        path = Path(systemctl_show("FragmentPath", unit) or unit_dir() / unit)
        old = path.read_text(encoding="utf-8") if path.is_file() else ""
        plan.append({"unit": unit, "path": path, "old": old, "new": render(values, template)})
    return plan


def show_dropins(unit: str) -> None:
    dropins = [p for p in systemctl_show("DropInPaths", unit).split() if p]
    if not dropins:
        return
    print(f"   drop-ins (kept; they apply on top of {unit}):")
    for path in dropins:
        print("      " + path)
        try:
            for line in Path(path).read_text(encoding="utf-8").splitlines():
                if not line.strip() or line.lstrip().startswith(("#", ";")):
                    continue
                print("         " + re.sub(r"(NGS_UI_EMR_CLIENT_ID=)\S+", r"\1<hidden>", line))
        except OSError as exc:
            print(f"         (cannot read: {exc})")


def sudo(*args: str) -> None:
    print("+ sudo " + " ".join(args))
    subprocess.run(["sudo", *args], check=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--host", help="host name (dgm, dgx, ...); default: host of the installed ngs-ui.service")
    ap.add_argument("--home", type=Path, help="NGS_UI_HOME (default: parent of this repo)")
    ap.add_argument("--python", type=Path, help="python of the NGS-UI virtualenv")
    ap.add_argument("--user", default=getpass.getuser())
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-web", action="store_true", help="leave ngs-ui.service and the worker alone")
    ap.add_argument("--worker", action="store_true", help="also install ngs-ui-worker.service if missing")
    ap.add_argument("--redis", action="store_true",
                    help="also install ngs-ui-redis.service (Redis in a container) if missing")
    ap.add_argument("--timers", action="store_true", help="re-render the scheduled jobs installed on this host")
    ap.add_argument("--timer", action="append", default=[], metavar="NAME",
                    help="also install this scheduled job (repeatable), e.g. litvar2-update")
    ap.add_argument("--user-unit", action="store_true",
                    help="install as systemd user units in ~/.config/systemd/user (no sudo)")
    ap.add_argument("--install", action="store_true")
    args = ap.parse_args()
    global USER_SCOPE
    USER_SCOPE = args.user_unit

    host = (args.host or installed_host()).strip().lower()
    if not host:
        die("cannot tell which host this is from the installed ngs-ui.service; pass --host dgm or --host dgx")
    if not default_paths.HOST_RE.match(host):
        die(f"invalid host name: {host!r}")
    home = args.home or default_home()
    env_file = home / "hosts" / f"{host}.env"
    python = args.python or default_python(home, env_file)
    if env_file_value(env_file, "NGS_UI_BIOTOOLS_DIR"):
        biotools = env_file_value(env_file, "NGS_UI_BIOTOOLS_DIR")
    elif env_file_value(env_file, "NGS_UI_REF_DIR"):
        biotools = str(Path(env_file_value(env_file, "NGS_UI_REF_DIR")) / default_paths.BIOTOOLS_SUBDIR)
    else:
        os.environ.setdefault("NGS_UI_HOME", str(home))
        biotools = str(default_paths.biotools_dir(host))
    values = {
        "HOST": host, "USER": args.user, "REPO": str(REPO), "NGS_UI_HOME": str(home),
        "BIOTOOLS_DIR": biotools,
        "ENV_FILE": str(env_file), "PYTHON": str(python), "PORT": str(args.port),
        "VENV_BIN": str(Path(python).parent),
    }

    redis = args.redis or is_installed(REDIS_UNIT)
    if redis:
        # Before the first install the host file is created from the example.
        source = env_file if env_file.exists() else REPO / "deploy" / "hosts" / f"{host}.env.example"
        sif = env_file_value(source, "NGS_UI_REDIS_SIF")
        data = env_file_value(source, "NGS_UI_REDIS_DIR")
        if not sif or not data:
            die(f"--redis needs NGS_UI_REDIS_SIF and NGS_UI_REDIS_DIR in {env_file}")
        if args.install and not Path(sif).is_file():
            die(f"Redis image not found: {sif}")
        apptainer = shutil.which("apptainer") or "/usr/bin/apptainer"
        values.update({"REDIS_SIF": sif, "REDIS_DIR": data, "APPTAINER": apptainer})

    tasks = [task_name(t) for t in args.timer]
    if args.timers:
        tasks += [t for t in TASKS if is_installed(t + ".timer") or is_installed(t + ".service")]
    tasks = list(dict.fromkeys(tasks))
    if USER_SCOPE:   # a trial next to the system service must not take its Redis or jobs
        redis = args.redis
        worker = args.worker
    else:
        worker = args.worker or is_installed(WORKER_UNIT)
    web = ([REDIS_UNIT] if redis else []) + ([] if args.no_web else [WEB_UNIT] + (
        [WORKER_UNIT] if worker else []))
    names = web + [u for t in tasks for u in (t + ".service", t + ".timer")]
    if not names:
        die("nothing selected (use the web unit, --timers or --timer NAME)")
    plan = unit_plan(names, values)

    print("=" * 72)
    print(("INSTALL" if args.install else "PREVIEW ONLY — nothing is changed") + f"  (host={host}"
          + (", systemd --user" if USER_SCOPE else "") + ")")
    print("=" * 72)
    for item in plan:
        if item["old"] == item["new"]:
            print(f"-- {item['unit']}: unchanged ({item['path']})")
        else:
            state = "diff" if item["old"] else "new file"
            print(f"-- {item['unit']}: {state} ({item['path']})")
            sys.stdout.writelines(difflib.unified_diff(
                item["old"].splitlines(keepends=True), item["new"].splitlines(keepends=True),
                fromfile=str(item["path"]), tofile=f"{item['path']} (new)", n=1))
        if item["unit"].endswith(".service"):
            show_dropins(item["unit"])
        if item["unit"].endswith(".timer"):
            enabled = subprocess.run(systemctl("is-enabled", item["unit"]),
                                     capture_output=True, text=True, check=False).stdout.strip()
            print(f"   currently: {enabled or 'not installed'} (left as it is)")
    print()

    emr = current_emr_client_id()
    if env_file.exists():
        print(f"-- host settings: {env_file} exists and is left unchanged")
    elif args.no_web:
        die(f"{env_file} does not exist yet; install ngs-ui.service for this host first")
    else:
        print(f"-- host settings: {env_file} will be created from deploy/hosts/{host}.env.example (mode 0640)")
        print("   NGS_UI_EMR_CLIENT_ID: " + ("copied from the current unit" if emr else "left empty (none in the current unit)"))
    print(f"-- python: {python}")

    changed = [item for item in plan if item["old"] != item["new"]]
    if not args.install:
        print("\nRun again with --install to apply." if changed else "\nNothing to change.")
        return 0

    if not Path(python).exists():
        die(f"python not found: {python}")
    if not env_file.exists():
        env_file.parent.mkdir(parents=True, exist_ok=True)
        tmp = env_file.with_name(env_file.name + ".tmp")
        tmp.write_text(env_file_text(host, emr), encoding="utf-8")
        os.chmod(tmp, 0o640)
        os.replace(tmp, env_file)
        print(f"created {env_file}")
    if not changed:
        print("All units already up to date.")
        return 0
    if USER_SCOPE:
        return install_user_units(changed, values, redis)
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    backups = []
    for item in changed:
        target = SYSTEM_DIR / item["unit"]
        with tempfile.NamedTemporaryFile("w", delete=False, suffix=".unit", encoding="utf-8") as handle:
            handle.write(item["new"])
            staged = handle.name
        try:
            if target.exists():
                sudo("cp", "-p", str(target), f"{target}.bak-{stamp}")
                backups.append(target)
            sudo("install", "-m", "0644", staged, str(target))
        finally:
            os.unlink(staged)
    if redis:
        Path(values["REDIS_DIR"]).mkdir(mode=0o700, parents=True, exist_ok=True)
    sudo("systemctl", "daemon-reload")
    print("\ninstalled: " + ", ".join(item["unit"] for item in changed))
    print("Not restarted; timers keep their enabled/disabled state.")
    restart = [u for u in (REDIS_UNIT, WEB_UNIT, WORKER_UNIT) if any(item["unit"] == u for item in changed)]
    if restart:
        print("When no job is running:  sudo systemctl restart " + " ".join(restart))
    if backups:
        print("To undo, for each unit:  sudo cp -p /etc/systemd/system/<unit>.bak-" + stamp
              + " /etc/systemd/system/<unit> && sudo systemctl daemon-reload")
    return 0


def install_user_units(changed: list[dict], values: dict[str, str], redis: bool) -> int:
    """Write the user units (no sudo) and reload the user manager."""
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    USER_DIR.mkdir(parents=True, exist_ok=True)
    for item in changed:
        target = USER_DIR / item["unit"]
        if target.exists():
            shutil.copy2(target, f"{target}.bak-{stamp}")
        tmp = target.with_name(target.name + ".tmp")
        tmp.write_text(item["new"], encoding="utf-8")
        os.chmod(tmp, 0o644)
        os.replace(tmp, target)
    if redis:
        Path(values["REDIS_DIR"]).mkdir(mode=0o700, parents=True, exist_ok=True)
    print("\ninstalled: " + ", ".join(str(USER_DIR / item["unit"]) for item in changed))
    reload = subprocess.run(systemctl("daemon-reload"), capture_output=True, text=True, check=False)
    if reload.returncode:
        print("systemctl --user daemon-reload failed: " + (reload.stderr.strip() or "no user manager")
              + "\n(log in with ssh or a terminal session, not su/sudo, then run it again)")
    units = " ".join(item["unit"] for item in changed
                     if item["unit"] in (REDIS_UNIT, WEB_UNIT, WORKER_UNIT) or item["unit"].endswith(".timer"))
    print("Not started.  Start now:          systemctl --user start " + (units or WEB_UNIT))
    print("Start at boot / after logout:     systemctl --user enable " + (units or WEB_UNIT)
          + "  and  loginctl enable-linger")
    print("Lingering now: " + (subprocess.run(["loginctl", "show-user", getpass.getuser(), "-p", "Linger", "--value"],
                                              capture_output=True, text=True, check=False).stdout.strip() or "unknown"))
    print("Remove:  systemctl --user disable --now <unit> && rm ~/.config/systemd/user/<unit>")
    return 0


if __name__ == "__main__":
    sys.exit(main())
