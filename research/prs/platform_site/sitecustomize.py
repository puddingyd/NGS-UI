"""PRS job processes only (the PRS worker puts this directory first on
PYTHONPATH): check the frozen Method2 model lock by content, so the frozen
entry points and the child processes they start work with the resources in
this host's platform reference.  See ../model_lock.py.

Python imports ``sitecustomize`` at startup; the system one (if any) is still
run afterwards.  A failure here never stops the interpreter: the frozen
path test then stays in force and the job fails safely.
"""
import importlib.util
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent

try:
    _spec = importlib.util.spec_from_file_location("_ngs_ui_prs_model_lock", _HERE.parent / "model_lock.py")
    _module = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_module)
    _module.install()
except Exception as _exc:  # noqa: BLE001
    print(f"[PRS] model lock content check not installed: {_exc}", file=sys.stderr)

try:
    from importlib.machinery import PathFinder

    _paths = [p for p in sys.path if Path(p or ".").resolve() != _HERE]
    _next = PathFinder.find_spec("sitecustomize", _paths)
    if _next is not None and _next.loader is not None:
        _system = importlib.util.module_from_spec(_next)
        _next.loader.exec_module(_system)
except Exception:  # noqa: BLE001
    pass
