"""Check the frozen Method2 model lock by content, wherever the files now are.

The frozen scoring core (scoring_v211/method2_score.py, byte-protected) checks
that the model directory and original scorefile are at the absolute paths the
lock recorded when it was frozen (``/home/<user>/2026_INTERVENE_PRS/...`` on
DGM).  The platform keeps these resources in each host's platform reference
(``ngs_ui/prs/intervene/``), so that path test would fail on another host, for
another user, or after the move.

``validate_locked_model`` below replaces only that path test.  Everything else
is checked exactly as before: the lock file itself must be the frozen one
(SHA256 fixed in the platform and the risk bundle), every model file must match
the lock, the Model A/B scorefiles and the original scorefile must match the
fixed checksums.  The recorded paths are mapped by the lock's own position:
the lock sits at ``<root>/pipeline/PGS004879_integrated_v2/method2_model_lock.json``,
so a recorded ``<frozen root>/sensitivity/canonical_v0`` must be used as
``<root>/sensitivity/canonical_v0``.  On the original host the recorded paths
still match as they did.  The model content cannot differ, so results are the
same.

``install()`` patches the frozen module when it is imported; the PRS job
environment loads it through ``platform_site/sitecustomize.py`` so the frozen
entry points and the child processes they start use it.  Standard library only.
"""
from __future__ import annotations

import json
from pathlib import Path

LOCK_SHA256 = "a3b2bb7a52762d3232cd7e72040b26470c882e5afce66d8e574edc9faeda1083"
LOCK_LAYOUT = ("pipeline", "PGS004879_integrated_v2", "method2_model_lock.json")
FROZEN_MODEL_LAYOUT = ("sensitivity", "canonical_v0")
MARK = "_ngs_ui_content_checked"


def _root_of_lock(lock_path: Path) -> Path | None:
    parts = lock_path.parts
    if tuple(parts[-len(LOCK_LAYOUT):]) == LOCK_LAYOUT:
        return lock_path.parents[len(LOCK_LAYOUT) - 1]
    return None


def mapped(recorded: str, frozen_root: Path, root: Path | None) -> set[Path]:
    """Places a recorded path may be at: as recorded, or moved with the lock."""
    out = {Path(recorded).resolve()}
    if root is not None:
        try:
            out.add((root / Path(recorded).relative_to(frozen_root)).resolve())
        except ValueError:
            pass
    return out


def make_validator(m2, lock_sha256: str = LOCK_SHA256):
    """A replacement for ``m2.validate_locked_model`` (same arguments/result)."""

    def validate_locked_model(model_dir, lock_path, source):
        model_dir = Path(model_dir).resolve()
        lock_path = Path(lock_path).resolve()
        source = Path(source).resolve()
        if not lock_path.is_file():
            m2.die(f'Model lock missing: {lock_path}; run freeze-model AFTER reviewing validated server files')
        if m2.sha256(lock_path) != lock_sha256:
            m2.die('Model lock differs from the frozen version')
        lock = json.loads(lock_path.read_text())
        if lock.get('schema') != m2.SCHEMA:
            m2.die('Model lock schema mismatch')
        recorded_model = Path(lock['model_dir'])
        frozen_root = recorded_model.parents[len(FROZEN_MODEL_LAYOUT) - 1]
        root = _root_of_lock(lock_path)
        if model_dir not in mapped(lock['model_dir'], frozen_root, root):
            m2.die('Model directory differs from lock; do not silently redirect')
        if source not in mapped(lock['source_path'], frozen_root, root):
            m2.die('Original scorefile path differs from lock')
        if m2.gzip_content_sha256(source) != m2.EXPECTED['original_source_decompressed_sha256']:
            m2.die('Official original scoring data checksum changed')
        for name in m2.MODEL_FILES:
            p = model_dir / name
            if not p.is_file() or m2.sha256(p) != lock['sha256'].get(name):
                m2.die(f'LOCK VIOLATION: file is missing or modified: {p}')
        if m2.sha256(model_dir / 'PGS004879_modelA_v0.score.tsv') != m2.EXPECTED['score_a_sha256']:
            m2.die('Model A scorefile differs from validated version')
        if m2.sha256(model_dir / 'PGS004879_modelB_v0.score.tsv') != m2.EXPECTED['score_b_sha256']:
            m2.die('Model B scorefile differs from validated version')
        return lock

    setattr(validate_locked_model, MARK, True)
    return validate_locked_model


def patch(m2) -> None:
    """Replace the path test of an imported frozen method2_score module."""
    if not getattr(getattr(m2, 'validate_locked_model', None), MARK, False):
        m2.validate_locked_model = make_validator(m2)


def install() -> None:
    """Patch ``method2_score`` whenever it is imported in this process."""
    import sys

    if any(isinstance(f, _Finder) for f in sys.meta_path):
        return
    if 'method2_score' in sys.modules:
        patch(sys.modules['method2_score'])
    sys.meta_path.insert(0, _Finder())


class _Loader:
    def __init__(self, inner):
        self.inner = inner

    def create_module(self, spec):
        return self.inner.create_module(spec) if hasattr(self.inner, 'create_module') else None

    def exec_module(self, module):
        self.inner.exec_module(module)
        patch(module)


class _Finder:
    """Meta-path finder wrapping the loader of the frozen ``method2_score``."""

    def find_spec(self, name, path=None, target=None):
        if name != 'method2_score':
            return None
        from importlib.machinery import PathFinder

        spec = PathFinder.find_spec(name, path)
        if spec is None or spec.loader is None:
            return None
        if Path(spec.origin or '').parent.name != 'scoring_v211':
            return spec
        spec.loader = _Loader(spec.loader)
        return spec
