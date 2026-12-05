"""Path settings for benchmark-post-hoc.

Reads config/paths.env (KEY=value); an environment variable with the same name wins.
REPO_ROOT is this repository's root, found from this file's location.
"""
import os
from pathlib import Path

REPO_ROOT = str(Path(__file__).resolve().parents[1])


def _load(path):
    vals = {}
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        vals[k.strip()] = v.strip()
    return vals


_CFG = _load(Path(REPO_ROOT) / "config" / "paths.env")
for _k, _v in _CFG.items():
    globals()[_k] = os.environ.get(_k, _v)


def get(key):
    """Return a setting by name (environment first, then config/paths.env)."""
    return os.environ.get(key, _CFG[key])
