"""Path roots for unlabeled-cells scripts.

Defaults live in config/paths.env; an environment variable of the same name overrides each one.
REPO is the repository root, used for paths inside this repository. Standard library only.
"""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CONFIG = REPO / "config" / "paths.env"


def _read(path):
    vals = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#") and "=" in line:
            key, val = line.split("=", 1)
            vals[key.strip()] = val.strip()
    return vals


_DEFAULTS = _read(CONFIG)


def get(key):
    """Value of KEY: the environment if set, else config/paths.env."""
    if key in os.environ:
        return os.environ[key]
    if key not in _DEFAULTS:
        raise KeyError(f"{key} is not defined in {CONFIG}")
    return _DEFAULTS[key]


WORKSPACE = get("WORKSPACE")
NF_DATA = get("NF_DATA")
NF_RESULTS = get("NF_RESULTS")
CONDA_ENVS = get("CONDA_ENVS")
SC_PIPELINE_DIR = get("SC_PIPELINE_DIR")
REPO_STR = str(REPO)
