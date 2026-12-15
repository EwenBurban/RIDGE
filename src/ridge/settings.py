"""Settings of the user, in ~/.config/ridge: image directory and SLURM profile."""

import os
from pathlib import Path

import yaml


def config_dir() -> Path:
    return Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config") / "ridge"


def load() -> dict:
    path = config_dir() / "settings.yaml"
    return (yaml.safe_load(path.read_text()) or {}) if path.exists() else {}


def update(**values):
    """Add or change settings, and keep the others."""
    config_dir().mkdir(parents=True, exist_ok=True)
    text = yaml.safe_dump({**load(), **values}, sort_keys=False)
    (config_dir() / "settings.yaml").write_text(text)


def slurm_profile() -> Path:
    """Profile written by `ridge cluster-setup`."""
    return config_dir() / "profiles" / "slurm"
