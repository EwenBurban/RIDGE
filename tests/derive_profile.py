#!/usr/bin/env python3
"""Write a copy of a Snakemake profile with some values changed (tests only).

Usage: derive_profile.py <profile dir> <new profile dir> '<YAML mapping of changes>'
Nested mappings (default-resources, set-resources) are merged, not replaced.
"""
import sys
from pathlib import Path

import yaml

PROFILE_FILE = "config.v8+.yaml"


def merge(base, changes):
    for key, value in changes.items():
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            merge(base[key], value)
        else:
            base[key] = value
    return base


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    source, target, changes = Path(sys.argv[1]), Path(sys.argv[2]), yaml.safe_load(sys.argv[3])
    profile = yaml.safe_load((source / PROFILE_FILE).read_text())
    target.mkdir(parents=True, exist_ok=True)
    (target / PROFILE_FILE).write_text(yaml.safe_dump(merge(profile, changes), sort_keys=False))


if __name__ == "__main__":
    main()
