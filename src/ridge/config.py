"""Read and validate the config file of an analysis."""

from enum import Enum
from pathlib import Path

import jsonschema
import yaml

PACKAGE_DIR = Path(__file__).resolve().parent
WORKFLOW_DIR = PACKAGE_DIR / "workflow"
SCHEMA_FILE = WORKFLOW_DIR / "schemas" / "config.schema.yaml"

# Keys of the RIDGE 1.0 config that are no longer used (the workflow ignores them)
DEPRECATED_KEYS = ("config_yaml", "container_path", "binpath")
# Bounds without default value, needed by every mode except "scan"
PRIOR_KEYS_REQUIRED = ("Nref", "N_min", "N_max", "Tsplit_min", "Tsplit_max")
SUGGESTION_FILE = "prior_bound_suggestion.txt"


class Mode(str, Enum):
    """Part of the pipeline to run."""

    scan = "scan"
    prior = "prior"
    test = "test"
    all = "all"
    all_no_vis = "all_no_vis"


class ConfigError(Exception):
    """The config file cannot be read, or its content is not valid."""


def load(path: Path) -> dict:
    try:
        config = yaml.safe_load(path.read_text(encoding="utf-8"))
    except OSError as error:
        raise ConfigError(f"Cannot read {path}: {error.strerror}") from error
    except (yaml.YAMLError, UnicodeDecodeError) as error:
        raise ConfigError(f"{path} is not a valid YAML file: {error}") from error
    if not isinstance(config, dict):
        raise ConfigError(f"{path} has no `key: value` lines")
    return config


def schema_errors(config: dict) -> list[str]:
    """Every difference between the config and the schema used by the workflow."""
    schema = yaml.safe_load(SCHEMA_FILE.read_text(encoding="utf-8"))
    used = {key: value for key, value in config.items() if key not in DEPRECATED_KEYS}
    errors = []
    for error in jsonschema.Draft202012Validator(schema).iter_errors(used):
        key = ".".join(str(part) for part in error.absolute_path)
        if not key:  # missing key: the message names it
            errors.append(error.message)
        elif error.validator in ("anyOf", "pattern"):
            errors.append(f"{key}: {error.instance!r} is not a number")
        else:
            errors.append(f"{key}: {error.message}")
    return errors


def with_defaults(config: dict) -> dict:
    """The config completed with the default values of the schema."""
    schema = yaml.safe_load(SCHEMA_FILE.read_text(encoding="utf-8"))
    defaults = {key: spec["default"] for key, spec in schema["properties"].items() if "default" in spec}
    return {**defaults, **config}


def work_dir_of(config: dict, config_path: Path, option: Path | None = None) -> Path:
    """Work directory: --work-dir, else `work_dir` of the config (RIDGE 1.0), else the
    directory of the config file."""
    if option is not None:
        return option.resolve()
    base = config_path.resolve().parent
    return (base / str(config.get("work_dir", "."))).resolve()


def suggested_bounds(work_dir: Path) -> list[str]:
    """Config lines with the prior bounds suggested by the scan mode ([] if there are none)."""
    path = work_dir / SUGGESTION_FILE
    if not path.exists():
        return []
    lines = []
    for line in path.read_text().splitlines()[1:]:
        key, value = line.split()
        if value == "NA":  # no window with enough SNPs
            return []
        key = "Nref" if key == "N_ref" else key
        lines.append(f"{key}: {int(float(value))}")
    return lines
