"""Build the Snakemake command of an analysis, and start it."""

import os
import sys
from pathlib import Path

import yaml

from ridge.config import PACKAGE_DIR, WORKFLOW_DIR
from ridge.slurm import PROFILE_FILE

SNAKEFILE = WORKFLOW_DIR / "Snakefile"
SCRIPTS_DIR = WORKFLOW_DIR / "scripts"
LOCAL_PROFILE = PACKAGE_DIR / "profiles" / "local"


def load_profile(directory: Path) -> dict:
    """Content of a Snakemake profile directory ({} if it has no RIDGE-style file)."""
    path = directory / PROFILE_FILE
    return (yaml.safe_load(path.read_text()) or {}) if path.exists() else {}


def parent_dirs(path: Path) -> list[Path]:
    """Directories needed to read a file: its own, and those of each link to follow."""
    parents = [path.parent]
    while path.is_symlink():
        path = Path(os.path.abspath(path.parent / os.readlink(path)))
        parents.append(path.parent)
    return [*parents, path.resolve().parent]


def bind_dirs(config: dict, work_dir: Path) -> list[Path]:
    """Directories the containers must see, besides the work directory: the scripts, and
    those of the input files outside the work directory (links are followed)."""
    directories = [SCRIPTS_DIR]
    for key in ("vcf_file", "contig_data", "popfile", "rec_rate_map"):
        path = work_dir / str(config.get(key, "NA"))
        if path.exists():
            directories += parent_dirs(path)
    binds = []
    for directory in directories:
        if directory not in binds and not directory.is_relative_to(work_dir):
            binds.append(directory)
    return binds


def snakemake_command(config: dict, config_path: Path, work_dir: Path, mode: str, profile: Path,
                      images: dict[str, Path], jobs: int | None = None, dry_run: bool = False,
                      unlock: bool = False, extra: tuple[str, ...] = ()) -> list[str]:
    profile_content = load_profile(profile)
    binds = ",".join(str(directory) for directory in bind_dirs(config, work_dir))
    # The options of the user come first: --config, at the end, takes every word that follows it
    command = [
        sys.executable, "-m", "snakemake", *extra,
        "--snakefile", str(SNAKEFILE),
        "--profile", str(profile),
        "--directory", str(work_dir),
        "--configfile", str(config_path),
        "--software-deployment-method", "apptainer",
        f"--apptainer-args=--cleanenv --bind {binds}",
        # all triggers but software-env: moving the images must not restart an analysis
        "--rerun-triggers", "code", "input", "mtime", "params",
    ]
    if profile_content.get("executor", "local") == "local":
        if jobs:
            command += ["--cores", str(jobs)]
    elif dry_run:  # without this, every step would be shown with 1 CPU and the memory of 1 CPU
        command += ["--cores", str(profile_content.get("max-threads", "all"))]
    elif jobs:
        command += ["--jobs", str(jobs)]
    if dry_run:
        command.append("--dry-run")
        if "--quiet" not in extra:  # number of jobs of each step, without the detail of each job
            command += ["--quiet", "rules", "host"]
    if unlock:
        command.append("--unlock")
    command += ["--config", f"mode={mode}", f"work_dir={work_dir}"]
    if images and "containers" not in config:
        paths = ", ".join(f'"{key}": "{path}"' for key, path in images.items())
        command.append(f"containers={{{paths}}}")
    return command


def is_locked(work_dir: Path) -> bool:
    """Snakemake locks the work directory during a run (and leaves the lock if it is killed)."""
    locks = work_dir / ".snakemake" / "locks"
    return locks.is_dir() and any(locks.iterdir())


def replace_process(command: list[str]):
    """Become Snakemake: it receives Ctrl-C and the signals of SLURM directly, and stops its jobs."""
    sys.stdout.flush()
    sys.stderr.flush()
    os.execv(command[0], command)
