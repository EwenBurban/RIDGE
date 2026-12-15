"""Describe the SLURM cluster and write the RIDGE profile of the user."""

import getpass
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import yaml

from ridge.config import PACKAGE_DIR

PACKAGED_PROFILE = PACKAGE_DIR / "profiles" / "slurm"
PROFILE_FILE = "config.v8+.yaml"

# Largest requests of the workflow (see the Snakefile), in MB and CPUs
FOREST_RULES = ("estimation_posterior_and_model_weight", "barrier_detection_current")
FOREST_MEMORY, FOREST_CPUS = 30000, 8  # memory per CPU
SIMULATION_MEMORY, SIMULATION_CPUS = 2500, 50
NODE_MEMORY_USED = 0.95  # SLURM keeps part of the memory of the nodes


@dataclass
class Partition:
    name: str
    default: bool
    cpus: int  # of its largest node
    memory: int  # MB, of its largest node
    time_limit: int | None  # minutes, None if there is no limit


def available() -> bool:
    return shutil.which("sbatch") is not None


def command_output(*command) -> list[str]:
    """Lines written by a SLURM command, [] if it fails (it may be restricted to admins)."""
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return []
    return result.stdout.splitlines() if result.returncode == 0 else []


def minutes(duration: str) -> int | None:
    """Duration written by SLURM: [days-]hours:minutes:seconds, or minutes:seconds."""
    days, _, clock = duration.rpartition("-")
    parts = clock.split(":")
    if not all(part.isdigit() for part in parts):  # "infinite", "n/a"
        return None
    hours, mins = ([0, 0] + [int(part) for part in parts[:-1]])[-2:]
    return int(days or 0) * 1440 + hours * 60 + mins


def partitions() -> list[Partition]:
    found = {}
    for line in command_output("sinfo", "--noheader", "--Node", "--format=%P|%c|%m|%l"):
        fields = line.strip().split("|")
        if len(fields) != 4:
            continue
        name = fields[0].rstrip("*")
        cpus, memory = (int(value.rstrip("+")) for value in fields[1:3])
        known = found.setdefault(name, Partition(name, fields[0].endswith("*"), 0, 0, minutes(fields[3])))
        known.cpus, known.memory = max(known.cpus, cpus), max(known.memory, memory)
    return list(found.values())


def accounts() -> list[str]:
    lines = command_output("sacctmgr", "--noheader", "--parsable2", "show", "associations",
                           f"user={getpass.getuser()}", "format=account")
    return sorted({line.strip() for line in lines if line.strip()})


def build_profile(account: str | None, partition: Partition | None, long_partition: Partition | None) -> dict:
    """The packaged profile, with the account, the partitions and requests that fit their nodes."""
    profile = yaml.safe_load((PACKAGED_PROFILE / PROFILE_FILE).read_text())
    defaults = profile["default-resources"]
    rules = {}
    if account:
        defaults["slurm_account"] = account
    if partition:
        defaults["slurm_partition"] = partition.name
        if partition.time_limit:
            defaults["runtime"] = min(defaults["runtime"], partition.time_limit)
        if partition.cpus:
            profile["max-threads"] = min(SIMULATION_CPUS, partition.cpus)
        if partition.memory:
            limit = int(partition.memory * NODE_MEMORY_USED)
            rules["simulation_locus"] = {"mem_mb": capped(SIMULATION_MEMORY, limit)}
    forests = long_partition or partition
    if forests:
        for rule in FOREST_RULES:
            rules[rule] = {}
            if long_partition and long_partition != partition:
                rules[rule]["slurm_partition"] = long_partition.name
            if forests.memory:
                rules[rule]["mem_mb"] = capped(FOREST_MEMORY, int(forests.memory * NODE_MEMORY_USED))
    rules = {rule: resources for rule, resources in rules.items() if resources}
    if rules:
        profile["set-resources"] = rules
    return profile


def capped(per_cpu: int, limit: int) -> str:
    """Memory of the workflow (more at each attempt), but never above that of the nodes."""
    return f"min({per_cpu} * threads * attempt, {limit})"


def write_profile(profile: dict, directory: Path) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / PROFILE_FILE
    path.write_text(
        "# RIDGE profile for SLURM, written by `ridge cluster-setup`. You can edit it:\n"
        f"# every key is explained in {PACKAGED_PROFILE / PROFILE_FILE}\n"
        "# and in docs/slurm.md. mem_mb is in MB, runtime in minutes.\n\n"
        + yaml.safe_dump(profile, sort_keys=False, width=120))
    return path


def submit_command(profile: dict, work_dir: Path, command: str, partition: str | None,
                   runtime: int | None) -> list[str]:
    """sbatch command that runs the main process as a job."""
    defaults = profile.get("default-resources") or {}
    partition = partition or defaults.get("slurm_partition")
    runtime = runtime or defaults.get("runtime")
    options = ["--job-name=ridge", "--ntasks=1", "--cpus-per-task=1", "--mem=4000",
               f"--chdir={work_dir}", f"--output={work_dir}/logs/ridge_%j.log"]
    if defaults.get("slurm_account"):
        options.append(f"--account={defaults['slurm_account']}")
    if partition:
        options.append(f"--partition={partition}")
    if runtime:
        options.append(f"--time={runtime}")
    # exec: SLURM runs the command from a shell script. At scancel, this shell would end at
    # once, and SLURM would kill Snakemake before it can cancel its jobs.
    return ["sbatch", "--parsable", *options, f"--wrap=exec {command}"]
