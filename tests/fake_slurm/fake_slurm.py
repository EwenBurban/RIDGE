#!/usr/bin/env python3
"""Minimal stand-in for the SLURM commands, to test the RIDGE slurm profile on a
machine without SLURM.

sbatch runs the job at once in the background (no queue, no resource limits)
and records the options it received in $FAKE_SLURM_DIR/sbatch_calls.tsv;
sacct reports the jobs as RUNNING, COMPLETED or FAILED; srun runs its command.
The command name (argv[0]) selects the behaviour: bin/ holds one link per command.

Usage: export FAKE_SLURM_DIR=<state dir>; export PATH=<this dir>/bin:$PATH
"""
import fcntl
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

STATE = Path(os.environ.get("FAKE_SLURM_DIR", "/tmp/fake_slurm"))
JOBS = STATE / "jobs"
ACCOUNT = "ridge_test"
# One line per node, as written by sinfo --Node: partition (* = default), CPUs, memory (MB), time limit
NODES = [("fast*", 28, 128000, "1-00:00:00"), ("fast*", 54, 256000, "1-00:00:00"),
         ("long", 54, 256000, "30-00:00:00")]
VALUE_OPTIONS = {"--job-name", "--output", "--comment", "-A", "--account", "-p", "--partition",
                 "-t", "--time", "--mem", "--mem-per-cpu", "-D", "--chdir", "-C", "--qos",
                 "--clusters"}


def next_job_id():
    JOBS.mkdir(parents=True, exist_ok=True)
    counter = STATE / "counter"
    with open(counter, "a+") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        handle.seek(0)
        job_id = int(handle.read() or 1000) + 1
        handle.seek(0)
        handle.truncate()
        handle.write(str(job_id))
    return job_id


def parse_sbatch(args):
    options, wrap, i = {}, None, 0
    while i < len(args):
        arg = args[i]
        if arg.startswith("--wrap="):
            wrap = arg[len("--wrap="):]
        elif arg == "--wrap":
            wrap, i = args[i + 1], i + 1
        elif arg in VALUE_OPTIONS:
            options[arg], i = args[i + 1], i + 1
        elif "=" in arg:
            key, value = arg.split("=", 1)
            options[key] = value
        else:
            options[arg] = True
        i += 1
    return options, wrap


def sbatch(args):
    options, wrap = parse_sbatch(args)
    if wrap is None:
        sys.exit("fake sbatch: only --wrap is supported")
    job_id = next_job_id()
    workdir = options.get("-D", options.get("--chdir", os.getcwd()))
    output = options.get("--output", f"slurm-{job_id}.out").replace("%j", str(job_id))
    Path(workdir, output).parent.mkdir(parents=True, exist_ok=True)
    exit_file = JOBS / f"{job_id}.exit"
    env = dict(os.environ, SLURM_JOB_ID=str(job_id), SLURM_JOBID=str(job_id),
               SLURM_CPUS_PER_TASK=str(options.get("--cpus-per-task", 1)))
    script = JOBS / f"{job_id}.sh"
    script.write_text(f"#!/bin/sh\n{wrap}\n")
    # Like SLURM: the job is over when its script ends, and what it leaves running is killed
    run = ('setsid sh "$1" & pid=$!; echo $pid > "$3.tmp"; mv "$3.tmp" "$3"; wait $pid; code=$?; '
           'kill -KILL -- -$pid 2> /dev/null; echo $code > "$2"')
    pid_file = JOBS / f"{job_id}.pid"
    with open(Path(workdir, output), "w") as log:
        subprocess.Popen(["bash", "-c", run, "job", str(script), str(exit_file), str(pid_file)],
                         cwd=workdir, env=env, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
    while not pid_file.exists():
        time.sleep(0.01)
    record = {"id": job_id, "name": options.get("--job-name"), "pid": int(pid_file.read_text()),
              "options": {k: v for k, v in options.items() if k != "--comment"},
              "rule": options.get("--comment")}
    (JOBS / f"{job_id}.json").write_text(json.dumps(record))
    with open(STATE / "sbatch_calls.tsv", "a") as calls:
        calls.write(f"{job_id}\t{record['rule']}\t{json.dumps(record['options'])}\n")
    print(job_id)


def job_state(job_id):
    exit_file = JOBS / f"{job_id}.exit"
    if not exit_file.exists():
        return "RUNNING"
    return "COMPLETED" if exit_file.read_text().strip() == "0" else "FAILED"


def sacct(args):
    if "--name" in args:
        name = args[args.index("--name") + 1]
        for record_file in sorted(JOBS.glob("*.json")):
            record = json.loads(record_file.read_text())
            if record["name"] == name:
                print(f"{record['id']}|{job_state(record['id'])}")
    else:  # account query
        print(ACCOUNT)


def scancel(args):
    """SIGTERM to all the processes of the job, then SIGKILL after 30 s (default KillWait of SLURM)."""
    for job_id in (a for a in " ".join(args).split() if a.isdigit()):
        record_file = JOBS / f"{job_id}.json"
        if record_file.exists() and job_state(job_id) == "RUNNING":
            group = json.loads(record_file.read_text())["pid"]
            try:
                os.killpg(group, signal.SIGTERM)
            except ProcessLookupError:
                continue
            end = f"for i in $(seq 30); do kill -0 -- -{group} || exit; sleep 1; done; kill -KILL -- -{group}"
            subprocess.Popen(["bash", "-c", end], start_new_session=True,
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def srun(args):
    # srun -n1 --cpu-bind=q --cpus-per-task=N <command...>: drop the options
    while args and args[0].startswith("-"):
        args = args[1:]
    os.execvp(args[0], args)


def main():
    command, args = Path(sys.argv[0]).name, sys.argv[1:]
    if command == "sbatch":
        sbatch(args)
    elif command == "sacct":
        sacct(args)
    elif command == "srun":
        srun(args)
    elif command == "scancel":
        scancel(args)
    elif command in ("sacctmgr", "sshare"):
        print(ACCOUNT)
    elif command == "sinfo":
        if any(arg.startswith("--format=%P|%c|%m|%l") for arg in args):  # ridge cluster-setup
            print("\n".join("|".join(str(value) for value in node) for node in NODES))
        else:  # Snakemake
            print("PARTITION\n" + "\n".join(dict.fromkeys(node[0] for node in NODES)))
    elif command == "squeue":
        jobs = [record_file.stem for record_file in sorted(JOBS.glob("*.json"))]
        print("\n".join(job_id for job_id in jobs if job_state(job_id) == "RUNNING"))
    elif command == "scontrol":
        pass
    else:
        sys.exit(f"fake_slurm: unknown command {command}")


if __name__ == "__main__":
    main()
