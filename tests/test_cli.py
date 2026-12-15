"""Commands of `ridge`, with Snakemake in dry-run."""

import json
import os
import pty
import shlex
import subprocess
import sys
import time

import pytest
import yaml

from ridge import launch, settings, slurm
from ridge.config import load


def ridge(*args, code=0):
    result = subprocess.run([sys.executable, "-m", "ridge", *map(str, args)], capture_output=True, text=True)
    output = result.stdout + result.stderr
    assert result.returncode == code, output
    return output


def job_count(output):
    return int(next(line.split()[1] for line in output.splitlines() if line.startswith("total ")))


@pytest.mark.parametrize("mode, jobs", [("scan", 4), ("prior", 5), ("test", 22), ("all_no_vis", 152), ("all", 156)])
def test_dry_run_of_each_mode(mini, mode, jobs):
    output = ridge("run", mini / "config.yaml", "--mode", mode, "--dry-run")
    assert job_count(output) == jobs


def test_dry_run_options_for_snakemake(mini):
    output = ridge("run", mini / "config.yaml", "--mode", "all", "-n", "--", "--until", "generate_segmentation")
    assert job_count(output) == 1
    assert "--config cannot be given" in ridge("run", mini / "config.yaml", "--", "--config", "mu=1", code=1)


def test_run_stops_before_snakemake(mini, images):
    config = mini / "config.yaml"
    (mini / "posterior.txt").touch()
    assert "whole analysis" in ridge("run", config, "--mode", "test", code=1)
    (mini / ".snakemake" / "locks").mkdir(parents=True)
    (mini / ".snakemake" / "locks" / "0.input.lock").touch()
    assert "ridge unlock" in ridge("run", config, code=1)
    (mini / "popfile.csv").unlink()
    assert "not started" in ridge("run", config, code=1)


def test_run_without_images(mini):
    assert "ridge install" in ridge("run", mini / "config.yaml", code=1)


def test_run_without_config(tmp_path):
    assert "ridge init" in ridge("run", tmp_path / "absent.yaml", code=1)


def test_unlock(mini):
    assert "not locked" in ridge("unlock", mini / "config.yaml")
    locks = mini / ".snakemake" / "locks"
    locks.mkdir(parents=True)
    (locks / "0.input.lock").write_text("x\n")
    ridge("unlock", mini / "config.yaml")
    assert not launch.is_locked(mini)


def test_clean_keeps_results_then_inputs(mini):
    (mini / "modelComp" / "SI_1N_0").mkdir(parents=True)
    (mini / "posterior.txt").touch()
    (mini / "notes.txt").touch()
    ridge("clean", mini / "config.yaml", code=1)  # no confirmation
    assert (mini / "modelComp").exists()
    ridge("clean", mini / "config.yaml", "--yes")
    assert not (mini / "modelComp").exists() and (mini / "posterior.txt").exists()
    ridge("clean", mini / "config.yaml", "--all", "--yes")
    assert sorted(path.name for path in mini.iterdir()) == [
        "config.yaml", "contig_data.txt", "mini.vcf.gz", "notes.txt", "popfile.csv"]


def test_links_to_inputs_are_visible_in_the_containers(mini, tmp_path):
    for name in ("real", "project"):
        (tmp_path / name).mkdir()
    (mini / "mini.vcf.gz").rename(tmp_path / "real" / "data.vcf.gz")
    (tmp_path / "project" / "link.vcf.gz").symlink_to("../real/data.vcf.gz")
    (mini / "mini.vcf.gz").symlink_to(tmp_path / "project" / "link.vcf.gz")
    binds = launch.bind_dirs(load(mini / "config.yaml"), mini)
    assert binds == [launch.SCRIPTS_DIR, tmp_path / "project", tmp_path / "real"]


################################ SLURM ################################

def test_profile_must_be_chosen_on_a_cluster(mini, fake_slurm):
    assert "--profile slurm" in ridge("run", mini / "config.yaml", "--dry-run", code=1)
    ridge("run", mini / "config.yaml", "--dry-run", "--profile", "local")


def test_cluster_setup(mini, fake_slurm):
    output = ridge("cluster-setup", "--yes", "--long-partition", "long")
    assert "fast (default): 24 h, nodes up to 54 CPUs and 256 GB" in output
    profile = launch.load_profile(settings.slurm_profile())
    assert profile["default-resources"] == {"runtime": 1440, "slurm_account": "ridge_test", "slurm_partition": "fast"}
    assert profile["max-threads"] == 50
    assert profile["set-resources"]["barrier_detection_current"] == {
        "slurm_partition": "long", "mem_mb": "min(30000 * threads * attempt, 243200)"}
    assert settings.load() == {"submit_partition": "long", "submit_time": 10080}
    # Used by default from now on
    output = ridge("run", mini / "config.yaml", "--dry-run", "--", "--quiet", "host")
    assert "Profile: slurm" in output and job_count(output) == 156
    assert "mem_mb=125000" in output and "mem_mb=240000" in output  # 50 and 8 CPUs
    assert "No partition 'other'" in ridge("cluster-setup", "--yes", "--partition", "other", code=1)


def test_requests_fit_small_nodes(fake_slurm):
    small = slurm.Partition("small", True, 16, 64000, 600)
    profile = slurm.build_profile(None, small, small)
    assert profile["max-threads"] == 16
    assert profile["default-resources"] == {"runtime": 600, "slurm_partition": "small"}
    assert profile["set-resources"]["estimation_posterior_and_model_weight"] == {
        "mem_mb": "min(30000 * threads * attempt, 60800)"}


def test_packaged_profile_without_information():
    profile = slurm.build_profile(None, None, None)
    assert profile == yaml.safe_load((slurm.PACKAGED_PROFILE / slurm.PROFILE_FILE).read_text())


@pytest.mark.parametrize("text, expected", [
    ("1-00:00:00", 1440), ("30-12:30:00", 43950), ("04:00:00", 240), ("30:00", 30), ("infinite", None), ("n/a", None)])
def test_slurm_durations(text, expected):
    assert slurm.minutes(text) == expected


def test_submit(mini, images, fake_slurm):
    ridge("cluster-setup", "--yes", "--long-partition", "long")
    # The main job itself only does a dry-run here
    output = ridge("run", mini / "config.yaml", "--submit", "--mode", "scan", "-j", "7", "--", "--dry-run")
    assert "Main process submitted: job 1001" in output
    _, _, options = (fake_slurm / "sbatch_calls.tsv").read_text().strip().split("\t")
    options = json.loads(options)
    assert options["--partition"] == "long" and options["--time"] == "10080"
    assert options["--account"] == "ridge_test" and options["--cpus-per-task"] == "1"
    assert options["--chdir"] == str(mini)


def test_scancel_leaves_time_to_cancel_the_jobs(fake_slurm, tmp_path):
    """At scancel, the main process must be able to finish: it has to cancel its own jobs."""
    code = ("import signal, time\n"
            "def stop(*_):\n    time.sleep(1); open('cancelled', 'w'); raise SystemExit\n"
            "signal.signal(signal.SIGTERM, stop); open('started', 'w'); time.sleep(60)")
    (tmp_path / "logs").mkdir()
    submit = slurm.submit_command({}, tmp_path, shlex.join([sys.executable, "-c", code]), None, None)
    job_id = subprocess.run(submit, capture_output=True, text=True, check=True).stdout.strip()

    def wait_for(name):
        for _ in range(100):
            if (tmp_path / name).exists():
                return True
            time.sleep(0.1)
        return False

    assert wait_for("started")
    subprocess.run(["scancel", job_id], check=True)
    assert wait_for("cancelled")


def test_submit_needs_slurm(mini, images):
    assert "--profile slurm" in ridge("run", mini / "config.yaml", "--submit", code=1)


@pytest.mark.parametrize("args, columns, shown", [
    ([], 100, True), (["--help"], 100, True), (["run", "--help"], 100, True), (["check", "absent.yaml"], 100, True),
    (["--version"], 100, False), (["--help"], 40, False)])
def test_logo_in_a_terminal(args, columns, shown):
    terminal, process_side = pty.openpty()
    with subprocess.Popen([sys.executable, "-m", "ridge", *args], stdout=process_side, stderr=process_side,
                          env={**os.environ, "COLUMNS": str(columns)}):
        os.close(process_side)
        output = b""
        try:
            while part := os.read(terminal, 4096):
                output += part
        except OSError:  # the terminal is closed at the end of the process
            pass
    os.close(terminal)
    assert output.decode().count("▐░█▀▀▀▀█░█▀▀") == shown


def test_no_logo_in_a_file():
    result = subprocess.run([sys.executable, "-m", "ridge", "--help"], capture_output=True, text=True)
    assert "Usage" in result.stdout and "░" not in result.stdout
