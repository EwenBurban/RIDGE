"""Command line of RIDGE."""

import importlib.metadata
import os
import platform
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Annotated, Optional

import typer
from typer.core import TyperGroup

from ridge import __version__, checks, images, launch, settings, slurm, workdir
from ridge.config import PACKAGE_DIR, ConfigError, Mode, load, suggested_bounds, work_dir_of


class GroupWithLogo(TyperGroup):
    """Shows the logo first, whatever the command, and before the help."""

    def parse_args(self, ctx, args):
        if args[:1] != ["--version"]:
            show_logo()
        return super().parse_args(ctx, args)


def show_logo():
    """Only in a terminal wide enough: not in files, pipes and logs."""
    logo = (PACKAGE_DIR / "logo.txt").read_text(encoding="utf-8")
    if sys.stdout.isatty() and shutil.get_terminal_size().columns >= max(map(len, logo.splitlines())):
        typer.echo(logo)


app = typer.Typer(
    cls=GroupWithLogo,
    no_args_is_help=True,
    add_completion=False,
    rich_markup_mode="rich",
    context_settings={"help_option_names": ["-h", "--help"]},
    help="""RIDGE: detection of barriers to gene flow between two populations, with ABC random forests.

Usual steps:

  1. [bold]ridge install[/bold]: download the software images (once)
  2. [bold]ridge cluster-setup[/bold]: describe your SLURM cluster (once, on a cluster)
  3. [bold]ridge init my_analysis --vcf data.vcf.gz[/bold]: prepare a directory
  4. [bold]ridge run my_analysis/config.yaml --mode scan[/bold]: get suggested prior bounds
  5. [bold]ridge run my_analysis/config.yaml --mode all[/bold]: whole analysis""",
)

ConfigArgument = Annotated[Path, typer.Argument(help="Config file of the analysis.", show_default=True)]
WorkDirOption = Annotated[Optional[Path], typer.Option(
    "--work-dir", "-d", help="Directory of the inputs and results. Default: `work_dir` of the config, "
                             "else the directory of the config file.")]
ModeOption = Annotated[Optional[Mode], typer.Option(
    "--mode", "-m", help="scan: summary statistics and suggested prior bounds. "
                         "test: quick check of the priors with few simulations. "
                         "all: whole analysis. all_no_vis: the same without plots. "
                         "prior: statistics of the observed data only. "
                         "Default: `mode` of the config, else all.")]


def success(message):
    typer.secho(f"✓ {message}", fg="green")


def warn(message):
    typer.secho(f"! {message}", fg="yellow", err=True)


def fail(message, hint=None):
    """Show an error and stop."""
    typer.secho(f"✗ {message}", fg="red", err=True)
    if hint:
        typer.echo(f"  {hint}", err=True)
    raise typer.Exit(1)


def show_report(report: checks.Report):
    for note in report.notes:
        typer.echo(f"  {note}")
    for warning in report.warnings:
        warn(warning)
    for error in report.errors:
        typer.secho(f"✗ {error}", fg="red", err=True)


def read_config(config_path: Path, work_dir: Path | None, mode: Mode | None):
    """Config, work directory and mode, from the options and the config file."""
    try:
        config = load(config_path)
    except ConfigError as error:
        fail(error, "To create a config file: ridge init")
    return config, work_dir_of(config, config_path, work_dir), mode.value if mode else str(config.get("mode", "all"))


def show_version(value: bool):
    if value:
        typer.echo(f"RIDGE {__version__}")
        raise typer.Exit()


@app.callback()
def main(version: Annotated[bool, typer.Option("--version", callback=show_version, is_eager=True,
                                               help="Show the version and exit.")] = False):
    pass


################################ Analysis ################################

@app.command(rich_help_panel="Analysis")
def init(
    directory: Annotated[Path, typer.Argument(help="Directory of the analysis (created if needed).")] = Path("."),
    vcf: Annotated[Optional[Path], typer.Option(
        "--vcf", help="VCF file of the analysis: its name is written in the config, and "
                      "contig_data.txt is made from its header.")] = None,
):
    """Prepare the directory of a new analysis: config.yaml, contig_data.txt."""
    if vcf and not vcf.is_file():
        fail(f"No file {vcf}")
    try:
        written, contigs = workdir.prepare(directory, vcf)
    except FileExistsError as error:
        fail(f"{error.filename} already exists", "Edit it, or choose another directory.")
    for path in written:
        success(f"{path} written")
    if (directory / "contig_data.txt") not in written and (directory / "contig_data.txt").exists():
        typer.echo("  contig_data.txt was already there: kept")
    elif vcf and not contigs:
        warn("The header of the VCF does not give the length of the contigs: write contig_data.txt yourself")
    elif contigs > 100:
        warn(f"The VCF has {contigs} contigs: remove the smallest ones from contig_data.txt")
    popfile = "" if (directory / "popfile.csv").exists() else """, for example
       popA,popB
       ind1,ind4
       ind2,NA"""
    typer.echo(f"""
Next steps:
  1. popfile.csv in {directory} gives the individuals, one column per population{popfile}
  2. Fill in {directory / 'config.yaml'}
  3. ridge check {directory / 'config.yaml'} --mode scan
  4. ridge run {directory / 'config.yaml'} --mode scan""")


@app.command(rich_help_panel="Analysis")
def check(config_path: ConfigArgument = Path("config.yaml"), mode: ModeOption = None,
          work_dir: WorkDirOption = None):
    """Check the config and the input files, without running anything."""
    config, work_dir, mode_name = read_config(config_path, work_dir, mode)
    typer.echo(f"Checking {config_path} for mode '{mode_name}', work directory {work_dir}")
    report = checks.check_config(config, mode_name, work_dir)
    show_report(report)
    if not report.ok:
        raise typer.Exit(1)
    success("Ready to run")


@app.command(rich_help_panel="Analysis")
def run(
    config_path: ConfigArgument = Path("config.yaml"),
    snakemake_args: Annotated[Optional[list[str]], typer.Argument(
        help="After `--`: other options for Snakemake, e.g. `ridge run config.yaml -- --until gof_prior`.",
        show_default=False)] = None,
    mode: ModeOption = None,
    profile: Annotated[Optional[str], typer.Option(
        "--profile", "-p", help="local (this machine), slurm (one job per step), or a Snakemake profile directory. "
                                "Default: slurm after `ridge cluster-setup`, local on a machine without SLURM.")] = None,
    jobs: Annotated[Optional[int], typer.Option(
        "--jobs", "-j", min=1, help="local: number of CPUs to use (default: all). "
                                    "slurm: number of simultaneous jobs (default: 100).")] = None,
    dry_run: Annotated[bool, typer.Option("--dry-run", "-n", help="Show the steps to run, and stop.")] = False,
    submit: Annotated[bool, typer.Option(
        "--submit", help="Run the main process itself as a SLURM job, instead of on the login node.")] = False,
    submit_partition: Annotated[Optional[str], typer.Option(help="Partition of the main job (--submit).")] = None,
    submit_time: Annotated[Optional[int], typer.Option(
        help="Time limit of the main job, in minutes (--submit). It must last as long as the analysis.")] = None,
    work_dir: WorkDirOption = None,
    overwrite: Annotated[bool, typer.Option(
        "--overwrite", help="Allow the test mode in a directory that has the results of a whole analysis.")] = False,
    skip_check: Annotated[bool, typer.Option("--skip-check", help="Do not check the input files first.")] = False,
):
    """Run an analysis. The same command resumes it after an interruption."""
    config, work_dir, mode_name = read_config(config_path, work_dir, mode)
    extra = tuple(snakemake_args or ())
    if "--config" in extra or "-C" in extra:
        fail("--config cannot be given after `--`", "Change the values in the config file instead.")
    profile_dir = choose_profile(profile)
    executor = launch.load_profile(profile_dir).get("executor", "local")
    if submit and executor == "local":
        fail("--submit needs the slurm profile", "Add --profile slurm.")

    if not skip_check:
        report = checks.check_config(config, mode_name, work_dir)
        show_report(report)
        if not report.ok:
            fail("The analysis was not started")
    if mode_name == "test" and (work_dir / "posterior.txt").exists() and not (overwrite or dry_run):
        fail(f"{work_dir} has the results of a whole analysis, whose simulations would be replaced by the few "
             "ones of the test mode", "Use another directory (--work-dir), or add --overwrite.")

    if not images.runtime():
        fail("Apptainer was not found", "Install it, or load it on a cluster (e.g. `module load apptainer`).")
    found = images.find()
    if len(found) < len(images.IMAGES) and not dry_run and "containers" not in config:
        fail("The RIDGE images are not installed", "Run: ridge install")
    if launch.is_locked(work_dir) and not dry_run:
        fail(f"{work_dir} is locked: RIDGE is already running there, or was killed",
             f"If it is not running: ridge unlock {config_path}")

    if submit and not dry_run:
        submit_main_process(config_path, work_dir, mode_name, profile_dir, jobs, submit_partition, submit_time,
                            overwrite, extra)
        return
    work_dir.mkdir(parents=True, exist_ok=True)
    launch.replace_process(launch.snakemake_command(
        config, config_path.resolve(), work_dir, mode_name, profile_dir, found, jobs, dry_run, extra=extra))


def choose_profile(name: str | None) -> Path:
    """Profile directory. Never runs an analysis on the login node of a cluster by default."""
    user_profile = settings.slurm_profile()
    if name is None:
        if user_profile.exists():
            name = "slurm"
            typer.echo("Profile: slurm (use --profile local to run on this machine)")
        elif slurm.available():
            fail("This machine has SLURM: choose where to run the steps",
                 "--profile slurm: as SLURM jobs (run `ridge cluster-setup` first)\n"
                 "  --profile local: on this machine (not on a login node)")
        else:
            name = "local"
    if name == "local":
        return launch.LOCAL_PROFILE
    if name == "slurm":
        if not slurm.available():
            fail("The sbatch command was not found", "Start RIDGE on the login node of your cluster, or use "
                                                     "--profile local.")
        if user_profile.exists():
            return user_profile
        warn("No SLURM profile yet, using default values. To set your account and partitions: ridge cluster-setup")
        return slurm.PACKAGED_PROFILE
    if not Path(name).is_dir():
        fail(f"No profile '{name}'", "Use local, slurm or a Snakemake profile directory.")
    return Path(name).resolve()


def submit_main_process(config_path, work_dir, mode_name, profile_dir, jobs, partition, runtime, overwrite, extra):
    command = [sys.executable, "-m", "ridge", "run", str(config_path.resolve()), "--mode", mode_name,
               "--profile", str(profile_dir), "--work-dir", str(work_dir), "--skip-check"]
    if jobs:
        command += ["--jobs", str(jobs)]
    if overwrite:
        command.append("--overwrite")
    if extra:
        command += ["--", *extra]
    saved = settings.load()
    sbatch = slurm.submit_command(launch.load_profile(profile_dir), work_dir, shlex.join(command),
                                  partition or saved.get("submit_partition"), runtime or saved.get("submit_time"))
    (work_dir / "logs").mkdir(parents=True, exist_ok=True)
    result = subprocess.run(sbatch, capture_output=True, text=True)
    if result.returncode != 0:
        fail("SLURM refused the job", result.stderr.strip())
    job_id = result.stdout.strip().split(";")[0]
    success(f"Main process submitted: job {job_id}")
    typer.echo(f"  Follow it: tail -f {work_dir}/logs/ridge_{job_id}.log\n"
               f"  Stop it:   scancel {job_id}")


@app.command(rich_help_panel="Analysis")
def unlock(config_path: ConfigArgument = Path("config.yaml"), work_dir: WorkDirOption = None):
    """Unlock a work directory after RIDGE was killed. Check first that it is not running there."""
    config, work_dir, _ = read_config(config_path, work_dir, None)
    if not launch.is_locked(work_dir):
        typer.echo(f"{work_dir} is not locked")
        return
    # The scan mode does not need the prior bounds
    launch.replace_process(launch.snakemake_command(
        config, config_path.resolve(), work_dir, "scan", launch.LOCAL_PROFILE, images.find(), unlock=True))


@app.command(rich_help_panel="Analysis")
def clean(
    config_path: ConfigArgument = Path("config.yaml"), work_dir: WorkDirOption = None,
    everything: Annotated[bool, typer.Option(
        "--all", help="Remove the results too: only the config and the input files are kept.")] = False,
    yes: Annotated[bool, typer.Option("--yes", "-y", help="Do not ask for confirmation.")] = False,
):
    """Remove the simulations of a finished analysis (the results are kept)."""
    config, work_dir, _ = read_config(config_path, work_dir, None)
    if launch.is_locked(work_dir):
        fail(f"{work_dir} is locked: RIDGE may be running there")
    paths = workdir.removable(work_dir, config, everything)
    if not paths:
        typer.echo("Nothing to remove")
        return
    for path in paths:
        typer.echo(f"  {workdir.size_mb(path):8.1f} MB  {path}")
    if not yes:
        typer.confirm("Remove them? This cannot be undone.", abort=True)
    workdir.remove(paths)
    success("Removed")


################################ Installation ################################

@app.command(rich_help_panel="Installation")
def install(
    image_dir: Annotated[Optional[Path], typer.Option(
        "--image-dir", help="Where to put the images, e.g. a directory shared by your team. "
                            "Remembered for the next commands.")] = None,
    from_dir: Annotated[Optional[Path], typer.Option(
        "--from-dir", help="Use the .sif files of this directory instead of downloading them.")] = None,
    force: Annotated[bool, typer.Option("--force", help="Replace the images already installed.")] = False,
):
    """Download the software images of RIDGE (about 650 MB). Needed once."""
    if not images.runtime():
        fail("Apptainer was not found", "Install it, or load it on a cluster (e.g. `module load apptainer`).")
    if image_dir:
        settings.update(image_dir=str(image_dir.resolve()))
    directory = images.install_dir()
    for name in images.IMAGES.values():
        target = directory / images.file_name(name)
        if target.exists() and not force:
            success(f"{target} is already installed")
            continue
        typer.echo(f"Installing {name} in {directory}")
        try:
            images.install(name, directory, from_dir.resolve() if from_dir else None)
        except (images.ImageError, OSError) as error:
            fail(error, "Without internet access: get the .sif files on another machine, then use --from-dir.")
        success(f"{target} installed and tested")


@app.command(rich_help_panel="Installation")
def doctor():
    """Check the installation: software, images, SLURM."""
    problems = 0

    def line(ok, message, hint=None):
        nonlocal problems
        typer.secho(f"{'✓' if ok else '✗'} {message}", fg="green" if ok else "red")
        if not ok:
            problems += 1
            typer.echo(f"  {hint}")

    line(True, f"RIDGE {__version__}, Python {platform.python_version()}, "
               f"Snakemake {importlib.metadata.version('snakemake')}")
    runtime = images.runtime()
    if runtime:
        result = subprocess.run([runtime, "--version"], capture_output=True, text=True)
        line(result.returncode == 0, f"{result.stdout.strip()} ({runtime})", result.stderr.strip())
    else:
        line(False, "Apptainer was not found", "Install it, or load it on a cluster (e.g. `module load apptainer`).")
    found = images.find()
    for key, name in images.IMAGES.items():
        if key not in found:
            line(False, f"Image {name} {__version__} is not installed", "Run: ridge install")
        elif runtime:
            try:
                count = len(images.versions(found[key]))
                line(True, f"Image {found[key]} runs ({count} software versions listed)")
            except images.ImageError as error:
                line(False, f"Image {found[key]} does not run", error)
    if slurm.available():
        profile = settings.slurm_profile()
        if profile.exists():
            defaults = launch.load_profile(profile).get("default-resources", {})
            line(True, f"SLURM profile {profile} (account {defaults.get('slurm_account', 'by default')}, "
                       f"partition {defaults.get('slurm_partition', 'by default')})")
        else:
            line(False, "SLURM is available but RIDGE has no profile", "Run: ridge cluster-setup")
    else:
        typer.echo("- No SLURM on this machine: the analyses run locally")
    if problems:
        raise typer.Exit(1)


@app.command(name="cluster-setup", rich_help_panel="Installation")
def cluster_setup(
    account: Annotated[Optional[str], typer.Option(help="SLURM account (project) of the jobs.")] = None,
    partition: Annotated[Optional[str], typer.Option(help="Partition of most jobs.")] = None,
    long_partition: Annotated[Optional[str], typer.Option(
        help="Partition of the longest jobs: random forests, and the main process of `ridge run --submit`.")] = None,
    yes: Annotated[bool, typer.Option("--yes", "-y", help="Do not ask questions: use the options and "
                                                          "the values found on the cluster.")] = False,
):
    """Write the SLURM profile: account, partitions, requests that fit the nodes."""
    if not slurm.available():
        fail("The sbatch command was not found", "Run this command on the login node of your cluster.")
    known = {p.name: p for p in slurm.partitions()}
    if known:
        typer.echo("Partitions of this cluster:")
        for p in known.values():
            limit = f"{p.time_limit / 60:g} h" if p.time_limit else "no time limit"
            typer.echo(f"  {p.name}{' (default)' if p.default else ''}: {limit}, "
                       f"nodes up to {p.cpus} CPUs and {p.memory / 1000:.0f} GB")
    found_accounts = slurm.accounts()
    if found_accounts:
        typer.echo(f"Your accounts: {', '.join(found_accounts)}")

    def ask(value, question, default):
        if value is not None or yes:
            return value or default
        return typer.prompt(question, default=default or "", show_default=bool(default)) or None

    account = ask(account, "Account (empty: SLURM default)", found_accounts[0] if found_accounts else None)
    partition = ask(partition, "Partition of most jobs (empty: SLURM default)",
                    next((p.name for p in known.values() if p.default), None))
    long_partition = ask(long_partition, "Partition of the longest jobs", partition)
    for name in (partition, long_partition):
        if name and known and name not in known:
            fail(f"No partition '{name}' on this cluster", f"Partitions: {', '.join(known)}")

    def describe(name):
        return known.get(name) or (slurm.Partition(name, False, 0, 0, None) if name else None)

    main_partition, longest = describe(partition), describe(long_partition)
    path = slurm.write_profile(slurm.build_profile(account, main_partition, longest), settings.slurm_profile())
    submit = {"submit_partition": long_partition}
    if longest and longest.time_limit:
        submit["submit_time"] = min(longest.time_limit, 7 * 1440)
    settings.update(**submit)
    success(f"{path} written")
    typer.echo("  `ridge run` now submits each step as a SLURM job. Try it with: ridge run config.yaml --dry-run")


if __name__ == "__main__":
    app()
