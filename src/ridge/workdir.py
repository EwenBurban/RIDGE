"""Prepare and clean the work directory of an analysis."""

import gzip
import os
import re
import shutil
from pathlib import Path

from ridge.config import PACKAGE_DIR

# What the workflow writes in the work directory
SIMULATIONS = ("modelComp", "sim_locus", "sim_posterior", ".ridge/unused_simulations")
RESULTS = (
    "genome_segmentation.txt", "ABCstat_locus.txt", "prior_bound_suggestion.txt", "locus_datafile",
    "bed_global_dataset.txt", "ABCstat_global.txt", "gof_prior.txt", "gof_posterior.txt", "posterior.txt",
    "point_posterior.txt", "model_weight.txt", "class_error_data.txt", "Pbarrier.txt",
    "barrier_proportion_and_ratio.txt", "confusion_matrix_barrier.txt", "variable_importance_barrier.txt",
    "visual_posterior.pdf", "visual_model_weight.pdf", "QC_plot", "Rplots.pdf", "check_modelComp_done.log",
    "logs", ".ridge", ".snakemake",
)


def vcf_contigs(vcf: Path) -> list[tuple[str, int]]:
    """Names and lengths of the contigs, from the ##contig lines of the header."""
    contigs = []
    with (gzip.open if vcf.name.endswith("gz") else open)(vcf, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("##"):
                break
            name = re.search(r"^##contig=.*[<,]ID=([^,>]+)", line)
            length = re.search(r"[<,]length=([0-9]+)", line)
            if name and length:
                contigs.append((name.group(1), int(length.group(1))))
    return contigs


def prepare(directory: Path, vcf: Path | None) -> tuple[list[Path], int]:
    """Write config.yaml, and contig_data.txt if there is none. Never overwrites a file."""
    directory.mkdir(parents=True, exist_ok=True)
    if (directory / "config.yaml").exists():
        raise FileExistsError(17, "File exists", str(directory / "config.yaml"))
    contigs = vcf_contigs(vcf) if vcf else []
    vcf_name = "my_data.vcf.gz"
    if vcf:
        inside = vcf.absolute().parent == directory.absolute()
        vcf_name = vcf.name if inside else str(vcf.absolute())
    template = (PACKAGE_DIR / "templates" / "config.yaml").read_text(encoding="utf-8")
    files = {directory / "config.yaml": template.replace("__VCF_FILE__", vcf_name)}
    if contigs and not (directory / "contig_data.txt").exists():
        rows = [f"{name}\t{length}\t{index}" for index, (name, length) in enumerate(contigs, start=1)]
        files[directory / "contig_data.txt"] = "\n".join(["contig_name\tcontig_length\tindex", *rows]) + "\n"
    for path, text in files.items():
        path.write_text(text, encoding="utf-8")
    return list(files), len(contigs)


def removable(work_dir: Path, config: dict, everything: bool) -> list[Path]:
    """Files written by RIDGE: the simulations, or all of them. Input files are never listed."""
    names = (*SIMULATIONS[:3], *RESULTS) if everything else SIMULATIONS
    inputs = {(work_dir / str(config[key])).absolute()
              for key in ("vcf_file", "contig_data", "popfile", "rec_rate_map") if key in config}
    paths = [work_dir / name for name in names]
    return [path for path in paths if path.exists() and path.absolute() not in inputs]


def size_mb(path: Path) -> float:
    if not path.is_dir():
        return path.stat().st_size / 1e6
    return sum(os.lstat(Path(root, name)).st_size for root, _, names in os.walk(path) for name in names) / 1e6


def remove(paths: list[Path]):
    for path in paths:
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path)
        else:
            path.unlink()
