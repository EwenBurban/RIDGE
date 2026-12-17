"""Scripts of the workflow, run in the real images (skipped if they are not in containers/build)."""

import shutil
import subprocess

import pytest
from conftest import REPO

SCRIPTS = REPO / "src/ridge/workflow/scripts"
IMAGES = REPO / "containers/build"
APPTAINER = shutil.which("apptainer") or shutil.which("singularity")  # before conftest.py changes PATH

pytestmark = pytest.mark.skipif(not APPTAINER or not (IMAGES / "ridge-r.sif").exists()
                                or not (IMAGES / "ridge-python.sif").exists(), reason="no images")


def run(image, *command, directory):
    result = subprocess.run([APPTAINER, "exec", "-B", f"{directory},{REPO}", IMAGES / image, *command],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout


@pytest.mark.parametrize("contigs, windows", [
    ({"big": 1200, "small": 300, "exact": 500},
     ["big 1 500", "big 501 1000", "big 1001 1200", "small 1 300", "exact 1 500"]),
    ({"small": 300, "smaller": 20}, ["small 1 300", "smaller 1 20"]),
])
def test_contigs_shorter_than_a_window(tmp_path, contigs, windows):
    rows = [f"{name}\t{length}\t{i}" for i, (name, length) in enumerate(contigs.items(), 1)]
    (tmp_path / "contigs.txt").write_text("\n".join(["contig_name\tcontig_length\tindex", *rows]) + "\n")
    output = run("ridge-r.sif", "Rscript", SCRIPTS / "generate_genome_segmentation.R",
                 f"contig_file={tmp_path}/contigs.txt", "window_size=500", f"output={tmp_path}/windows.txt",
                 directory=tmp_path)
    lines = (tmp_path / "windows.txt").read_text().replace('"', "").replace("\t", " ").splitlines()
    assert lines == ["chr start end", *windows]
    assert "contigs are shorter than window_size (500 bp)" in output


def test_window_without_any_genotype(tmp_path):
    """Sites where every individual is missing made the computation of Fst fail."""
    samples = ["a1", "a2", "b1", "b2"]
    data, missing = ["0/1", "0/0", "1/1", "0/1"], ["./."] * 4
    vcf = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
           "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples])]
    for position in (10, 20, 30, 110, 120, 130):
        vcf.append("\t".join(["chr1", str(position), ".", "A", "T", ".", ".", ".", "GT",
                              *(data if position < 100 else missing)]))
    (tmp_path / "data.vcf").write_text("\n".join(vcf) + "\n")
    (tmp_path / "popfile.csv").write_text("A,B\na1,b1\na2,b2\n")
    (tmp_path / "windows.txt").write_text("chr\tstart\tend\nchr1\t1\t100\nchr1\t101\t200\n")
    output = run("ridge-python.sif", "python3", SCRIPTS / "vcf2abc.py", f"data={tmp_path}/data.vcf",
                 f"bed_file={tmp_path}/windows.txt", f"popfile={tmp_path}/popfile.csv", "nameA=A", "nameB=B",
                 "window_size=100", "locus_write=True", "global_write=False", f"output_dir={tmp_path}", "ploidy=2",
                 directory=tmp_path)
    loci = [line.split("\t")[0] for line in (tmp_path / "ABCstat_locus.txt").read_text().splitlines()]
    assert loci == ["dataset", "chr1:1-100"]
    assert "1 windows without any genotype in the two populations are rejected: chr1:101-200" in output
