import os
import shutil
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent


@pytest.fixture(autouse=True)
def isolated(monkeypatch, tmp_path):
    """No settings, images or SLURM of the user; a stand-in for the apptainer command
    (Snakemake only asks for its version during a dry-run)."""
    binaries = tmp_path / "bin"
    binaries.mkdir()
    apptainer = binaries / "apptainer"
    apptainer.write_text("#!/bin/sh\necho 'apptainer version 1.6.0'\n")
    apptainer.chmod(0o755)
    monkeypatch.setenv("PATH", f"{binaries}:/usr/bin:/bin")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "data"))
    monkeypatch.setenv("RIDGE_IMAGE_DIR", str(tmp_path / "images"))
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)


@pytest.fixture
def fake_slurm(monkeypatch, tmp_path):
    monkeypatch.setenv("FAKE_SLURM_DIR", str(tmp_path / "fake_slurm"))
    monkeypatch.setenv("PATH", f"{REPO / 'tests' / 'fake_slurm' / 'bin'}:{os.environ['PATH']}")
    return tmp_path / "fake_slurm"


@pytest.fixture
def images(tmp_path):
    """Empty files in place of the images."""
    from ridge import images as module
    (tmp_path / "images").mkdir()
    for name in module.IMAGES.values():
        (tmp_path / "images" / module.file_name(name)).touch()


@pytest.fixture
def mini(tmp_path):
    """Work directory with the mini dataset."""
    work_dir = tmp_path / "mini"
    work_dir.mkdir()
    for name in ("config.yaml", "popfile.csv", "contig_data.txt", "mini.vcf.gz"):
        shutil.copy(REPO / "tests" / "data" / "mini" / name, work_dir)
    return work_dir
