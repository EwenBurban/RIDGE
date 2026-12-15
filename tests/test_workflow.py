"""Consistency between the workflow, the command line and the images."""

import re

import yaml
from conftest import REPO

import ridge
from ridge.config import DEPRECATED_KEYS, SCHEMA_FILE, Mode

SNAKEFILE = (REPO / "src/ridge/workflow/Snakefile").read_text()
SCHEMA = yaml.safe_load(SCHEMA_FILE.read_text())
# Values that change the results; nLoci is passed to generate_segmentation, which ignores it
TRACKED = {"window_size", "nLoci", "nameA", "nameB", "ploidy", "mu", "Nref", "homo_rec", "homo_rec_rate",
           "hetero_theta", "nmultilocus", "nPosterior_locus", "ntree"}
UNUSED = {"generate_segmentation": {"nLoci"},
          "generate_abc_stat_global": {"window_size"},
          "generate_abc_stat_locus": {"window_size"},
          "generate_suggestion": {"window_size", "nameA", "nameB", "ploidy", "hetero_theta"}}


def rules():
    for block in re.split(r"^rule ", SNAKEFILE, flags=re.M)[1:]:
        yield block.split(":")[0], block


def test_versions_are_the_same():
    assert f'RIDGE_VERSION = "{ridge.__version__}"' in SNAKEFILE
    for definition in (REPO / "containers").glob("*.def"):
        assert f"org.opencontainers.image.version {ridge.__version__}" in definition.read_text()
    assert f"\nVERSION={ridge.__version__}\n" in (REPO / "install.sh").read_text()
    assert f"\nversion: {ridge.__version__}\n" in (REPO / "CITATION.cff").read_text()
    for document in ("README.md", "docs/manual.md", "install.sh"):
        tags = set(re.findall(r"(?:RIDGE/|-b )v([0-9.]+[0-9](?:rc[0-9]+)?)", (REPO / document).read_text()))
        assert tags == {ridge.__version__}, document


def test_conda_and_lock_versions_are_the_same():
    locked = dict(re.findall(r"^([\w-]+)==([^ ;\n]+)", (REPO / "requirements.lock").read_text(), re.M))
    conda = dict(re.findall(r"^  - ([\w-]+)=([0-9.]+)$", (REPO / "environment.yml").read_text(), re.M))
    for conda_name, name in (("snakemake-minimal", "snakemake"), ("typer", "typer"), ("jsonschema", "jsonschema"),
                             ("snakemake-executor-plugin-slurm",) * 2, ("pyyaml", "pyyaml")):
        assert f"{locked[name]}.".startswith(f"{conda[conda_name]}."), name


def test_modes_and_old_keys_are_the_same():
    assert [mode.value for mode in Mode] == SCHEMA["properties"]["mode"]["enum"]
    for key in DEPRECATED_KEYS:
        assert f'"{key}":' in SNAKEFILE


def test_config_values_of_shell_commands_are_declared_as_params():
    """Otherwise Snakemake keeps the old results when the value changes."""
    for rule, block in rules():
        used = TRACKED & set(re.findall(r"\{(\w+)\}", block.partition("shell:")[2]))
        declared = re.search(r"settings\(([^)]*)\)", block)
        declared = set(re.findall(r"'(\w+)'", declared.group(1))) if declared else set()
        assert used - UNUSED.get(rule, set()) == declared, rule


def test_every_shell_rule_has_a_container_and_a_log():
    for rule, block in rules():
        if "shell:" in block:
            assert "container: " in block and "log:" in block, rule
