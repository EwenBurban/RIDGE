"""Each problem of the input files must be found before the analysis starts."""

import gzip

import pytest
import yaml

from ridge.checks import check_config
from ridge.config import load, schema_errors
from ridge.workdir import prepare


def check(work_dir, mode="all", **changes):
    config = load(work_dir / "config.yaml")
    config.update(changes)
    return check_config({key: value for key, value in config.items() if value is not None}, mode, work_dir)


def edit(path, old, new):
    text = path.read_text()
    assert old in text
    path.write_text(text.replace(old, new, 1))


def test_mini_dataset_is_valid(mini):
    report = check(mini)
    assert report.errors == []
    assert "cor: 30 individuals, cnx: 30 individuals" in report.notes
    assert "2 contigs, 108 windows of 50000 bp" in report.notes


def test_v1_0_config_is_valid(mini):
    assert check(mini, config_yaml="config.yaml", container_path="/somewhere/container").ok


@pytest.mark.parametrize("changes, message", [
    ({"ploidy": 3}, "ploidy: 3 is not one of [1, 2]"),
    ({"mu": "fast"}, "mu: 'fast' is not a number"),
    ({"mu": None}, "'mu' is a required property"),
    ({"Nref": None, "N_min": None}, "needs the prior bounds Nref, N_min. Run the scan mode first"),
    ({"N_min": 5e6}, "N_min must be lower than N_max"),
    ({"Pbarrier_max": 2}, "Pbarrier_max must be between 0 and 1"),
    ({"M_min": 0}, "M_min must be greater than 0"),
    ({"homo_rec_rate": "NA"}, "homo_rec_rate is needed"),
    ({"homo_rec": False}, "rec_rate_map is needed"),
    ({"nLoci": 0}, "nLoci must be at least 1, or -1"),
    ({"nLoci": 5000}, "greater than the number of windows (108)"),
    ({"vcf_file": "absent.vcf"}, "vcf_file: no file"),
    ({"nameA": "other"}, "no column 'other', found: cor, cnx"),
    ({"nameA": "cnx"}, "same population"),
])
def test_wrong_config(mini, changes, message):
    report = check(mini, **changes)
    assert any(message in error for error in report.errors), report.errors


def test_all_the_loci(mini):
    assert check(mini, nLoci=-1).ok


def test_scan_mode_does_not_need_prior_bounds(mini):
    assert check(mini, mode="scan", Nref=None, N_min=None, N_max=None, Tsplit_min=None, Tsplit_max=None).ok


def test_missing_bounds_show_the_suggested_values(mini):
    (mini / "prior_bound_suggestion.txt").write_text("prior_bound values\nN_ref 95000\nN_min 42500\n")
    report = check(mini, Nref=None)
    assert "Nref: 95000\n    N_min: 42500" in report.errors[0]


def test_empty_popfile_cell(mini):
    """R would count it as an individual."""
    with open(mini / "popfile.csv", "a") as handle:
        handle.write(",\n")
    assert any("empty cells in column 'cor'" in error for error in check(mini).errors)


def test_na_popfile_cell(mini):
    with open(mini / "popfile.csv", "a") as handle:
        handle.write("NA,NA\n")
    assert check(mini).ok


def test_individual_absent_from_vcf(mini):
    edit(mini / "popfile.csv", "D01", "D999")
    assert any("not in the VCF: D999" in error for error in check(mini).errors)


def test_population_name_that_r_changes(mini):
    edit(mini / "popfile.csv", "cor", "cor-1")
    assert any("rename the column 'cor-1'" in error for error in check(mini, nameA="cor-1").errors)


def test_contig_data_separated_by_spaces(mini):
    path = mini / "contig_data.txt"
    path.write_text(path.read_text().replace("\t", " "))
    assert any("tab-separated columns expected" in error for error in check(mini).errors)


def test_contig_name_with_a_dash(mini):
    edit(mini / "contig_data.txt", "scaffold_75", "scaffold-75")
    errors = check(mini).errors
    assert any("contig name 'scaffold-75' contains" in error for error in errors)
    assert any("not in the VCF: scaffold-75" in error for error in errors)


def test_compressed_vcf_without_gz(mini):
    (mini / "mini.vcf.gz").rename(mini / "mini.vcf")
    assert any("must end with .gz" in error for error in check(mini, vcf_file="mini.vcf").errors)


def test_haploid_vcf(mini):
    with gzip.open(mini / "mini.vcf.gz", "rt") as handle:
        lines = [line for _, line in zip(range(2000), handle)]
    header = [line for line in lines if line.startswith("#")]
    record = lines[len(header)].split("\t")
    record[8:] = ["GT"] + ["0"] * (len(record) - 9)
    (mini / "haploid.vcf").write_text("".join(header) + "\t".join(record) + "\n")
    report = check(mini, vcf_file="haploid.vcf")
    assert report.ok and any("have 1 allele(s)" in warning for warning in report.warnings)


def test_truncated_vcf_line(mini):
    with gzip.open(mini / "mini.vcf.gz", "rt") as handle:
        lines = [line for _, line in zip(range(100), handle)]
    (mini / "cut.vcf").write_text("".join(lines) + "scaffold_75\t12\n")
    assert any("one genotype per individual" in error for error in check(mini, vcf_file="cut.vcf").errors)


def test_scan_without_suggestion(mini):
    (mini / "prior_bound_suggestion.txt").write_text("prior_bound values\nN_ref NA\n")
    assert "Run the scan mode first" in check(mini, Nref=None).errors[0]


def test_recombination_map(mini):
    (mini / "map.txt").write_text("chr\tstart\tend\tr\n1\t1\t3000000\t1e-8\n")
    report = check(mini, homo_rec=False, rec_rate_map="map.txt")
    assert report.ok and any("scaffold_78" in warning for warning in report.warnings)


def test_path_that_the_scripts_cannot_read(mini):
    directory = mini.with_name("my data=1")
    mini.rename(directory)
    assert any("these characters: space =" in error for error in check(directory).errors)


def test_new_analysis_from_vcf(mini, tmp_path):
    written, contigs = prepare(tmp_path / "new", mini / "mini.vcf.gz")
    config = load(tmp_path / "new" / "config.yaml")
    assert contigs == 2 and len(written) == 2
    assert schema_errors(config) == []
    assert config["vcf_file"] == str(mini / "mini.vcf.gz")
    assert (tmp_path / "new" / "contig_data.txt").read_text() == (mini / "contig_data.txt").read_text()
    with pytest.raises(FileExistsError):
        prepare(tmp_path / "new", None)


def test_new_analysis_keeps_contig_data(mini):
    (mini / "config.yaml").unlink()
    (mini / "contig_data.txt").write_text("mine")
    assert prepare(mini, mini / "mini.vcf.gz")[0] == [mini / "config.yaml"]
    assert load(mini / "config.yaml")["vcf_file"] == "mini.vcf.gz"
    assert (mini / "contig_data.txt").read_text() == "mine"


def test_template_has_every_key_of_the_schema(tmp_path):
    from ridge.config import SCHEMA_FILE
    prepare(tmp_path, None)
    text = (tmp_path / "config.yaml").read_text()
    for key in yaml.safe_load(SCHEMA_FILE.read_text())["properties"]:
        assert f"{key}:" in text or key in ("mode", "work_dir", "containers"), key


def test_contigs_shorter_than_a_window(mini):
    assert not any("shorter than window_size" in warning for warning in check(mini).warnings)
    report = check(mini, window_size=10_000_000, nLoci=-1)
    assert report.ok and any("2 of 2 contigs are shorter than window_size" in w for w in report.warnings)
