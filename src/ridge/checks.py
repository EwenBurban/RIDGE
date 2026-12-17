"""Check the input files of an analysis before starting it.

Each check corresponds to an assumption of the scripts of the workflow: some
would fail after hours of computation, others would give wrong results silently.
"""

import csv
import gzip
import re
from dataclasses import dataclass, field
from itertools import islice
from pathlib import Path

from ridge.config import PRIOR_KEYS_REQUIRED, schema_errors, suggested_bounds, with_defaults

RECORDS_READ = 1000  # first records of the VCF that are looked at
NAMES_SHOWN = 5

# The scripts read key=value arguments and are called by unquoted shell commands
SAFE_PATH = re.compile(r"[\w./@%~-]+")
# read.table changes the other column names (check.names)
R_COLUMN_NAME = re.compile(r"([A-Za-z]|\.(?![0-9]))[A-Za-z0-9._]*")


@dataclass
class Report:
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.errors


def some(names) -> str:
    names = [str(name) for name in names]
    more = f" and {len(names) - NAMES_SHOWN} more" if len(names) > NAMES_SHOWN else ""
    return ", ".join(names[:NAMES_SHOWN]) + more


def check_config(config: dict, mode: str, work_dir: Path) -> Report:
    report = Report()
    report.errors += schema_errors(config)
    if report.errors:
        return report  # the other checks need valid values
    config = with_defaults(config)
    check_bounds(config, mode, work_dir, report)

    paths = {"work directory": str(work_dir)}
    files = {}
    for key in ("vcf_file", "contig_data", "popfile", "rec_rate_map"):
        if key == "rec_rate_map" and config["homo_rec"]:
            continue
        path = work_dir / config[key]
        paths[key] = str(path)
        if path.is_file():
            files[key] = path
        elif key == "rec_rate_map" and config[key] == "NA":
            report.errors.append("rec_rate_map is needed when homo_rec is False")
        else:
            report.errors.append(f"{key}: no file {path}")
    for name, path in paths.items():
        refused = sorted(set(re.sub(SAFE_PATH, "", path)))
        if refused:
            characters = " ".join("space" if c == " " else c for c in refused)
            report.errors.append(f"{name}: RIDGE cannot use a path with these characters: {characters} ({path})")

    populations = check_popfile(files["popfile"], config, report) if "popfile" in files else {}
    contigs = check_contigs(files["contig_data"], config, report) if "contig_data" in files else {}
    if "vcf_file" in files:
        check_vcf(files["vcf_file"], config, populations, contigs, report)
    if "rec_rate_map" in files:
        check_rec_rate_map(files["rec_rate_map"], contigs, report)
    return report


def check_bounds(config, mode, work_dir, report):
    missing = [key for key in PRIOR_KEYS_REQUIRED if key not in config]
    if mode != "scan" and missing:
        message = f"Mode '{mode}' needs the prior bounds {', '.join(missing)}. "
        suggested = suggested_bounds(work_dir)
        if suggested:
            message += "Values suggested by the scan mode, to adapt and add to the config:\n    "
            message += "\n    ".join(suggested)
        else:
            message += "Run the scan mode first: it suggests values."
        report.errors.append(message)

    numbers = {key: float(config[key]) for key in
               (*PRIOR_KEYS_REQUIRED, "M_min", "M_max", "Pbarrier_max", "mu") if key in config}
    for key in ("mu", "Nref", "N_min", "M_min"):
        if numbers.get(key, 1) <= 0:
            report.errors.append(f"{key} must be greater than 0")
    if numbers.get("Tsplit_min", 0) < 0:
        report.errors.append("Tsplit_min must not be negative")
    if not 0 < numbers["Pbarrier_max"] <= 1:
        report.errors.append("Pbarrier_max must be between 0 and 1")
    for name in ("N", "Tsplit", "M"):
        low, high = f"{name}_min", f"{name}_max"
        if low in numbers and high in numbers and numbers[low] >= numbers[high]:
            report.errors.append(f"{low} must be lower than {high}")

    if config["homo_rec"] and str(config["homo_rec_rate"]) == "NA":
        report.errors.append("homo_rec_rate is needed when homo_rec is True")
    if config["nLoci"] < 1 and config["nLoci"] != -1:
        report.errors.append("nLoci must be at least 1, or -1 to use all the loci")


def check_popfile(path, config, report) -> dict[str, list[str]]:
    """Individuals of the two populations, by column name."""
    with open(path, newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle))
    header = rows[0] if rows else []
    names = [config["nameA"], config["nameB"]]
    if names[0] == names[1]:
        report.errors.append("nameA and nameB are the same population")
        return {}
    populations = {}
    for name in names:
        if name not in header:
            hint = "" if len(header) > 1 else " (columns must be separated by commas)"
            report.errors.append(f"popfile: no column '{name}', found: {some(header)}{hint}")
            continue
        if not R_COLUMN_NAME.fullmatch(name):
            report.errors.append(f"popfile: rename the column '{name}' with letters, digits, _ or . only, "
                                 "starting with a letter (R cannot read it)")
        column = header.index(name)
        values = [row[column] if column < len(row) else "" for row in rows[1:] if row]
        if any(not value.strip() for value in values):
            report.errors.append(f"popfile: empty cells in column '{name}', fill them with NA "
                                 "(empty cells would be counted as individuals)")
        individuals = [value for value in values if value.strip() and value != "NA"]
        if not individuals:
            report.errors.append(f"popfile: no individual in column '{name}'")
        duplicated = sorted({value for value in individuals if individuals.count(value) > 1})
        if duplicated:
            report.errors.append(f"popfile: individuals given twice in column '{name}': {some(duplicated)}")
        populations[name] = individuals
    if len(populations) == 2:
        shared = sorted(set(populations[names[0]]) & set(populations[names[1]]))
        if shared:
            report.errors.append(f"popfile: individuals in both populations: {some(shared)}")
        report.notes.append(", ".join(f"{name}: {len(individuals)} individuals"
                                      for name, individuals in populations.items()))
    return populations


def read_table(path, columns, name, report) -> list[dict]:
    """Rows of a tab-separated file that must have the given columns."""
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [column for column in columns if column not in (reader.fieldnames or [])]
        if missing:
            report.errors.append(f"{name}: no column {', '.join(missing)} in {path.name} "
                                 f"(tab-separated columns expected: {', '.join(columns)})")
            return []
        return list(reader)


def check_contigs(path, config, report) -> dict[str, dict]:
    """Length and index of each contig."""
    columns = ["contig_name", "contig_length"] + ([] if config["homo_rec"] else ["index"])
    contigs = {}
    for row in read_table(path, columns, "contig_data", report):
        name, length = row["contig_name"], row["contig_length"] or ""
        if not re.fullmatch(r"[1-9][0-9]*", length):
            report.errors.append(f"contig_data: the length of {name} is not a whole number: '{length}'")
            continue
        if name in contigs:
            report.errors.append(f"contig_data: {name} is given twice")
        if re.search(r"[:\s-]", name):
            report.errors.append(f"contig_data: the contig name '{name}' contains ':', '-' or a space, which "
                                 "RIDGE uses to write the position of the loci. Rename it here and in the VCF.")
        contigs[name] = {"length": int(length), "index": row.get("index")}
    if contigs:
        size = config["window_size"]
        windows = sum(-(-contig["length"] // size) for contig in contigs.values())
        report.notes.append(f"{len(contigs)} contigs, {windows} windows of {size} bp")
        short = [f"{name} ({contig['length']} bp)" for name, contig in contigs.items() if contig["length"] < size]
        if short:
            report.warnings.append(
                f"contig_data: {len(short)} of {len(contigs)} contigs are shorter than window_size ({size} bp): "
                f"{some(short)}. Each is used entirely, as a single shorter locus, but is simulated with the "
                "length window_size. To leave them out, remove them from contig_data.")
        if config["nLoci"] > windows:
            report.errors.append(f"nLoci ({config['nLoci']}) is greater than the number of windows ({windows})")
    return contigs


def check_vcf(path, config, populations, contigs, report):
    with open(path, "rb") as handle:
        magic = handle.read(2)
    compressed = magic == b"\x1f\x8b"
    if compressed != path.name.endswith("gz"):
        report.errors.append(f"vcf_file: {path.name} is {'' if compressed else 'not '}compressed, "
                             f"its name must {'' if compressed else 'not '}end with .gz")
        return
    header_contigs, samples, records = {}, None, []
    try:
        with (gzip.open if compressed else open)(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("##contig="):
                    name = re.search(r"[<,]ID=([^,>]+)", line)
                    length = re.search(r"[<,]length=([0-9]+)", line)
                    if name:
                        header_contigs[name.group(1)] = int(length.group(1)) if length else None
                elif line.startswith("#CHROM"):
                    samples = line.rstrip("\n").split("\t")[9:]
                    records = [record.rstrip("\n").split("\t") for record in islice(handle, RECORDS_READ)]
                    break
                elif not line.startswith("#"):
                    break
    except (OSError, EOFError, UnicodeDecodeError) as error:
        report.errors.append(f"vcf_file: cannot read {path.name}: {error}")
        return
    if samples is None:
        report.errors.append(f"vcf_file: {path.name} is not a VCF file (no #CHROM line)")
        return
    if not records:
        report.errors.append(f"vcf_file: {path.name} has no variant")
        return

    if any(len(record) != 9 + len(samples) for record in records):
        report.errors.append("vcf_file: some lines do not have one genotype per individual of the header")
        return

    for name, individuals in populations.items():
        missing = [individual for individual in individuals if individual not in samples]
        if missing:
            report.errors.append(f"popfile: individuals of {name} that are not in the VCF: {some(missing)}")
    if header_contigs:
        missing = [name for name in contigs if name not in header_contigs]
        if missing:
            report.errors.append(f"contig_data: contigs that are not in the VCF: {some(missing)}")
        different = [name for name, contig in contigs.items()
                     if header_contigs.get(name) not in (None, contig["length"])]
        if different:
            report.warnings.append(f"contig_data: lengths different from those of the VCF: {some(different)}")

    if any("GT" not in record[8].split(":") for record in records):
        report.errors.append("vcf_file: records without genotypes (GT)")
        return
    if any("," in record[4] for record in records):
        report.warnings.append("vcf_file: sites with more than two alleles. RIDGE expects biallelic sites: "
                               "filter them, for example with `bcftools view -m2 -M2 -v snps`.")
    ploidies = set()
    for record in records:
        position = record[8].split(":").index("GT")
        for sample in record[9:]:
            genotype = sample.split(":")[position]
            if genotype != ".":  # missing, whatever the ploidy
                ploidies.add(len(re.split(r"[/|]", genotype)))
    if ploidies and ploidies != {config["ploidy"]}:
        found = " and ".join(str(ploidy) for ploidy in sorted(ploidies))
        report.warnings.append(f"ploidy is {config['ploidy']}, but the genotypes of the VCF have {found} allele(s)")


def check_rec_rate_map(path, contigs, report):
    rows = read_table(path, ["chr", "start", "end", "r"], "rec_rate_map", report)
    if not rows:
        return
    in_map = {row["chr"] for row in rows}
    missing = [name for name, contig in contigs.items() if contig["index"] not in in_map]
    if missing:
        report.warnings.append("rec_rate_map: no value for these contigs, whose recombination rate will be 0 "
                               f"(their `index` in contig_data is not in the `chr` column): {some(missing)}")
