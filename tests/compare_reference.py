#!/usr/bin/env python3
"""Compare a RIDGE work directory with the V1.0 reference outputs.

Usage: compare_reference.py <work_dir> [reference_dir]

Deterministic outputs (no random sampling upstream) must match the reference
values, within a small relative tolerance. Outputs that depend on random
draws (locus sampling, simulations) are only checked for the same columns.
"""
import csv
import math
import sys
from pathlib import Path

EXACT = ["genome_segmentation.txt", "ABCstat_locus.txt", "prior_bound_suggestion.txt"]
SAME_COLUMNS = ["ABCstat_global.txt", "gof_prior.txt"]
REL_TOL = 1e-9


def read_table(path):
    with open(path, newline="") as handle:
        sample = handle.read(4096)
        handle.seek(0)
        delimiter = "\t" if "\t" in sample else " "
        return [row for row in csv.reader(handle, delimiter=delimiter) if row]


def same_value(a, b):
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    if math.isnan(x) and math.isnan(y):
        return True
    return math.isclose(x, y, rel_tol=REL_TOL, abs_tol=1e-12)


def compare_exact(new, ref):
    # Row order is not compared: vcf2abc.py walks contigs through a Python set,
    # whose order changes from one run to the next.
    a, b = read_table(new), read_table(ref)
    a, b = a[:1] + sorted(a[1:]), b[:1] + sorted(b[1:])
    if len(a) != len(b):
        return f"{len(a)} rows instead of {len(b)}"
    for i, (row_a, row_b) in enumerate(zip(a, b), start=1):
        if len(row_a) != len(row_b):
            return f"row {i}: {len(row_a)} columns instead of {len(row_b)}"
        for j, (x, y) in enumerate(zip(row_a, row_b), start=1):
            if not same_value(x, y):
                return f"row {i}, column {j}: {x!r} instead of {y!r}"
    return None


def compare_columns(new, ref):
    a, b = read_table(new)[0], read_table(ref)[0]
    return None if a == b else f"columns differ: {a} vs {b}"


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    work_dir = Path(sys.argv[1])
    ref_dir = Path(sys.argv[2]) if len(sys.argv) == 3 else Path(__file__).parent / "reference_v1.0" / "outputs"
    failures = 0
    for names, check in ((EXACT, compare_exact), (SAME_COLUMNS, compare_columns)):
        for name in names:
            new, ref = work_dir / name, ref_dir / name
            if not new.exists():
                problem = "missing"
            else:
                problem = check(new, ref)
            status = "OK  " if problem is None else "FAIL"
            failures += problem is not None
            print(f"[{status}] {name}" + ("" if problem is None else f": {problem}"))
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
