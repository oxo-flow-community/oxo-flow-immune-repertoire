#!/usr/bin/env python3
"""Mutation sensitivity checks for the Python audit fixes.

Each check builds a temporary copy of a fixed module with the fix reverted to
the vulnerable behavior and confirms the regression test/invariant would fail:

  1. sample_metrics: restoring `max(1, int(safe_float(...)))` inflates zero /
     blank / NA / non-numeric counts and the weighted CDR3 length;
  2. merge_all_samples: restoring row-only duplicate tracking misses a
     zero-row duplicate sample across roots.

Run: python3 -I test/python_mutations_selftest.py
"""
import importlib.util
import pathlib
import re
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent

PASSES = 0
FAILURES = 0


def check(name, got, want):
    global PASSES, FAILURES
    if got == want:
        PASSES += 1
        print(f"PASS  {name}")
    else:
        FAILURES += 1
        print(f"FAIL  {name}: got {got!r}, want {want!r}")


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def mutation_sample_metrics():
    src = (ROOT / "scripts/sample_metrics.py").read_text()
    old_fn = "def read_count_value(raw):\n    return max(1, int(safe_float(raw, 0)))\n"
    mutated, n = re.subn(
        r"def read_count_value\(raw\):.*?(?=\n\ndef )", old_fn.rstrip("\n"),
        src, count=1, flags=re.S)
    check("mutation: sample_metrics source mutated", n, 1)
    with tempfile.TemporaryDirectory() as td:
        path = pathlib.Path(td) / "sample_metrics_mutated.py"
        path.write_text(mutated)
        mod = load_module(path, "sample_metrics_mutated")
        rows = [
            {"chain": "TRB", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": "A" * 36, "read_count": "0"},
            {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": ""},
            {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "NA"},
            {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "abc"},
            {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "-5"},
            {"chain": "TRB", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": "A" * 36, "read_count": "10"},
        ]
        block = mod.tool_block(rows, 1000)
        check("mutation caught: old max(1) inflates chain reads",
              block["TRB_cdr3_reads"] != 10, True)
        check("mutation caught: old max(1) inflates mean length",
              block["mean_cdr3_nt"] != 36.0, True)


def mutation_merge_zero_row():
    src = (ROOT / "scripts/merge_all_samples.py").read_text()
    old_fn = ('def iter_sample_identities(sample_dir, path, rows, columns):\n'
              '    for row in rows:\n'
              '        yield "barcode", row[columns.index("barcode_28")]')
    mutated, n = re.subn(
        r"def iter_sample_identities\(sample_dir, path, rows, columns\):.*?(?=\n\ndef main\(\))",
        old_fn, src, count=1, flags=re.S)
    check("mutation: merge source mutated", n, 1)
    sc = load_module(ROOT / "scripts/standardize_clonotypes.py", "sc_for_mutation")
    barcode = "TCGA-AA-0001-01A-01R-1022-07"
    uuid = "11111111-1111-1111-1111-111111111111"
    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        mdir = base / "models"
        (mdir / "scripts").mkdir(parents=True)
        mutated_path = mdir / "scripts" / "merge_all_samples.py"
        mutated_path.write_text(mutated)
        (mdir / "scripts" / "standardize_clonotypes.py").symlink_to(
            ROOT / "scripts" / "standardize_clonotypes.py")
        for root in ("r1", "r2"):
            d = base / root / "COAD" / "TCGA-AA-0001" / uuid
            d.mkdir(parents=True)
            (d / f"{barcode}.unified.tsv").write_text(
                "\t".join(sc.COLUMNS) + "\n")
        args = ["--results-root", str(base / "r1"), "--results-root", str(base / "r2"),
                "--output", str(base / "out.tsv")]
        fixed = subprocess.run([sys.executable, "-I", str(ROOT / "scripts/merge_all_samples.py")] + args,
                               capture_output=True, text=True)
        mut = subprocess.run([sys.executable, "-I", str(mutated_path)] + args,
                             capture_output=True, text=True)
        check("mutation: fixed merge rejects zero-row duplicate", fixed.returncode != 0, True)
        check("mutation caught: reverted merge accepts zero-row duplicate",
              mut.returncode, 0)


def main():
    mutation_sample_metrics()
    mutation_merge_zero_row()
    total = PASSES + FAILURES
    print(f"{PASSES}/{total} cases pass")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
