#!/usr/bin/env python3
"""Self-test for scripts/merge_all_samples.py.

Cases:
  1. two roots merge to one table (row count, header)
  2. a barcode duplicated across roots is rejected
  3. a manifest sample without a unified table is rejected
  4. ... unless --allow-missing

Run: python3 -I test/merge_all_samples_selftest.py
"""
import csv
import importlib.util
import os
import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "merge_all_samples.py"
_spec = importlib.util.spec_from_file_location(
    "standardize_clonotypes", ROOT / "scripts" / "standardize_clonotypes.py")
sc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sc)

BARCODE_A = "TCGA-AA-0001-01A-01R-1022-07"
BARCODE_B = "TCGA-AA-0002-01A-01R-1022-07"
UUID_A = "11111111-1111-1111-1111-111111111111"
UUID_B = "22222222-2222-2222-2222-222222222222"


def row(barcode, tool, chain, count="5"):
    r = {c: "" for c in sc.COLUMNS}
    r.update({
        "barcode_28": barcode,
        "barcode_15": "-".join(barcode.split("-")[:4]),
        "barcode_12": "-".join(barcode.split("-")[:3]),
        "cancer_type": "COAD", "tool": tool, "chain": chain,
        "cdr3_nt": "TGTGCCAGCAGCTTAGGACAGGCCTATGAACAGTACTTC",
        "cdr3_aa": "CASSLGQAYEQYF", "v_gene": "TRBV28", "j_gene": "TRBJ2-7",
        "c_gene": "TRBC2", "read_count": count, "clone_fraction": "1",
        "clone_count": count,
        "count_unit": "read_pair" if tool == "mixcr" else "read",
    })
    return r


def write_unified(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=sc.COLUMNS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_manifest(path, uuids):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "barcode_28"])
        for u in uuids:
            w.writerow([u, BARCODE_A])


def run(args):
    return subprocess.run([sys.executable, "-I", str(SCRIPT)] + args,
                          capture_output=True, text=True)


def main():
    failures = 0
    checks = 0

    def check(name, got, want):
        nonlocal failures, checks
        checks += 1
        ok = got == want
        failures += 0 if ok else 1
        print(("PASS" if ok else "FAIL") + f"  {name}: got {got!r}, want {want!r}")

    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        write_unified(base / "r1" / "COAD" / "TCGA-AA-0001" / UUID_A /
                      f"{BARCODE_A}.unified.tsv",
                      [row(BARCODE_A, "mixcr", "TRB"), row(BARCODE_A, "trust4", "TRB")])
        write_unified(base / "r2" / "COAD" / "TCGA-AA-0002" / UUID_B /
                      f"{BARCODE_B}.unified.tsv",
                      [row(BARCODE_B, "mixcr", "IGH"), row(BARCODE_B, "trust4", "IGH")])
        write_manifest(base / "m.tsv", [UUID_A, UUID_B])
        out = base / "all.tsv"
        r = run(["--results-root", str(base / "r1"), "--results-root", str(base / "r2"),
                 "--manifest", str(base / "m.tsv"), "--output", str(out)])
        check("merge exit", r.returncode, 0)
        with open(out, newline="") as f:
            merged = list(csv.DictReader(f, delimiter="\t"))
        check("merged rows", len(merged), 4)
        check("header columns", list(merged[0].keys()) if merged else [], sc.COLUMNS)
        check("distinct samples", len({r["barcode_28"] for r in merged}), 2)

        # duplicate barcode in a second sample dir
        write_unified(base / "r2" / "COAD" / "TCGA-AA-0001" / "33333333-3333-3333-3333-333333333333" /
                      f"{BARCODE_A}.unified.tsv",
                      [row(BARCODE_A, "mixcr", "TRB")])
        r = run(["--results-root", str(base / "r1"), "--results-root", str(base / "r2"),
                 "--output", str(out)])
        check("duplicate barcode rejected", r.returncode != 0, True)

    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        write_unified(base / "r1" / "COAD" / "TCGA-AA-0001" / UUID_A /
                      f"{BARCODE_A}.unified.tsv", [row(BARCODE_A, "mixcr", "TRB")])
        write_manifest(base / "m.tsv", [UUID_A, UUID_B])
        out = base / "all.tsv"
        r = run(["--results-root", str(base / "r1"), "--manifest", str(base / "m.tsv"),
                 "--output", str(out)])
        check("missing sample rejected", r.returncode != 0, True)
        r = run(["--results-root", str(base / "r1"), "--manifest", str(base / "m.tsv"),
                 "--output", str(out), "--allow-missing"])
        check("--allow-missing writes", r.returncode, 0)

    # --- 2026-12 audit: zero-row samples are still sample identities ---
    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        for root in ("r1", "r2"):
            write_unified(base / root / "COAD" / "TCGA-AA-0001" / UUID_A /
                          f"{BARCODE_A}.unified.tsv", [])
        r = run(["--results-root", str(base / "r1"), "--results-root", str(base / "r2"),
                 "--output", str(base / "out.tsv")])
        check("zero-row duplicate sample dir rejected", r.returncode != 0, True)

    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        write_unified(base / "r1" / "COAD" / "TCGA-AA-0001" / UUID_A /
                      f"{BARCODE_A}.unified.tsv", [])
        write_unified(base / "r2" / "COAD" / "TCGA-AA-0001" / UUID_B /
                      f"{BARCODE_A}.unified.tsv", [])
        r = run(["--results-root", str(base / "r1"), "--results-root", str(base / "r2"),
                 "--output", str(base / "out.tsv")])
        check("zero-row duplicate filename barcode rejected", r.returncode != 0, True)

    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        write_unified(base / "r1" / "COAD" / "TCGA-AA-0001" / UUID_A /
                      f"{BARCODE_A}.unified.tsv", [])
        write_unified(base / "r2" / "COAD" / "TCGA-AA-0002" / UUID_B /
                      f"{BARCODE_A}.unified.tsv", [row(BARCODE_A, "mixcr", "TRB")])
        r = run(["--results-root", str(base / "r1"), "--results-root", str(base / "r2"),
                 "--output", str(base / "out.tsv")])
        check("zero-row + populated duplicate rejected", r.returncode != 0, True)

    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        write_unified(base / "r1" / "COAD" / "TCGA-AA-0001" / UUID_A /
                      f"{BARCODE_A}.unified.tsv", [])
        write_unified(base / "r2" / "COAD" / "TCGA-AA-0002" / UUID_B /
                      f"{BARCODE_B}.unified.tsv", [])
        mpath = base / "m.tsv"
        with open(mpath, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(["sample", "barcode_28"])
            w.writerow([UUID_A, BARCODE_A])
            w.writerow([UUID_B, BARCODE_B])
        out = base / "out.tsv"
        r = run(["--results-root", str(base / "r1"), "--results-root", str(base / "r2"),
                 "--manifest", str(mpath), "--output", str(out)])
        check("distinct zero-row samples accepted", r.returncode, 0)
        with open(out, newline="") as f:
            merged = list(csv.DictReader(f, delimiter="\t"))
        check("distinct zero-row rows/structure",
              (len(merged), list(csv.reader(open(out), delimiter="\t"))[0]), (0, sc.COLUMNS))
        check("distinct zero-row samples counted", "2 sample(s)" in r.stdout, True)

    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        d = base / "r1" / "COAD" / "TCGA-AA-0001" / UUID_A
        write_unified(d / f"{BARCODE_A}.unified.tsv", [row(BARCODE_A, "mixcr", "TRB")])
        write_unified(d / f"{BARCODE_B}.unified.tsv", [row(BARCODE_B, "mixcr", "TRB")])
        r = run(["--results-root", str(base / "r1"), "--output", str(base / "out.tsv")])
        check("two unified tables in one dir rejected", r.returncode != 0, True)

    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        write_unified(base / "r1" / "COAD" / "TCGA-AA-0001" / UUID_A /
                      f"{BARCODE_A}.unified.tsv", [row(BARCODE_A, "mixcr", "TRB")])
        write_manifest(base / "m.tsv", [UUID_B])
        r = run(["--results-root", str(base / "r1"), "--manifest", str(base / "m.tsv"),
                 "--output", str(base / "out.tsv")])
        check("extra sample not in manifest rejected", r.returncode != 0, True)

    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        d = base / "r1" / "COAD" / "TCGA-AA-0001" / UUID_A
        d.mkdir(parents=True)
        legacy_cols = sc.COLUMNS[:-1]
        legacy_row = row(BARCODE_A, "mixcr", "TRB")
        with open(d / f"{BARCODE_A}.unified.tsv", "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(legacy_cols)
            w.writerow([legacy_row[c] for c in legacy_cols])
        out = base / "out.tsv"
        r = run(["--results-root", str(base / "r1"), "--output", str(out)])
        check("legacy 14-column table accepted", r.returncode, 0)
        with open(out, newline="") as f:
            merged = list(csv.DictReader(f, delimiter="\t"))
        check("legacy count_unit inferred", merged[0]["count_unit"], "read_pair")

    total = checks
    print(f"{total - failures}/{total} cases pass")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
