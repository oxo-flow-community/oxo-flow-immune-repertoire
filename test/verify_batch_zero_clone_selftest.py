#!/usr/bin/env python3
"""Regression test for the zero-clonotype TRUST4 stub (2026-12-08 audit H1).

TRUST4 writes no native output when a sample has zero clonotypes. The trust4
rule records that state as an EMPTY cdr3.out/report.tsv plus a header-only
AIRR table, but verify_batch used to reject any empty file, so such a sample
could never count toward EXPECTED and a shard could never finish cleanly.

Cases:
  1. header-only AIRR + empty natives  -> completeness passes, sample passes
  2. populated AIRR + empty natives    -> both natives reported (truncation)
  3. header-only AIRR + truncated native -> still reported
  4. missing trust4.done               -> reported

Run: python3 -I test/verify_batch_zero_clone_selftest.py
"""
import importlib.util
import os
import pathlib
import shutil
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"
BARCODE = "TCGA-AA-0001-01A-01R-1022-07"
CANCER = "COAD"
SAMPLE_ID = "00000000-0000-0000-0000-000000000001"


def load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sc = load("standardize_clonotypes")
vb = load("verify_batch")


def build(td, airr_rows=0, cdr3=b"", report=b""):
    d = pathlib.Path(td) / "results" / CANCER / "TCGA-AA-0001" / SAMPLE_ID
    d.mkdir(parents=True)
    shutil.copy(SCRIPTS / "templates/mixcr_clones_header.tsv",
                d / f"{BARCODE}.mixcr.clones.tsv")
    (d / f"{BARCODE}.mixcr.qc.json").write_text("[]\n")
    (d / f"{BARCODE}.mixcr.done").write_text("mixcr-v2 genomic-only threads=4 xmx=40g 2026-12-08\n")
    (d / f"{BARCODE}.mixcr.readinfo.tsv").write_text("u\t75\tpaired-end\t163\n")
    (d / f"{BARCODE}.trust4_cdr3.out").write_bytes(cdr3)
    (d / f"{BARCODE}.trust4_report.tsv").write_bytes(report)
    shutil.copy(SCRIPTS / "templates/trust4_airr_header.tsv",
                d / f"{BARCODE}.trust4_airr.tsv")
    if airr_rows:
        header = (d / f"{BARCODE}.trust4_airr.tsv").read_text().rstrip("\n").split("\t")
        with open(d / f"{BARCODE}.trust4_airr.tsv", "a") as f:
            for i in range(airr_rows):
                f.write("\t".join(f"x{i}" for _ in header) + "\n")
    (d / f"{BARCODE}.trust4.done").write_text("ok\n")
    (d / f"{BARCODE}.unified.tsv").write_text("\t".join(sc.COLUMNS) + "\n")
    (d / f"{BARCODE}.unified.done").write_text("ok\n")
    (d / f"{BARCODE}.tmp_cleaned").write_text("")
    return d


def main():
    failures = 0

    def check(name, got, want):
        nonlocal failures
        ok = got == want
        failures += 0 if ok else 1
        print(("PASS" if ok else "FAIL") + f"  {name}: got {got!r}, want {want!r}")

    with tempfile.TemporaryDirectory() as td:
        d = build(td)
        check("zero-clone completeness", vb.check_completeness(str(d), BARCODE), [])
        report = vb.verify_sample(str(d))
        check("zero-clone verify_sample pass", report.get("pass"), True)

    with tempfile.TemporaryDirectory() as td:
        d = build(td, airr_rows=1)
        missing = vb.check_completeness(str(d), BARCODE)
        check("populated AIRR + empty natives", sorted(m.strip() for m in missing), sorted([
            f"trust4:{BARCODE}.trust4_cdr3.out (empty file)",
            f"trust4:{BARCODE}.trust4_report.tsv (empty file)",
        ]))

    with tempfile.TemporaryDirectory() as td:
        d = build(td, cdr3=b"x\ty")
        missing = vb.check_completeness(str(d), BARCODE)
        check("truncated native", any("no trailing newline" in m for m in missing), True)

    # Header-only AIRR beside a populated (structurally valid) native file is
    # the zero-clone contract violation the old AIRR-line-only check missed.
    cdr3_header = b"#count\tfrequency\tCDR3nt\tCDR3aa\tV\tD\tJ\tC\n"
    report_header = b"count\tfrequency\tCDR3nt\tCDR3aa\tV\tD\tJ\tC\n"
    for label, kwargs, bad_native in (
        ("populated cdr3.out + empty report", {"cdr3": cdr3_header, "report": b""}, "trust4_cdr3.out"),
        ("empty cdr3.out + populated report", {"cdr3": b"", "report": report_header}, "trust4_report.tsv"),
        ("populated cdr3.out + populated report",
         {"cdr3": cdr3_header, "report": report_header}, "trust4_cdr3.out"),
    ):
        with tempfile.TemporaryDirectory() as td:
            d = build(td, **kwargs)
            missing = vb.check_completeness(str(d), BARCODE)
            check(f"{label}: contract violation reported",
                  any(bad_native in m and "non-empty native file with header-only AIRR table" in m
                      for m in missing), True)
            ok, detail = vb.check_conservation(str(d), BARCODE, CANCER, [])
            check(f"{label}: conservation fails closed", ok, False)
            check(f"{label}: conservation detail",
                  "zero-clone contract violation" in detail and bad_native in detail, True)
            report = vb.verify_sample(str(d))
            check(f"{label}: verify_sample fails", report.get("pass"), False)

    # Mutation self-test: restoring the old AIRR-line-only loophole would let
    # the populated-native sample pass completeness; the new checks catch it.
    with tempfile.TemporaryDirectory() as td:
        d = build(td, cdr3=cdr3_header, report=b"")
        orig_problems = vb._trust4_zero_clone_native_problems
        orig_zero = vb._trust4_zero_clone
        try:
            vb._trust4_zero_clone_native_problems = lambda sample_dir, barcode: {}
            vb._trust4_zero_clone = vb._trust4_airr_header_only
            old_missing = vb.check_completeness(str(d), BARCODE)
        finally:
            vb._trust4_zero_clone_native_problems = orig_problems
            vb._trust4_zero_clone = orig_zero
        check("mutation: old loophole accepts populated native", old_missing, [])
        new_missing = vb.check_completeness(str(d), BARCODE)
        check("mutation: fixed check rejects populated native",
              any("non-empty native file" in m for m in new_missing), True)

    with tempfile.TemporaryDirectory() as td:
        d = build(td)
        (d / f"{BARCODE}.trust4.done").unlink()
        missing = vb.check_completeness(str(d), BARCODE)
        check("missing trust4.done", any("trust4.done" in m for m in missing), True)

    total = 19
    print(f"{total - failures}/{total} cases pass")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
