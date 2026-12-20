#!/usr/bin/env python3
"""Audit regeneration tests for verify_batch cross-tool and provenance logic.

Covers the 2026-12-20 G3 scientific audit findings:
  1. top-100 Jaccard must dedupe CDR3aa BEFORE ranking (duplicate junction
     rows, documented for TRUST4, must not shrink the unique set below 100);
  2. MiXCR sentinel provenance must distinguish current / pre-cutover /
     legacy / unknown exactly like sample_metrics.generation_of().

Run: python3 -I test/verify_batch_audit_selftest.py
"""
import importlib.util
import os
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"
BARCODE = "TCGA-AA-0001-01A-01R-1022-07"


def load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


vb = load("verify_batch")
sm = load("sample_metrics")
rs = load("repertoire_sets")
ct = load("compare_tools")


def aa(i):
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    return "C" + letters[(i // 26) % 26] + letters[i % 26] + "F"


def row(tool, i, count):
    return {
        "tool": tool, "chain": "TRB", "cdr3_aa": aa(i), "cdr3_nt": "",
        "v_gene": "TRBV28", "j_gene": "TRBJ2-7", "c_gene": "TRBC2",
        "read_count": str(count), "clone_fraction": "0.01",
        "clone_count": str(count), "count_unit": "read" if tool == "trust4" else "read_pair",
    }


def main():
    failures = 0

    def check(name, got, want):
        nonlocal failures
        ok = got == want
        failures += 0 if ok else 1
        print(("PASS" if ok else "FAIL") + f"  {name}: got {got!r}, want {want!r}")

    # 50 duplicate rows for aa(0) followed by 99 unique aa(1..99). Old
    # first-100-rows logic selected only 51 unique sequences; dedupe-first
    # selects all 100 unique sequences.
    mx_rows = [row("mixcr", 0, 10000) for _ in range(50)]
    mx_rows += [row("mixcr", i, 1000 - i) for i in range(1, 100)]
    tr_rows = [row("trust4", i, 1000 - i) for i in range(0, 100)]
    mx_top = rs.top_cdr3aa(mx_rows, 100)
    tr_top = rs.top_cdr3aa(tr_rows, 100)
    check("dedupe-first top-100 mixcr size", len(mx_top), 100)
    check("dedupe-first top-100 trust4 size", len(tr_top), 100)
    check("dedupe-first top-100 mixcr matches compare_tools",
          mx_top, ct.top_cdr3aa(mx_rows, 100))
    check("dedupe-first top-100 trust4 matches compare_tools",
          tr_top, ct.top_cdr3aa(tr_rows, 100))
    metrics = vb.cross_tool(mx_rows + tr_rows)
    check("cross_tool jaccard uses 100 unique (not 51)",
          round(metrics.get("jaccard_TRB", -1), 6), 1.0)
    check("cross_tool universe counts unique CDR3aa",
          metrics.get("universe_TRB"), 100)

    # Also prove the old first-100-rows calculation would have been 51/100.
    old_mx = {r["cdr3_aa"] for r in sorted(mx_rows, key=lambda r: -float(r["read_count"]))[:100]}
    old_tr = {r["cdr3_aa"] for r in sorted(tr_rows, key=lambda r: -float(r["read_count"]))[:100]}
    old_j = len(old_mx & old_tr) / len(old_mx | old_tr)
    check("old first-100-rows Jaccard would be biased", round(old_j, 2), 0.51)

    with tempfile.TemporaryDirectory() as td:
        sample = pathlib.Path(td) / "COAD" / "TCGA-AA-0001" / "uuid"
        sample.mkdir(parents=True)
        done = sample / f"{BARCODE}.mixcr.done"
        cases = [
            ("current", "mixcr-v2 genomic-only threads=4 xmx=40g 2026-12-19T00:00:00+00:00\n"),
            ("pre-cutover", "backfilled mixcr 2026-11-17T00:00:00+00:00\n"),
            ("legacy", "2026-11-16T00:00:00+00:00 ok\n"),
            ("unknown", None),
        ]
        for want, text in cases:
            if text is None:
                if done.exists():
                    done.unlink()
            else:
                done.write_text(text)
            kind, first = vb.provenance(str(sample), BARCODE)
            check(f"verify_batch provenance {want}", kind, want)
            check(f"verify_batch provenance matches sample_metrics {want}",
                  kind, sm.generation_of(str(sample), BARCODE))
            check(f"verify_batch provenance text {want}",
                  first, text.strip().splitlines()[0] if text else "")

    total = 19
    print(f"{total - failures}/{total} cases pass")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
