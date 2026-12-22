#!/usr/bin/env python3
"""Self-test for scripts/sample_metrics.py::is_productive.

Regression for the defect found by independent review on 2026-11-23: the
filter rejected stop codons (`*`) but accepted MiXCR frameshift gaps (`_`)
and did not check the nucleotide frame, so an out-of-frame clone such as
`CALPAL_SKLTF` (35-nt CDR3) was counted as productive in clonality/gini.

Run: python3 -I test/sample_metrics_selftest.py
"""
import csv
import importlib.util
import os
import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
_SPEC = importlib.util.spec_from_file_location(
    "sample_metrics", ROOT / "scripts" / "sample_metrics.py")
sm = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(sm)

INTACT_NT = "A" * 36       # codon-complete CDR3 nucleotide
FRAMESHIFT_NT = "A" * 35   # one base over a codon


def row(aa, nt=""):
    return {"cdr3_aa": aa, "cdr3_nt": nt}


CASES = [
    # name, row, expected
    ("in-frame MiXCR clone", row("CARDSTIVATGGGRSGMDVW", INTACT_NT), True),
    ("TRUST4 productive row", row("CASSLGQAYEQYF", INTACT_NT), True),
    ("no cdr3_nt but clean aa", row("CARDW", ""), True),
    ("stop codon", row("CARD*VW", INTACT_NT), False),
    ("frameshift gap, no stop", row("CALPAL_SKLTF", FRAMESHIFT_NT), False),
    ("gap inside an otherwise clean aa", row("CAR_DW", INTACT_NT), False),
    ("clean aa but out-of-frame nt", row("CARDW", FRAMESHIFT_NT), False),
    ("empty aa", row("", INTACT_NT), False),
    ("does not start with C", row("XARDW", INTACT_NT), False),
    ("does not end with F/W", row("CARDV", INTACT_NT), False),
]


TOTAL = 0


def check(failures, name, got, expected):
    global TOTAL
    TOTAL += 1
    status = "PASS" if got == expected else "FAIL"
    if got != expected:
        failures += 1
    print(f"{status}  {name}: expected {expected}, got {got}")
    return failures


def helper_cases():
    """The 2026-11-27 additions: per-chain reads, units, fractions, BAM size."""
    failures = 0
    rows = [
        {"chain": "TRB", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": INTACT_NT,
         "read_count": "10"},
        {"chain": "TRB", "cdr3_aa": "CALPAL_SKLTF", "cdr3_nt": FRAMESHIFT_NT,
         "read_count": "5"},
        {"chain": "IGH", "cdr3_aa": "CARDW", "cdr3_nt": INTACT_NT,
         "read_count": "7"},
        {"chain": "IGH", "cdr3_aa": "", "cdr3_nt": "", "read_count": "2"},
    ]
    block = sm.tool_block(rows, 1000)
    # productive-only per-chain reads
    failures = check(failures, "TRB productive reads", block["TRB_cdr3_reads"], 10)
    failures = check(failures, "IGH productive reads", block["IGH_cdr3_reads"], 7)
    # read-weighted fraction still includes every row (15/24)
    failures = check(failures, "TRB all-row fraction", round(block["frac_TRB"], 4),
                     round(15 / 24, 4))
    failures = check(failures, "PE unit", sm.count_unit_for_layout("paired-end"),
                     "read_pair")
    failures = check(failures, "SE unit", sm.count_unit_for_layout("single-end"), "read")
    # unknown layout falls back to read_pair, matching standardize
    failures = check(failures, "unknown unit fallback",
                     sm.count_unit_for_layout(""), "read_pair")
    failures = check(failures, "PE trust4 fraction",
                     sm.cdr3_fraction(100, 1000, "paired-end"), 0.05)
    failures = check(failures, "SE trust4 fraction",
                     sm.cdr3_fraction(100, 1000, "single-end"), 0.1)
    failures = check(failures, "unknown-layout fraction",
                     sm.cdr3_fraction(100, 1000, ""), "")
    failures = check(failures, "missing reads fraction",
                     sm.cdr3_fraction("", 1000, "paired-end"), "")
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "x.bam")
        with open(path, "wb") as f:
            f.truncate(123_456_789)  # sparse file: stat size without disk use
        failures = check(failures, "bam size from stat",
                         sm.bam_size_gb({"bam_genomic": path}), 0.12)
        failures = check(failures, "bam size from manifest",
                         sm.bam_size_gb({"file_size_bytes": "2000000000"}), 2.0)
        failures = check(failures, "bam size NA falls back to stat",
                         sm.bam_size_gb({"file_size_bytes": "NA",
                                         "bam_genomic": path}), 0.12)

    # 2026-12 audit: missing/blank/NA/non-numeric/negative/inf/nan counts must
    # become 0, never 1; zero rows must not inflate sums, fractions or means.
    failures = check(
        failures, "read_count_value numeric normalization",
        [sm.read_count_value(x) for x in
         ("10", "10.0", "0", "", "NA", "abc", "-5", "inf", "nan", None, 7)],
        [10, 10, 0, 0, 0, 0, 0, 0, 0, 0, 7])
    zero_rows = [
        {"chain": "TRB", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": INTACT_NT, "read_count": "0"},
        {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": ""},
        {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "NA"},
        {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "abc"},
        {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "-5"},
        {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "inf"},
        {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "nan"},
        {"chain": "TRB", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": INTACT_NT, "read_count": "10"},
    ]
    zb = sm.tool_block(zero_rows, 1000)
    failures = check(failures, "invalid counts not inflated (chain reads)",
                     zb["TRB_cdr3_reads"], 10)
    failures = check(failures, "invalid counts not inflated (cdr3_reads)",
                     zb["cdr3_reads"], 10)
    failures = check(failures, "zero-count rows not clonotypes",
                     zb["clonotypes"], 1)
    failures = check(failures, "raw row count retained", zb["clonotypes_raw"], 8)
    failures = check(failures, "zero-count rows excluded from fraction",
                     round(zb["frac_TRB"], 4), 1.0)
    failures = check(failures, "zero-count rows excluded from mean length",
                     zb["mean_cdr3_nt"], round(float(len(INTACT_NT)), 1))
    failures = check(failures, "lineage reads exclude zero rows",
                     (zb["tcr_cdr3_reads"], zb["bcr_cdr3_reads"]), (10, ""))

    all_zero = [
        {"chain": "TRB", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": INTACT_NT, "read_count": "0"},
        {"chain": "IGH", "cdr3_aa": "CARDW", "cdr3_nt": INTACT_NT, "read_count": ""},
        {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": INTACT_NT, "read_count": "abc"},
        {"chain": "IGK", "cdr3_aa": "CARDW", "cdr3_nt": INTACT_NT, "read_count": "NA"},
    ]
    az = sm.tool_block(all_zero, 1000)
    failures = check(failures, "all-zero block reads/clonotypes",
                     (az["cdr3_reads"], az["clonotypes"], az["tcr_cdr3_reads"],
                      az["bcr_cdr3_reads"]), (0, 0, 0, 0))
    failures = check(failures, "all-zero block diversity metrics",
                     (az["clonality"], az["gini"], az["top_clone_frac"],
                      az["clonality_rare"], az["gini_rare"]), (0.0, 0.0, 0.0, 0.0, 0.0))
    failures = check(failures, "all-zero block mean length empty", az["mean_cdr3_nt"], "")
    failures = check(failures, "all-zero block fractions zero",
                     (az["frac_TRB"], az["frac_IGH"], az["frac_IGK"]), (0.0, 0.0, 0.0))
    failures = check(failures, "all-zero block not rarefied", az["rarefied"], "no")

    failures = check(failures, "cdr3_fraction zero reads",
                     sm.cdr3_fraction("0", 1000, "paired-end"), 0.0)
    failures = check(failures, "cdr3_fraction nonnumeric reads",
                     sm.cdr3_fraction("abc", 1000, "paired-end"), 0.0)
    failures = check(failures, "cdr3_fraction negative reads",
                     sm.cdr3_fraction("-5", 1000, "single-end"), 0.0)
    failures = check(failures, "cdr3_fraction bad total",
                     sm.cdr3_fraction(100, "NA", "paired-end"), "")
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, "x.mixcr.readinfo.tsv"), "w") as f:
            f.write("u\tNA\tNA\tNA\n")
        failures = check(failures, "read_info normalizes unknown layout",
                         sm.read_info(td, "x"), ("NA", ""))
        for content, layout in (("u\t75\tpaired-end\t163\n", "paired-end"),
                                ("u\tNA\tNA\tNA\n", ""),
                                ("u\t75\tsingle-end\t16\n", "single-end")):
            with open(os.path.join(td, "y.mixcr.readinfo.tsv"), "w") as f:
                f.write(content)
            failures = check(failures, f"read_info layout {layout!r}",
                             sm.read_info(td, "y"), (content.split("\t")[1], layout))
        failures = check(failures, "read_info missing file", sm.read_info(td, "z"), ("", ""))
        with open(os.path.join(td, "bad.mixcr.readinfo.tsv"), "wb") as f:
            f.write(b"\xff\xfe not utf-8 \x80\x81\n")
        failures = check(failures, "read_info invalid UTF-8 is fail-safe",
                         sm.read_info(td, "bad"), ("", ""))
        with open(os.path.join(td, "nul.mixcr.readinfo.tsv"), "wb") as f:
            f.write(b"u\t75\tpaired-\x00end\t163\n")
        try:
            got_nul = sm.read_info(td, "nul")
        except Exception as exc:  # noqa: BLE001 - the guard must keep this unreachable
            got_nul = ("raised", repr(exc))
        # Version-tolerant: csv raises on NUL through Python 3.11 (-> empty
        # values) and parses it from 3.12 (-> recorded length, unknown layout).
        # Either way it must not propagate and the layout must stay empty.
        nul_ok = (isinstance(got_nul, tuple) and len(got_nul) == 2
                  and got_nul[1] == "" and got_nul[0] in ("75", ""))
        failures = check(failures, "read_info NUL byte readinfo fail-safe",
                         nul_ok, True)

    # rarefaction exercised both ways: below depth (no-op) vs above depth.
    rarefy_rows = [
        {"chain": "IGH", "cdr3_aa": "CARDW", "cdr3_nt": INTACT_NT, "read_count": "100"},
        {"chain": "IGH", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": INTACT_NT, "read_count": "50"},
    ]
    rb = sm.tool_block(rarefy_rows, 30)
    failures = check(failures, "rarefy branch runs above depth", rb["rarefied"], "yes")
    failures = check(failures, "rarefy input reads preserved",
                     rb["cdr3_reads"], 150)
    failures = check(failures, "rarefied clonality numeric",
                     isinstance(rb["clonality_rare"], float) and 0.0 <= rb["clonality_rare"] <= 1.0,
                     True)
    rb_noop = sm.tool_block(rarefy_rows, 1000)
    failures = check(failures, "rarefy branch no-op below depth", rb_noop["rarefied"], "no")

    with tempfile.TemporaryDirectory() as td:
        barcode = "TCGA-AA-0001-01A-01R-1022-07"
        done = os.path.join(td, f"{barcode}.mixcr.done")
        for content, want in (("mixcr-v2 genomic-only threads=4 xmx=40g t\n", "current"),
                              ("backfilled mixcr t\n", "pre-cutover"),
                              ("2026-11-16 ok\n", "legacy"),
                              (None, "unknown")):
            if content is None:
                if os.path.exists(done):
                    os.unlink(done)
            else:
                with open(done, "w") as f:
                    f.write(content)
            failures = check(failures, f"generation_of {want}", sm.generation_of(td, barcode), want)
        report = os.path.join(td, "report.json")
        with open(report, "w") as f:
            f.write('{"totalReadsProcessed": 1}\n{"totalReadsProcessed": 2}\n')
        failures = check(failures, "mixcr_total_reads last object wins",
                         sm.mixcr_total_reads(report), 2)
        with open(report, "w") as f:
            f.write('[{"key": "totalReadsProcessed", "value": 7}]\n')
        failures = check(failures, "mixcr_total_reads list block",
                         sm.mixcr_total_reads(report), 7)
        failures = check(failures, "mixcr_total_reads missing report",
                         sm.mixcr_total_reads(os.path.join(td, "missing.json")), "")

        # Atomic table publication: a partial writer failure must not replace
        # the previous table and must leave no temp file behind.
        out = os.path.join(td, "metrics.tsv")
        with open(out, "w") as f:
            f.write("OLD\n")
        orig_writer = sm.csv.DictWriter

        class PartialWriter(orig_writer):
            def writerows(self, rows):
                self.writerow(rows[0])
                raise OSError("simulated partial write")

        sm.csv.DictWriter = PartialWriter
        try:
            try:
                sm.write_table_atomic(out, [{"a": "1", "b": "2"}])
                raised = False
            except OSError:
                raised = True
        finally:
            sm.csv.DictWriter = orig_writer
        failures = check(failures, "atomic write partial failure raises", raised, True)
        failures = check(failures, "atomic write preserves old target on failure",
                         pathlib.Path(out).read_text(), "OLD\n")
        failures = check(failures, "atomic write removes temp on failure",
                         [x for x in os.listdir(td) if x.endswith(".tmp")], [])
        sm.write_table_atomic(out, [{"a": "1", "b": "2"}])
        failures = check(failures, "atomic write publishes complete table",
                         pathlib.Path(out).read_text(), "a\tb\n1\t2\n")
        failures = check(failures, "atomic write leaves no temp on success",
                         [x for x in os.listdir(td) if x.endswith(".tmp")], [])
    return failures


def cli_numeric_case():
    """End-to-end CLI numeric assertions on a tiny unified table."""
    failures = 0
    columns = ["barcode_28", "barcode_15", "barcode_12", "cancer_type", "tool",
               "chain", "cdr3_nt", "cdr3_aa", "v_gene", "j_gene", "c_gene",
               "read_count", "clone_fraction", "clone_count", "count_unit"]
    barcode = "TCGA-AA-0001-01A-01R-1022-07"
    uuid = "11111111-2222-3333-4444-555555555555"
    with tempfile.TemporaryDirectory() as td:
        root = pathlib.Path(td)
        d = root / "res" / "COAD" / "TCGA-AA-0001" / uuid
        d.mkdir(parents=True)
        rows = [
            ["mixcr", "TRB", INTACT_NT, "CASSLGQAYEQYF", "10"],
            ["mixcr", "TRB", "A" * 60, "CARDW", "abc"],
            ["mixcr", "TRB", "A" * 60, "CARDW", "NA"],
            ["mixcr", "IGH", INTACT_NT, "CARDW", "0"],
            ["trust4", "TRB", INTACT_NT, "CASSLGQAYEQYF", "5"],
        ]
        with open(d / f"{barcode}.unified.tsv", "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(columns)
            for tool, chain, nt, aa, count in rows:
                w.writerow([barcode, "-".join(barcode.split("-")[:4]),
                            "-".join(barcode.split("-")[:3]), "COAD", tool, chain,
                            nt, aa, "TRBV28" if chain == "TRB" else "IGHV1-2",
                            "TRBJ2-7", "TRBC2", count, "", count,
                            "read_pair" if tool == "mixcr" else "read"])
        (d / f"{barcode}.mixcr.readinfo.tsv").write_text(
            f"{uuid}\t75\tsingle-end\t16\n")
        (d / f"{barcode}.mixcr.done").write_text(
            "mixcr-v2 genomic-only threads=4 xmx=40g 2026-12-19T00:00:00+00:00\n")
        (d / f"{barcode}.mixcr.align.report.txt").write_text(
            "Total sequencing reads: 100\nSuccessfully aligned reads: 2 (2%)\n")
        manifest = root / "manifest.tsv"
        manifest.write_text(
            "sample\tbarcode_28\tcancer_type\thas_chimeric\n"
            f"{uuid}\t{barcode}\tCOAD\t0\n")
        out = root / "metrics.tsv"
        r = subprocess.run(
            [sys.executable, "-I", str(ROOT / "scripts" / "sample_metrics.py"),
             "--results-root", str(root / "res"), "--manifest", str(manifest),
             "--output", str(out)], capture_output=True, text=True)
        failures = check(failures, "CLI sample_metrics exit", r.returncode, 0)
        with open(out, newline="") as f:
            got = next(csv.DictReader(f, delimiter="\t"))
        for key, want in (
            ("mixcr_cdr3_reads", "10"), ("mixcr_TRB_cdr3_reads", "10"),
            ("mixcr_IGH_cdr3_reads", "0"), ("mixcr_clonotypes", "1"),
            ("mixcr_mean_cdr3_nt", "36.0"), ("mixcr_cdr3_frac", "0.1"),
            ("mixcr_top_clone_frac", "1.0"), ("mixcr_clonality", "1.0"),
            ("mixcr_generation", "current"), ("mixcr_count_unit", "read"),
            ("trust4_cdr3_reads", "5"), ("trust4_cdr3_frac", "0.05"),
            ("trust4_count_unit", "read"), ("read_layout", "single-end"),
        ):
            failures = check(failures, f"CLI metrics {key}", got.get(key), want)
    return failures


def cli_malformed_readinfo_case():
    """End-to-end: a malformed/undecodable readinfo must not abort cohort QC.

    docs/metrics_reference.md promises empty read_length/read_layout for a
    malformed readinfo. Before 2026-12-23 an invalid-UTF-8 readinfo crashed
    the whole QC run with an uncaught UnicodeDecodeError (review r2 finding).
    """
    failures = 0
    columns = ["barcode_28", "barcode_15", "barcode_12", "cancer_type", "tool",
               "chain", "cdr3_nt", "cdr3_aa", "v_gene", "j_gene", "c_gene",
               "read_count", "clone_fraction", "clone_count", "count_unit"]
    barcode = "TCGA-AA-0002-01A-01R-1022-07"
    uuid = "22222222-2222-3333-4444-555555555555"
    with tempfile.TemporaryDirectory() as td:
        root = pathlib.Path(td)
        d = root / "res" / "COAD" / "TCGA-AA-0002" / uuid
        d.mkdir(parents=True)
        with open(d / f"{barcode}.unified.tsv", "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(columns)
            w.writerow([barcode, "-".join(barcode.split("-")[:4]),
                        "-".join(barcode.split("-")[:3]), "COAD", "mixcr", "TRB",
                        INTACT_NT, "CARDW", "TRBV28", "TRBJ2-7", "TRBC2",
                        "10", "", "10", "read_pair"])
        (d / f"{barcode}.mixcr.readinfo.tsv").write_bytes(
            b"\xff\xfe not utf-8 \x80\x81 truncated\n")
        (d / f"{barcode}.mixcr.done").write_text(
            "mixcr-v2 genomic-only threads=4 xmx=40g 2026-12-19T00:00:00+00:00\n")
        (d / f"{barcode}.mixcr.align.report.txt").write_text(
            "Total sequencing reads: 100\nSuccessfully aligned reads: 10 (10%)\n")
        manifest = root / "manifest.tsv"
        manifest.write_text(
            "sample\tbarcode_28\tcancer_type\thas_chimeric\n"
            f"{uuid}\t{barcode}\tCOAD\t0\n")
        out = root / "metrics.tsv"
        r = subprocess.run(
            [sys.executable, "-I", str(ROOT / "scripts" / "sample_metrics.py"),
             "--results-root", str(root / "res"), "--manifest", str(manifest),
             "--output", str(out)], capture_output=True, text=True)
        failures = check(failures, "CLI malformed readinfo does not abort cohort QC",
                         r.returncode, 0)
        if r.returncode != 0:
            print(r.stdout + r.stderr)
            return failures
        with open(out, newline="") as f:
            got = next(csv.DictReader(f, delimiter="\t"))
        failures = check(failures, "CLI malformed readinfo read_length empty",
                         got.get("read_length"), "")
        failures = check(failures, "CLI malformed readinfo read_layout empty",
                         got.get("read_layout"), "")
        failures = check(failures, "CLI malformed readinfo keeps metrics",
                         got.get("mixcr_cdr3_reads"), "10")
    return failures


def main():
    failures = 0
    for name, sample_row, expected in CASES:
        failures = check(failures, name, sm.is_productive(sample_row), expected)
    failures += helper_cases()
    failures += cli_numeric_case()
    failures += cli_malformed_readinfo_case()
    total = TOTAL
    print(f"{total - failures}/{total} cases pass")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
