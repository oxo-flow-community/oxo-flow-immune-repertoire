#!/usr/bin/env python3
"""Regression tests for the TRUST4 zero-clone contract and AIRR header checks.

TRUST4 writes no native output when a sample has zero clonotypes. The trust4
rule records that state as an EMPTY cdr3.out/report.tsv plus a canonical
header-only AIRR table, but verify_batch used to reject any empty file, so such
a sample could never count toward EXPECTED and a shard could never finish
cleanly. Later verification must also reject populated/missing natives beside a
header-only AIRR table, malformed AIRR headers, and invalid UTF-8 without
crashing verify_sample or the JSON report.

Cases:
  1. canonical header-only AIRR + empty natives -> completeness passes, sample passes
  2. populated AIRR + empty natives -> both natives reported (truncation)
  3. header-only AIRR + truncated native -> still reported
  4. populated natives + header-only AIRR -> explicit contract violation
  5. missing / one-missing natives + header-only AIRR -> explicit contract violation
  6. malformed AIRR headers (blank/whitespace, partial, duplicate, extra,
     missing/reordered, truncated, NUL/binary) -> fail closed with structured reason
  7. invalid UTF-8 AIRR (header-only and populated paths) -> structured errors,
     verify_sample and CLI --json report still emitted
  8. NUL/binary bytes anywhere in the AIRR file, including populated body
     fields (sequence, junction_aa, v_call, locus, consensus_count) and beyond
     the first scan chunk -> structured rejection, CLI JSON nonzero
  9. production standardize_clonotypes.py rejects consensus_count NUL (empty
     and populated natives); verify_batch emits a failing JSON report without
     traceback when given a legacy unified row with malformed/NUL read_count or
     clone_fraction, while preserving conservation checks
 10. multi-row fixture reaching cross_tool's per-chain log-fraction path:
     negative (single/compensating/both-tool) clone_fraction values are
     structured consistency problems, never math.log10 crashes; CLI --json and
     --print-ok-count exit cleanly without traceback
 11. invalid-UTF-8 / truncated / unreadable unified.tsv yields a structured
     failing report across verify_sample, normal CLI, --json and
     --print-ok-count without UnicodeDecodeError tracebacks
 12. missing trust4.done -> reported
 13. source mutations restoring the old line-count-only helper, the old
     header-only NUL scan, the unguarded float() usage crash, the negative-blind
     fraction sum check, unguarded math.log10 and raw read_unified decode fail

Run: python3 -I test/verify_batch_zero_clone_selftest.py
"""
import csv
import importlib.util
import json
import pathlib
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"
BARCODE = "TCGA-AA-0001-01A-01R-1022-07"
CANCER = "COAD"
SAMPLE_ID = "00000000-0000-0000-0000-000000000001"
CDR3_HEADER = b"#count\tfrequency\tCDR3nt\tCDR3aa\tV\tD\tJ\tC\n"
REPORT_HEADER = b"count\tfrequency\tCDR3nt\tCDR3aa\tV\tD\tJ\tC\n"


def load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sc = load("standardize_clonotypes")
vb = load("verify_batch")
TRUST4_TEMPLATE = (SCRIPTS / "templates/trust4_airr_header.tsv").read_bytes()


def airr_row(**overrides):
    """Build one canonical 24-column AIRR data row (overrides may hold NULs)."""
    values = {c: "" for c in vb.TRUST4_AIRR_COLUMNS}
    values.update({
        "sequence_id": "assemble0",
        "sequence": "ACGT",
        "productive": "T",
        "locus": "TRB",
        "v_call": "TRBV28*01",
        "j_call": "TRBJ2-7*01",
        "c_call": "TRBC2*01",
        "junction": "TGTGCCAGCAGCTTAGGACAGGCCTATGAACAGTACTTC",
        "junction_aa": "CASSLGQAYEQYF",
        "complete_vdj": "T",
        "consensus_count": "5",
    })
    values.update(overrides)
    return ("\t".join(values[c] for c in vb.TRUST4_AIRR_COLUMNS) + "\n").encode("utf-8")


def build(td, airr_rows=0, cdr3=b"", report=b"", airr=None, drop=()):
    d = pathlib.Path(td) / "results" / CANCER / "TCGA-AA-0001" / SAMPLE_ID
    d.mkdir(parents=True)
    shutil.copy(SCRIPTS / "templates/mixcr_clones_header.tsv",
                d / f"{BARCODE}.mixcr.clones.tsv")
    (d / f"{BARCODE}.mixcr.qc.json").write_text("[]\n")
    (d / f"{BARCODE}.mixcr.done").write_text("mixcr-v2 genomic-only threads=4 xmx=40g 2026-12-08\n")
    (d / f"{BARCODE}.mixcr.readinfo.tsv").write_text("u\t75\tpaired-end\t163\n")
    if "trust4_cdr3.out" not in drop:
        (d / f"{BARCODE}.trust4_cdr3.out").write_bytes(cdr3)
    if "trust4_report.tsv" not in drop:
        (d / f"{BARCODE}.trust4_report.tsv").write_bytes(report)
    if "trust4_airr.tsv" not in drop:
        if airr is None:
            shutil.copy(SCRIPTS / "templates/trust4_airr_header.tsv",
                        d / f"{BARCODE}.trust4_airr.tsv")
            if airr_rows:
                header = (d / f"{BARCODE}.trust4_airr.tsv").read_text().rstrip("\n").split("\t")
                with open(d / f"{BARCODE}.trust4_airr.tsv", "a") as f:
                    for i in range(airr_rows):
                        f.write("\t".join(f"x{i}" for _ in header) + "\n")
        else:
            (d / f"{BARCODE}.trust4_airr.tsv").write_bytes(airr)
    (d / f"{BARCODE}.trust4.done").write_text("ok\n")
    (d / f"{BARCODE}.unified.tsv").write_text("\t".join(sc.COLUMNS) + "\n")
    (d / f"{BARCODE}.unified.done").write_text("ok\n")
    (d / f"{BARCODE}.tmp_cleaned").write_text("")
    return d


def run_standardize(sample_dir):
    d = pathlib.Path(sample_dir)
    return subprocess.run(
        [sys.executable, "-I", str(SCRIPTS / "standardize_clonotypes.py"),
         "--mixcr", str(d / f"{BARCODE}.mixcr.clones.tsv"),
         "--trust4-airr", str(d / f"{BARCODE}.trust4_airr.tsv"),
         "--barcode", BARCODE, "--cancer", CANCER,
         "--output", str(d / f"{BARCODE}.unified.tsv")],
        capture_output=True, text=True)


def rewrite_unified_rows(unified_path, mutate):
    with open(unified_path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        fieldnames = reader.fieldnames
    mutate(rows)
    with open(unified_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def rewrite_unified_fields(unified_path, **updates):
    rewrite_unified_rows(
        unified_path,
        lambda rows: [row.update(updates) for row in rows])


def build_multirow(td, cdr3=CDR3_HEADER, report=REPORT_HEADER):
    """Build a passing sample with 6 shared productive TRB CDR3aa per tool,
    exercising cross_tool's per-chain log-fraction path."""
    d = build(td, cdr3=cdr3, report=report)
    mixcr_header = (SCRIPTS / "templates/mixcr_clones_header.tsv").read_text().rstrip("\n").split("\t")
    airr_header = TRUST4_TEMPLATE.decode().rstrip("\n").split("\t")
    mixcr_lines = ["\t".join(mixcr_header)]
    airr_lines = ["\t".join(airr_header)]
    for i in range(6):
        aa = "CASSL" + chr(65 + i) * 3 + "F"
        nt = "TGT" + "GCC" * (8 + i)
        vals = {c: "" for c in mixcr_header}
        vals.update({
            "cloneId": str(i + 1),
            "readCount": str(10 + i),
            "readFraction": "0",
            "allVHitsWithScore": f"TRBV{20 + i}(100)",
            "allJHitsWithScore": "TRBJ2-7(100)",
            "allCHitsWithScore": "TRBC2(100)",
            "nSeqCDR3": nt,
            "aaSeqCDR3": aa,
            "refPoints": "0",
            "chain": "TRB",
        })
        mixcr_lines.append("\t".join(vals[c] for c in mixcr_header))
        airr_vals = {c: "" for c in airr_header}
        airr_vals.update({
            "sequence_id": f"assemble{i}",
            "sequence": "ACGT",
            "rev_comp": "F",
            "productive": "T",
            "locus": "TRB",
            "v_call": f"TRBV{20 + i}*01",
            "j_call": "TRBJ2-7*01",
            "c_call": "TRBC2*01",
            "junction": nt,
            "junction_aa": aa,
            "complete_vdj": "T",
            "consensus_count": str(5 + i),
        })
        airr_lines.append("\t".join(airr_vals[c] for c in airr_header))
    (d / f"{BARCODE}.mixcr.clones.tsv").write_text("\n".join(mixcr_lines) + "\n")
    (d / f"{BARCODE}.trust4_airr.tsv").write_text("\n".join(airr_lines) + "\n")
    proc = run_standardize(d)
    return d, proc


OLD_LINE_COUNT_INFO = '''def _trust4_airr_info(sample_dir, barcode):
    airr = os.path.join(sample_dir, f"{barcode}.trust4_airr.tsv")
    try:
        with open(airr, newline="") as f:
            n = sum(1 for _ in f)
    except OSError:
        return {"status": "missing", "problem": None, "header_only": False}
    return {"status": "header_only" if n == 1 else "populated",
            "problem": None, "header_only": n == 1}
'''

# Round-2 re-review mutation target: the 5b3a563 helper validated the header and
# checked NUL only in the first line, accepting NUL inside populated body fields.
HEADER_ONLY_NUL_INFO = r'''def _trust4_airr_info(sample_dir, barcode):
    airr = os.path.join(sample_dir, f"{barcode}.trust4_airr.tsv")
    try:
        with open(airr, "rb") as f:
            raw_first = f.readline()
            raw_second = f.readline()
    except FileNotFoundError:
        return {"status": "missing", "problem": None, "header_only": False}
    except OSError as exc:
        return {"status": "invalid", "problem": f"unreadable: {exc}",
                "header_only": False}
    if not raw_first:
        return {"status": "invalid", "problem": "empty file",
                "header_only": False}
    if b"\x00" in raw_first:
        return {"status": "invalid",
                "problem": "binary/NUL content in AIRR table",
                "header_only": False}
    try:
        first = raw_first.decode("utf-8")
    except UnicodeDecodeError as exc:
        return {"status": "invalid", "problem": f"invalid utf-8: {exc}",
                "header_only": False}
    has_newline = first.endswith("\n")
    header = first[:-1] if has_newline else first
    problem = _airr_header_problem(header)
    if problem is not None:
        return {"status": "invalid", "problem": problem, "header_only": False}
    if not has_newline:
        return {"status": "invalid",
                "problem": "truncated: no trailing newline",
                "header_only": False}
    if not raw_second:
        return {"status": "header_only", "problem": None, "header_only": True}
    return {"status": "populated", "problem": None, "header_only": False}
'''

# Round-3 mutation target: cross_tool.usage's unguarded float(read_count).
OLD_USAGE = '''    def usage(tool, chain=None):
        counts = {}
        for r in by_tool.get(tool, []):
            if (r["v_gene"] and is_productive_cdr3(r)
                    and (chain is None or r["chain"] == chain)):
                counts[r["v_gene"]] = counts.get(r["v_gene"], 0) + float(r["read_count"] or 0)
        total = sum(counts.values())
        return {g: c / total for g, c in counts.items()} if total else {}
'''


def load_verify_source(td, src, tag):
    model = pathlib.Path(td) / f"model_{tag}"
    (model / "scripts").mkdir(parents=True)
    for dep in ("standardize_clonotypes.py", "repertoire_sets.py",
                "sample_metrics.py", "check_tsv_integrity.py"):
        (model / "scripts" / dep).symlink_to(SCRIPTS / dep)
    path = model / "scripts" / "verify_batch.py"
    path.write_text(src)
    spec = importlib.util.spec_from_file_location(f"verify_batch_mutated_{tag}", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_mutated_verify(td, info_source=OLD_LINE_COUNT_INFO, tag="line_count"):
    """Load verify_batch with a reverted AIRR helper (default: line-count-only)."""
    src = (SCRIPTS / "verify_batch.py").read_text()
    start = src.index("def _trust4_airr_info(sample_dir, barcode):")
    end = src.index("\n\ndef _trust4_airr_header_only(")
    mutated = src[:start] + info_source.rstrip("\n") + src[end:]
    return load_verify_source(td, mutated, tag)


def main():
    failures = 0
    total = 0

    def check(name, got, want):
        nonlocal failures, total
        total += 1
        ok = got == want
        failures += 0 if ok else 1
        print(("PASS" if ok else "FAIL") + f"  {name}: got {got!r}, want {want!r}")

    check("canonical AIRR columns match template",
          "\t".join(vb.TRUST4_AIRR_COLUMNS) + "\n", TRUST4_TEMPLATE.decode())

    with tempfile.TemporaryDirectory() as td:
        d = build(td)
        check("zero-clone completeness", vb.check_completeness(str(d), BARCODE), [])
        report = vb.verify_sample(str(d))
        check("zero-clone verify_sample pass", report.get("pass"), True)
        check("zero-clone conservation", vb.check_conservation(str(d), BARCODE, CANCER, []),
              (True, ""))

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
    for label, kwargs, bad_native in (
        ("populated cdr3.out + empty report", {"cdr3": CDR3_HEADER, "report": b""}, "trust4_cdr3.out"),
        ("empty cdr3.out + populated report", {"cdr3": b"", "report": REPORT_HEADER}, "trust4_report.tsv"),
        ("populated cdr3.out + populated report",
         {"cdr3": CDR3_HEADER, "report": REPORT_HEADER}, "trust4_cdr3.out"),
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

    # Missing / one-missing natives beside header-only AIRR must fail with the
    # documented explicit contract message (defect 3: the generic missing
    # short-circuit used to hide it in check_completeness).
    native_contract = "missing native file with header-only AIRR table"
    with tempfile.TemporaryDirectory() as td:
        d = build(td, drop=("trust4_cdr3.out", "trust4_report.tsv"))
        missing = vb.check_completeness(str(d), BARCODE)
        check("both natives missing: explicit contract entries", sorted(missing), sorted([
            f"trust4:{BARCODE}.trust4_cdr3.out ({native_contract})",
            f"trust4:{BARCODE}.trust4_report.tsv ({native_contract})",
        ]))
        ok, detail = vb.check_conservation(str(d), BARCODE, CANCER, [])
        check("both natives missing: conservation fails closed", ok, False)
        check("both natives missing: conservation names both",
              "zero-clone contract violation" in detail and native_contract in detail
              and "trust4_cdr3.out" in detail and "trust4_report.tsv" in detail, True)
        check("both natives missing: verify_sample fails",
              vb.verify_sample(str(d)).get("pass"), False)

    for missing_name, other_name in (("trust4_cdr3.out", "trust4_report.tsv"),
                                     ("trust4_report.tsv", "trust4_cdr3.out")):
        with tempfile.TemporaryDirectory() as td:
            d = build(td, drop=(missing_name,))
            missing = vb.check_completeness(str(d), BARCODE)
            check(f"one native missing ({missing_name}): explicit contract entries",
                  sorted(missing), sorted([
                      f"trust4:{BARCODE}.{missing_name} ({native_contract})",
                      f"trust4:{BARCODE}.{other_name} (empty file)",
                  ]))
            ok, detail = vb.check_conservation(str(d), BARCODE, CANCER, [])
            check(f"one native missing ({missing_name}): conservation fails closed",
                  ok, False)
            check(f"one native missing ({missing_name}): conservation detail",
                  "zero-clone contract violation" in detail
                  and missing_name in detail and native_contract in detail, True)
            check(f"one native missing ({missing_name}): verify_sample fails",
                  vb.verify_sample(str(d)).get("pass"), False)

    # Genuine canonical-header validation for header-only AIRR tables (defect 1).
    header_cols = list(vb.TRUST4_AIRR_COLUMNS)
    malformed_headers = [
        ("blank line", b"\n", "blank or whitespace-only"),
        ("whitespace-only", b" \t \n", "blank or whitespace-only"),
        ("partial header", b"sequence_id\tlocus\n", "missing="),
        ("single column header", b"sequence_id\n", "got 1 column"),
        ("binary NUL line", b"\x00\n", "binary/NUL"),
        ("NUL inside header", b"sequence_id\x00\t"
         + b"\t".join(c.encode() for c in header_cols[1:]) + b"\n", "binary/NUL"),
        ("duplicate column",
         ("\t".join(header_cols[:-1] + [header_cols[0]]) + "\n").encode(),
         "duplicate column"),
        ("extra column",
         ("\t".join(header_cols + ["extra"]) + "\n").encode(),
         "unexpected=['extra']"),
        ("missing column",
         ("\t".join(header_cols[:-1]) + "\n").encode(),
         "missing=['consensus_count']"),
        ("reordered columns",
         ("\t".join([header_cols[1], header_cols[0]] + header_cols[2:]) + "\n").encode(),
         "canonical order"),
        ("truncated header no newline",
         ("\t".join(header_cols)).encode(), "truncated: no trailing newline"),
        ("CRLF header",
         ("\t".join(header_cols) + "\r\n").encode(), "invalid AIRR header"),
    ]
    for label, airr_bytes, expected_reason in malformed_headers:
        with tempfile.TemporaryDirectory() as td:
            d = build(td, airr=airr_bytes)
            missing = vb.check_completeness(str(d), BARCODE)
            check(f"malformed header ({label}): structured completeness reason",
                  any(f"trust4:{BARCODE}.trust4_airr.tsv" in m and expected_reason in m
                      for m in missing), True)
            report = vb.verify_sample(str(d))
            check(f"malformed header ({label}): verify_sample fails",
                  report.get("pass"), False)
            ok, detail = vb.check_conservation(str(d), BARCODE, CANCER, [])
            check(f"malformed header ({label}): conservation fails closed",
                  ok is False and expected_reason in detail, True)
            check(f"malformed header ({label}): not header-only",
                  vb._trust4_airr_header_only(str(d), BARCODE), False)

    with tempfile.TemporaryDirectory() as td:
        d = build(td, airr=b"sequence_id\tlocus\nfoo\tTRB\n")
        missing = vb.check_completeness(str(d), BARCODE)
        check("populated noncanonical header rejected",
              any("trust4_airr.tsv (invalid AIRR header" in m for m in missing), True)
        check("populated noncanonical header verify_sample fails",
              vb.verify_sample(str(d)).get("pass"), False)

    # NUL bytes anywhere in a populated AIRR body are binary content: cti's
    # UTF-8 decode accepts NUL and only checks column counts, and the QUOTE_NONE
    # AIRR parser accepts NUL inside fields, so without a whole-file scan these
    # inputs passed completeness, conservation and verify_sample.
    nul_reason = "binary/NUL content in AIRR table"
    with tempfile.TemporaryDirectory() as td:
        d = build(td, airr=TRUST4_TEMPLATE + airr_row(),
                  cdr3=CDR3_HEADER, report=REPORT_HEADER)
        info = vb._trust4_airr_info(str(d), BARCODE)
        check("valid populated AIRR info",
              (info["status"], info["problem"], info["header_only"]),
              ("populated", None, False))

    body_nul_cases = [
        ("sequence", airr_row(sequence="AC\x00GT")),
        ("junction_aa", airr_row(junction_aa="CASSL\x00QAYEQYF")),
        ("v_call", airr_row(v_call="TRBV28\x00*01")),
        ("locus", airr_row(locus="TR\x00B")),
        ("consensus_count", airr_row(consensus_count="5\x00")),
    ]
    for field, row in body_nul_cases:
        for natives_label, cdr3, report in (("empty natives", b"", b""),
                                            ("populated natives", CDR3_HEADER, REPORT_HEADER)):
            label = f"body NUL in {field} ({natives_label})"
            with tempfile.TemporaryDirectory() as td:
                d = build(td, airr=TRUST4_TEMPLATE + row, cdr3=cdr3, report=report)
                missing = vb.check_completeness(str(d), BARCODE)
                check(f"{label}: structured completeness reason",
                      any(f"trust4:{BARCODE}.trust4_airr.tsv ({nul_reason})" == m
                          for m in missing), True)
                ok, detail = vb.check_conservation(str(d), BARCODE, CANCER, [])
                check(f"{label}: conservation fails closed",
                      ok is False and nul_reason in detail, True)
                report_row = vb.verify_sample(str(d))
                check(f"{label}: verify_sample fails",
                      report_row.get("pass"), False)
                check(f"{label}: verify_sample records NUL",
                      any(nul_reason in m for m in report_row.get("missing", [])), True)

    with tempfile.TemporaryDirectory() as td:
        bad_header = TRUST4_TEMPLATE.replace(b"sequence_id", b"sequence\x00id", 1)
        d = build(td, airr=bad_header + airr_row(junction_aa="CASSL\x00QAYEQYF"),
                  cdr3=CDR3_HEADER, report=REPORT_HEADER)
        missing = vb.check_completeness(str(d), BARCODE)
        check("header+body NUL: structured completeness reason",
              any(nul_reason in m for m in missing), True)
        check("header+body NUL: verify_sample fails",
              vb.verify_sample(str(d)).get("pass"), False)
        ok, detail = vb.check_conservation(str(d), BARCODE, CANCER, [])
        check("header+body NUL: conservation fails closed",
              ok is False and nul_reason in detail, True)

    with tempfile.TemporaryDirectory() as td:
        padded_airr = (TRUST4_TEMPLATE + airr_row(sequence="A" * 70000)
                       + airr_row(junction_aa="CASSL\x00QAYEQYF"))
        d = build(td, airr=padded_airr, cdr3=CDR3_HEADER, report=REPORT_HEADER)
        check("body NUL beyond first scan chunk detected",
              any(nul_reason in m for m in vb.check_completeness(str(d), BARCODE)), True)
        check("body NUL beyond first scan chunk verify_sample fails",
              vb.verify_sample(str(d)).get("pass"), False)

    with tempfile.TemporaryDirectory() as td:
        d = build(td, airr=b"x" * 5000 + b"\n",
                  cdr3=CDR3_HEADER, report=REPORT_HEADER)
        missing = vb.check_completeness(str(d), BARCODE)
        check("oversized header line rejected",
              any("header line longer than" in m for m in missing), True)
        check("oversized header line verify_sample fails",
              vb.verify_sample(str(d)).get("pass"), False)

    # Invalid UTF-8 must be reported structurally for populated and header-only
    # paths alike, without aborting verify_sample or the JSON report (defect 2).
    invalid_utf8_cases = [
        ("invalid utf-8 header-only, empty natives", b"\xff\xfe\n", b"", b""),
        ("invalid utf-8 header-only, populated natives", b"\xff\xfe\n",
         CDR3_HEADER, REPORT_HEADER),
        ("invalid utf-8 body, empty natives",
         TRUST4_TEMPLATE + b"assemble0\t\xff\n", b"", b""),
        ("invalid utf-8 body, populated natives",
         TRUST4_TEMPLATE + b"assemble0\t\xff\n", CDR3_HEADER, REPORT_HEADER),
    ]
    for label, airr_bytes, cdr3, report in invalid_utf8_cases:
        with tempfile.TemporaryDirectory() as td:
            d = build(td, airr=airr_bytes, cdr3=cdr3, report=report)
            try:
                missing = vb.check_completeness(str(d), BARCODE)
                comp_exc = None
            except Exception as exc:
                missing = []
                comp_exc = f"{type(exc).__name__}: {exc}"
            check(f"{label}: check_completeness does not raise", comp_exc, None)
            check(f"{label}: structured invalid utf-8 completeness entry",
                  any(f"trust4:{BARCODE}.trust4_airr.tsv (invalid utf-8:" in m
                      for m in missing), True)
            try:
                report_row = vb.verify_sample(str(d))
                vs_exc = None
            except Exception as exc:
                report_row = {}
                vs_exc = f"{type(exc).__name__}: {exc}"
            check(f"{label}: verify_sample returns a report", vs_exc, None)
            check(f"{label}: verify_sample fails", report_row.get("pass"), False)
            check(f"{label}: conservation fails structurally",
                  report_row.get("conservation_ok") is False
                  and "utf-8" in report_row.get("conservation_detail", ""), True)

    # CLI report JSON must still be emitted with a structured failure (not a
    # traceback) on both header-only and populated invalid-UTF-8 paths.
    for label, airr_bytes, cdr3, report in (
        ("header-only invalid utf-8", b"\xff\xfe\n", b"", b""),
        ("populated invalid utf-8 body",
         TRUST4_TEMPLATE + b"assemble0\t\xff\n", CDR3_HEADER, REPORT_HEADER),
    ):
        with tempfile.TemporaryDirectory() as td:
            build(td, airr=airr_bytes, cdr3=cdr3, report=report)
            out_json = pathlib.Path(td) / "report.json"
            proc = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", str(pathlib.Path(td) / "results"),
                 "--json", str(out_json)],
                capture_output=True, text=True)
            check(f"cli ({label}): exit 1", proc.returncode, 1)
            check(f"cli ({label}): no traceback",
                  "Traceback" not in proc.stderr and "Traceback" not in proc.stdout, True)
            data = json.loads(out_json.read_text()) if out_json.exists() else []
            check(f"cli ({label}): report JSON emitted", len(data), 1)
            if data:
                check(f"cli ({label}): JSON records invalid utf-8",
                      any("invalid utf-8" in m for m in data[0].get("missing", [])), True)
                check(f"cli ({label}): JSON row fails", data[0].get("pass"), False)

    # CLI must exit nonzero and emit a failing JSON report for body NUL bytes.
    for field, row in (("sequence", airr_row(sequence="AC\x00GT")),
                       ("junction_aa", airr_row(junction_aa="CASSL\x00QAYEQYF"))):
        label = f"cli body NUL in {field}"
        with tempfile.TemporaryDirectory() as td:
            build(td, airr=TRUST4_TEMPLATE + row,
                  cdr3=CDR3_HEADER, report=REPORT_HEADER)
            out_json = pathlib.Path(td) / "report.json"
            proc = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", str(pathlib.Path(td) / "results"),
                 "--json", str(out_json)],
                capture_output=True, text=True)
            check(f"{label}: exit 1", proc.returncode, 1)
            check(f"{label}: no traceback",
                  "Traceback" not in proc.stderr and "Traceback" not in proc.stdout, True)
            data = json.loads(out_json.read_text()) if out_json.exists() else []
            check(f"{label}: report JSON emitted", len(data), 1)
            if data:
                check(f"{label}: JSON records NUL",
                      any(nul_reason in m for m in data[0].get("missing", [])), True)
                check(f"{label}: JSON conservation fails",
                      data[0].get("conservation_ok") is False
                      and nul_reason in data[0].get("conservation_detail", ""), True)
                check(f"{label}: JSON row fails", data[0].get("pass"), False)

    # End-to-end: production standardize_clonotypes.py must reject
    # consensus_count NUL (binary/NUL anywhere in input) with exit 2, structured
    # stderr and no unified output, for empty and populated natives.
    for natives_label, cdr3, report in (("empty natives", b"", b""),
                                        ("populated natives", CDR3_HEADER, REPORT_HEADER)):
        label = f"standardize consensus_count NUL ({natives_label})"
        with tempfile.TemporaryDirectory() as td:
            d = build(td, airr=TRUST4_TEMPLATE + airr_row(consensus_count="5\x00"),
                      cdr3=cdr3, report=report)
            unified = d / f"{BARCODE}.unified.tsv"
            unified.unlink()
            proc = run_standardize(d)
            check(f"{label}: exit 2", proc.returncode, 2)
            check(f"{label}: structured binary/NUL stderr",
                  "binary/NUL content" in proc.stderr, True)
            check(f"{label}: no traceback", "Traceback" not in proc.stderr, True)
            check(f"{label}: unified not emitted", unified.exists(), False)

    # End-to-end: a legacy/production-shaped unified row derived from a
    # consensus_count NUL AIRR (read_count="5\x00") must produce a structured
    # failing JSON report, not a ValueError traceback, for both native states.
    for natives_label, cdr3, report in (("empty natives", b"", b""),
                                        ("populated natives", CDR3_HEADER, REPORT_HEADER)):
        label = f"verify_batch consensus_count NUL ({natives_label})"
        with tempfile.TemporaryDirectory() as td:
            d = build(td, airr=TRUST4_TEMPLATE + airr_row(consensus_count="5"),
                      cdr3=cdr3, report=report)
            proc_std = run_standardize(d)
            check(f"{label}: valid AIRR standardizes", proc_std.returncode, 0)
            unified = d / f"{BARCODE}.unified.tsv"
            rewrite_unified_fields(unified, read_count="5\x00", clone_count="5\x00",
                                   clone_fraction="")
            (d / f"{BARCODE}.trust4_airr.tsv").write_bytes(
                TRUST4_TEMPLATE + airr_row(consensus_count="5\x00"))
            out_json = pathlib.Path(td) / "report.json"
            proc = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", str(pathlib.Path(td) / "results"),
                 "--json", str(out_json)],
                capture_output=True, text=True)
            check(f"{label}: CLI exit 1", proc.returncode, 1)
            check(f"{label}: no traceback",
                  "Traceback" not in proc.stderr and "Traceback" not in proc.stdout, True)
            data = json.loads(out_json.read_text()) if out_json.exists() else []
            check(f"{label}: JSON emitted", len(data), 1)
            if data:
                row_report = data[0]
                check(f"{label}: JSON pass false", row_report.get("pass"), False)
                check(f"{label}: JSON missing NUL reason",
                      any(nul_reason in m for m in row_report.get("missing", [])), True)
                check(f"{label}: JSON conservation fails",
                      row_report.get("conservation_ok") is False
                      and nul_reason in row_report.get("conservation_detail", ""), True)
                check(f"{label}: JSON consistency records malformed count",
                      any("non-numeric read_count" in p
                          for p in row_report.get("consistency_problems", [])), True)

    # Direct malformed unified read_count / clone_fraction fields: no crash,
    # structured consistency entries, conservation still evaluated, CLI JSON.
    malformed_unified_cases = (
        ("NUL read_count", "5\x00", "5\x00", "", "non-numeric read_count"),
        ("text read_count", "abc", "abc", "", "non-numeric read_count"),
        ("NaN read_count", "nan", "nan", "", "non-finite read_count"),
        ("Inf read_count", "inf", "inf", "", "non-finite read_count"),
        ("negative read_count", "-5", "-5", "", "negative read_count"),
        ("malformed clone_fraction", "5", "5", "bad", "non-numeric clone_fraction"),
        ("non-finite clone_fraction", "5", "5", "nan", "non-finite clone_fraction"),
        ("Inf clone_fraction", "5", "5", "inf", "non-finite clone_fraction"),
        ("negative clone_fraction", "5", "5", "-0.5", "negative clone_fraction"),
        ("out-of-range clone_fraction", "5", "5", "1.5",
         "clone_fraction out of range [0, 1]"),
    )
    for label, rc_value, cc_value, frac_value, expected_problem in malformed_unified_cases:
        with tempfile.TemporaryDirectory() as td:
            d = build(td, airr=TRUST4_TEMPLATE + airr_row(consensus_count="5"),
                      cdr3=CDR3_HEADER, report=REPORT_HEADER)
            proc_std = run_standardize(d)
            check(f"malformed unified ({label}): standardizer baseline ok",
                  proc_std.returncode, 0)
            unified = d / f"{BARCODE}.unified.tsv"
            rewrite_unified_fields(unified, read_count=rc_value,
                                   clone_count=cc_value,
                                   clone_fraction=frac_value)
            try:
                report_row = vb.verify_sample(str(d))
                vs_exc = None
            except Exception as exc:
                report_row = {}
                vs_exc = f"{type(exc).__name__}: {exc}"
            check(f"malformed unified ({label}): verify_sample no exception",
                  vs_exc, None)
            check(f"malformed unified ({label}): structured consistency problem",
                  any(expected_problem in p
                      for p in report_row.get("consistency_problems", [])), True)
            check(f"malformed unified ({label}): verify_sample fails",
                  report_row.get("pass"), False)
            check(f"malformed unified ({label}): conservation check preserved",
                  report_row.get("conservation_ok") is False
                  and "expected" in report_row.get("conservation_detail", ""), True)
            out_json = pathlib.Path(td) / "report.json"
            proc = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", str(pathlib.Path(td) / "results"),
                 "--json", str(out_json)],
                capture_output=True, text=True)
            check(f"malformed unified ({label}): CLI exit 1", proc.returncode, 1)
            check(f"malformed unified ({label}): CLI no traceback",
                  "Traceback" not in proc.stderr and "Traceback" not in proc.stdout, True)
            data = json.loads(out_json.read_text()) if out_json.exists() else []
            check(f"malformed unified ({label}): JSON emitted", len(data), 1)
            if data:
                check(f"malformed unified ({label}): JSON pass false",
                      data[0].get("pass"), False)
                check(f"malformed unified ({label}): JSON consistency reason",
                      any(expected_problem in p
                          for p in data[0].get("consistency_problems", [])), True)
                check(f"malformed unified ({label}): JSON conservation failed",
                      data[0].get("conservation_ok") is False, True)

    # Round-5: unreadable unified tables (invalid UTF-8, truncated rows, OS
    # errors) must yield structured failing reports, not UnicodeDecodeError
    # tracebacks, across direct verify, normal CLI, --json and --print-ok-count.
    def build_valid_unified(td):
        d = build(td, airr=TRUST4_TEMPLATE + airr_row(consensus_count="5"),
                  cdr3=CDR3_HEADER, report=REPORT_HEADER)
        return d, run_standardize(d)

    def corrupt_invalid_utf8(unified):
        data = unified.read_bytes()
        nl = data.index(b"\n")
        unified.write_bytes(data[:nl + 5] + b"\xff" + data[nl + 5:])

    def corrupt_truncated_utf8(unified):
        unified.write_bytes(unified.read_bytes() + b"\xe2\x82")

    def corrupt_truncated_row(unified):
        data = unified.read_bytes()
        unified.write_bytes(data[:-8])

    def corrupt_directory(unified):
        unified.unlink()
        unified.mkdir()

    unreadable_unified_cases = (
        ("invalid utf-8 unified", corrupt_invalid_utf8, "invalid utf-8"),
        ("truncated invalid utf-8 unified", corrupt_truncated_utf8, "invalid utf-8"),
        ("truncated unified row", corrupt_truncated_row, "truncated"),
        ("unified path is directory", corrupt_directory, "unreadable unified.tsv"),
    )
    for label, corrupt, expected_issue in unreadable_unified_cases:
        with tempfile.TemporaryDirectory() as td:
            d, proc_std = build_valid_unified(td)
            check(f"unreadable unified ({label}): setup standardizes ok",
                  proc_std.returncode, 0)
            corrupt(d / f"{BARCODE}.unified.tsv")
            try:
                report_row = vb.verify_sample(str(d))
                vs_exc = None
            except Exception as exc:
                report_row = {}
                vs_exc = f"{type(exc).__name__}: {exc}"
            check(f"unreadable unified ({label}): verify_sample no exception",
                  vs_exc, None)
            check(f"unreadable unified ({label}): verify_sample fails",
                  report_row.get("pass"), False)
            combined = " ".join(
                [report_row.get("error", "")]
                + report_row.get("missing", [])
                + report_row.get("consistency_problems", [])
                + [report_row.get("conservation_detail", "")])
            check(f"unreadable unified ({label}): structured failure reason",
                  expected_issue in combined, True)
            results = str(pathlib.Path(td) / "results")
            out_json = pathlib.Path(td) / "report.json"
            proc = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", results, "--json", str(out_json)],
                capture_output=True, text=True)
            check(f"unreadable unified ({label}): CLI --json exit 1",
                  proc.returncode, 1)
            check(f"unreadable unified ({label}): CLI --json no traceback",
                  "Traceback" not in proc.stderr and "Traceback" not in proc.stdout,
                  True)
            data = json.loads(out_json.read_text()) if out_json.exists() else []
            check(f"unreadable unified ({label}): JSON emitted", len(data), 1)
            if data:
                check(f"unreadable unified ({label}): JSON pass false",
                      data[0].get("pass"), False)
                combined_json = " ".join(
                    [data[0].get("error", "")]
                    + data[0].get("missing", [])
                    + data[0].get("consistency_problems", [])
                    + [data[0].get("conservation_detail", "")])
                check(f"unreadable unified ({label}): JSON structured reason",
                      expected_issue in combined_json, True)
            proc_ok = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", results, "--print-ok-count"],
                capture_output=True, text=True)
            check(f"unreadable unified ({label}): print-ok-count exit 0",
                  proc_ok.returncode, 0)
            check(f"unreadable unified ({label}): print-ok-count no traceback",
                  "Traceback" not in proc_ok.stderr and "Traceback" not in proc_ok.stdout,
                  True)
            check(f"unreadable unified ({label}): print-ok-count outputs 0",
                  proc_ok.stdout.strip(), "0")
            proc_norm = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", results],
                capture_output=True, text=True)
            check(f"unreadable unified ({label}): normal CLI exit 1",
                  proc_norm.returncode, 1)
            check(f"unreadable unified ({label}): normal CLI no traceback",
                  "Traceback" not in proc_norm.stderr and "Traceback" not in proc_norm.stdout,
                  True)
            check(f"unreadable unified ({label}): normal CLI structured output",
                  expected_issue in proc_norm.stdout, True)

    # Round-5 mutation: restoring the unwrapped read_unified lets raw
    # UnicodeDecodeError escape verify_sample; fixed path returns structured.
    with tempfile.TemporaryDirectory() as td:
        src = (SCRIPTS / "verify_batch.py").read_text()
        start = src.index("def read_unified(path):")
        end = src.index("\n\ndef as_tuple(", start)
        old_read = r'''def read_unified(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for r in rows:
        if not r.get("count_unit"):
            r["count_unit"] = {"mixcr": "read_pair", "trust4": "read"}.get(r.get("tool", ""), "")
    return rows'''
        mut = load_verify_source(td, src[:start] + old_read + src[end:], "raw_decode")
        with tempfile.TemporaryDirectory() as sd:
            d, proc_std = build_valid_unified(sd)
            check("mutation raw-decode setup standardizes ok", proc_std.returncode, 0)
            corrupt_invalid_utf8(d / f"{BARCODE}.unified.tsv")
            try:
                mut.verify_sample(str(d))
                raised = None
            except UnicodeDecodeError as exc:
                raised = type(exc).__name__
            check("mutation caught: restored raw read_unified raises UnicodeDecodeError",
                  raised, "UnicodeDecodeError")
            fixed_row = vb.verify_sample(str(d))
            check("mutation: fixed verify_sample returns structured failing report",
                  fixed_row.get("pass"), False)
            check("mutation: fixed verify_sample reports invalid utf-8",
                  "invalid utf-8" in " ".join(
                      [fixed_row.get("error", "")]
                      + fixed_row.get("consistency_problems", [])
                      + fixed_row.get("missing", [])), True)

    # Multi-row fixture with >=5 shared productive TRB CDR3aa per tool reaches
    # cross_tool's per-chain pearson_logfraction path (math.log10). Negative or
    # compensating clone_fraction must be structured problems, never crashes.
    def set_first_tool(tool, value):
        def mutate(rows):
            for r in rows:
                if r.get("tool") == tool:
                    r["clone_fraction"] = value
                    return
        return mutate

    def set_both_first(value):
        def mutate(rows):
            seen = set()
            for r in rows:
                tool = r.get("tool")
                if tool in ("mixcr", "trust4") and tool not in seen:
                    r["clone_fraction"] = value
                    seen.add(tool)
        return mutate

    def set_tool_fractions(tool, values):
        def mutate(rows):
            idx = 0
            for r in rows:
                if r.get("tool") == tool:
                    if idx < len(values):
                        r["clone_fraction"] = values[idx]
                    idx += 1
        return mutate

    with tempfile.TemporaryDirectory() as td:
        d, proc_std = build_multirow(td)
        check("multirow baseline standardizes", proc_std.returncode, 0)
        base_report = vb.verify_sample(str(d))
        check("multirow baseline passes", base_report.get("pass"), True)
        check("multirow reaches per-chain log-fraction path",
              "pearson_logfraction_TRB" in base_report, True)
        check("multirow shared CDR3aa >=5",
              base_report.get("n_cdr3_shared_TRB", 0) >= 5, True)

    multirow_mutants = [
        ("single negative MiXCR fraction", set_first_tool("mixcr", "-0.5")),
        ("single negative TRUST4 fraction", set_first_tool("trust4", "-0.5")),
        ("negative fraction in both tools", set_both_first("-0.5")),
        ("compensating negative TRUST4 fractions",
         set_tool_fractions("trust4", ["0.5", "-0.5", "0.5", "0.5", "0", "0"])),
        ("all TRUST4 fractions negative", set_tool_fractions("trust4", ["-0.5"] * 6)),
    ]
    for label, mutate in multirow_mutants:
        with tempfile.TemporaryDirectory() as td:
            d, proc_std = build_multirow(td)
            check(f"multirow {label}: standardize baseline ok", proc_std.returncode, 0)
            rewrite_unified_rows(d / f"{BARCODE}.unified.tsv", mutate)
            try:
                report_row = vb.verify_sample(str(d))
                vs_exc = None
            except Exception as exc:
                report_row = {}
                vs_exc = f"{type(exc).__name__}: {exc}"
            check(f"multirow {label}: verify_sample no exception", vs_exc, None)
            check(f"multirow {label}: verify_sample fails",
                  report_row.get("pass"), False)
            problems = report_row.get("consistency_problems", [])
            negative_problems = [p for p in problems if "negative clone_fraction" in p]
            check(f"multirow {label}: structured negative clone_fraction",
                  len(negative_problems) >= 1, True)
            if "both tools" in label:
                check(f"multirow {label}: both tools flagged",
                      len(negative_problems) >= 2, True)
            check(f"multirow {label}: conservation check preserved",
                  report_row.get("conservation_ok") is False
                  and "expected" in report_row.get("conservation_detail", ""), True)
            out_json = pathlib.Path(td) / "report.json"
            proc = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", str(pathlib.Path(td) / "results"),
                 "--json", str(out_json)],
                capture_output=True, text=True)
            check(f"multirow {label}: CLI exit 1", proc.returncode, 1)
            check(f"multirow {label}: CLI no traceback",
                  "Traceback" not in proc.stderr and "Traceback" not in proc.stdout, True)
            data = json.loads(out_json.read_text()) if out_json.exists() else []
            check(f"multirow {label}: JSON emitted", len(data), 1)
            if data:
                check(f"multirow {label}: JSON pass false",
                      data[0].get("pass"), False)
                check(f"multirow {label}: JSON negative problem",
                      any("negative clone_fraction" in p
                          for p in data[0].get("consistency_problems", [])), True)
                check(f"multirow {label}: JSON conservation failed",
                      data[0].get("conservation_ok") is False, True)
            proc_ok = subprocess.run(
                [sys.executable, "-I", str(SCRIPTS / "verify_batch.py"),
                 "--results", str(pathlib.Path(td) / "results"),
                 "--print-ok-count"],
                capture_output=True, text=True)
            check(f"multirow {label}: print-ok-count exit 0", proc_ok.returncode, 0)
            check(f"multirow {label}: print-ok-count no traceback",
                  "Traceback" not in proc_ok.stderr and "Traceback" not in proc_ok.stdout,
                  True)
            check(f"multirow {label}: print-ok-count outputs 0",
                  proc_ok.stdout.strip(), "0")

    # Round-4 mutation: restoring the negative-blind check_self_consistency
    # misses compensating 0.5/-0.5 fractions summing to 1.0; fixed code flags
    # the negative row before the sum check.
    with tempfile.TemporaryDirectory() as td:
        src = (SCRIPTS / "verify_batch.py").read_text()
        neg_block = '''        if frac_val < 0:
            problems.append(f"negative clone_fraction {frac!r}")
            continue
        if frac_val > 1:
            problems.append(f"clone_fraction out of range [0, 1] {frac!r}")
            continue
'''
        check("mutation: negative fraction block present", src.count(neg_block), 1)
        mut = load_verify_source(td, src.replace(neg_block, ""), "negative_blind")
        with tempfile.TemporaryDirectory() as sd:
            d, proc_std = build_multirow(sd)
            check("mutation negative-blind setup standardize ok", proc_std.returncode, 0)
            rewrite_unified_rows(
                d / f"{BARCODE}.unified.tsv",
                set_tool_fractions("trust4", ["0.5", "-0.5", "0.5", "0.5", "0", "0"]))
            actual = vb.read_unified(d / f"{BARCODE}.unified.tsv")
            mut_problems, _ = mut.check_self_consistency(
                actual, BARCODE, CANCER, str(d))
            fixed_problems, _ = vb.check_self_consistency(
                actual, BARCODE, CANCER, str(d))
            check("mutation: negative-blind sum check misses compensating negative",
                  mut_problems, [])
            check("mutation caught: fixed check flags compensating negative",
                  any("negative clone_fraction" in p for p in fixed_problems), True)

    # Round-4 mutation: restoring negative accumulation in fractions_by_aa and
    # unguarded math.log10 crashes cross_tool on negative fractions; fixed path
    # skips invalid values and reports a structured failure.
    with tempfile.TemporaryDirectory() as td:
        src = (SCRIPTS / "verify_batch.py").read_text()
        old_filter = "if not math.isfinite(frac):"
        new_filter = "if not math.isfinite(frac) or frac < 0 or frac > 1:"
        check("mutation: fraction filter block present", src.count(new_filter), 1)
        mutated = src.replace(new_filter, old_filter)
        start = mutated.index("def _safe_log_fraction(value):")
        end = mutated.index("\n\ndef cross_tool(", start)
        mutated = (mutated[:start]
                   + "def _safe_log_fraction(value):\n"
                   + "    return math.log10(value + 1e-12)"
                   + mutated[end:])
        mut = load_verify_source(td, mutated, "math_log10_crash")
        with tempfile.TemporaryDirectory() as sd:
            d, proc_std = build_multirow(sd)
            check("mutation log10 setup standardize ok", proc_std.returncode, 0)
            rewrite_unified_rows(
                d / f"{BARCODE}.unified.tsv",
                set_first_tool("trust4", "-0.5"))
            try:
                mut.verify_sample(str(d))
                raised = None
            except ValueError as exc:
                raised = type(exc).__name__
            check("mutation caught: restored math.log10 crashes verify_sample",
                  raised, "ValueError")
            fixed_report = vb.verify_sample(str(d))
            check("mutation: fixed verify_sample returns failing report",
                  fixed_report.get("pass"), False)
            check("mutation: fixed verify_sample reports negative fraction",
                  any("negative clone_fraction" in p
                      for p in fixed_report.get("consistency_problems", [])), True)

    # Round-3 mutation: restoring the unguarded float() in cross_tool.usage
    # crashes verify_sample on malformed unified read_count; the fixed path
    # returns a structured failing report.
    with tempfile.TemporaryDirectory() as td:
        src = (SCRIPTS / "verify_batch.py").read_text()
        start = src.index("    def usage(tool, chain=None):")
        end = src.index("\n\n    def fractions_by_aa(", start)
        mutated = src[:start] + OLD_USAGE.rstrip("\n") + src[end:]
        mut = load_verify_source(td, mutated, "float_crash")
        with tempfile.TemporaryDirectory() as sd:
            d = build(sd, airr=TRUST4_TEMPLATE + airr_row(consensus_count="5"),
                      cdr3=CDR3_HEADER, report=REPORT_HEADER)
            std_proc = run_standardize(d)
            check("mutation float setup: standardize ok", std_proc.returncode, 0)
            rewrite_unified_fields(d / f"{BARCODE}.unified.tsv",
                                   read_count="5\x00", clone_count="5\x00",
                                   clone_fraction="")
            try:
                mut.verify_sample(str(d))
                mut_raised = None
            except ValueError as exc:
                mut_raised = type(exc).__name__
            check("mutation caught: restored float() crashes verify_sample",
                  mut_raised, "ValueError")
            fixed_row = vb.verify_sample(str(d))
            check("mutation: fixed verify_sample returns failing report",
                  fixed_row.get("pass"), False)
            check("mutation: fixed verify_sample reports malformed count",
                  any("non-numeric read_count" in p
                      for p in fixed_row.get("consistency_problems", [])), True)

    # Mutation self-test: restoring the old AIRR-line-only loophole would let
    # the populated-native sample pass completeness; the new checks catch it.
    with tempfile.TemporaryDirectory() as td:
        d = build(td, cdr3=CDR3_HEADER, report=b"")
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

    # Source mutation: the pre-fix line-count-only helper accepts malformed
    # one-line AIRR tables as header-only and raises UnicodeDecodeError on
    # invalid UTF-8; the fixed helper fails closed structurally in every case.
    with tempfile.TemporaryDirectory() as td:
        mut = load_mutated_verify(td)
        for label, airr_bytes in (("blank", b"\n"),
                                  ("partial header", b"sequence_id\tlocus\n"),
                                  ("binary NUL", b"\x00\n")):
            with tempfile.TemporaryDirectory() as sd:
                d = build(sd, airr=airr_bytes)
                check(f"mutation: old line-count helper accepts {label} AIRR",
                      mut.check_completeness(str(d), BARCODE), [])
                check(f"mutation: fixed check rejects {label} AIRR",
                      vb.check_completeness(str(d), BARCODE) != [], True)
                if label in ("blank", "partial header"):
                    check(f"mutation: old line-count helper lets {label} sample pass",
                          mut.verify_sample(str(d)).get("pass"), True)
                    check(f"mutation: fixed path fails {label} sample",
                          vb.verify_sample(str(d)).get("pass"), False)
        with tempfile.TemporaryDirectory() as sd:
            d = build(sd, airr=b"\xff\xfe\n")
            try:
                mut.check_completeness(str(d), BARCODE)
                raised = None
            except UnicodeDecodeError as exc:
                raised = type(exc).__name__
            check("mutation caught: old text-mode helper raises UnicodeDecodeError",
                  raised, "UnicodeDecodeError")
            try:
                mut.verify_sample(str(d))
                vs_raised = None
            except UnicodeDecodeError as exc:
                vs_raised = type(exc).__name__
            check("mutation caught: old text-mode helper aborts verify_sample",
                  vs_raised, "UnicodeDecodeError")
            check("mutation: fixed helper returns structured invalid utf-8",
                  any("invalid utf-8" in m
                      for m in vb.check_completeness(str(d), BARCODE)), True)

    # Round-2 mutation: restoring the old header-only NUL scan leaves
    # completeness green for a populated-body NUL; the chunked whole-file scan
    # flags it in completeness, and conservation's strict parser also fails it.
    with tempfile.TemporaryDirectory() as td:
        mut = load_mutated_verify(td, HEADER_ONLY_NUL_INFO, "header_only_nul")
        row = airr_row(sequence="AC\x00GT", junction="", junction_aa="")
        with tempfile.TemporaryDirectory() as sd:
            d = build(sd, airr=TRUST4_TEMPLATE + row,
                      cdr3=CDR3_HEADER, report=REPORT_HEADER)
            mut_info = mut._trust4_airr_info(str(d), BARCODE)
            check("mutation: header-scan helper ignores body NUL",
                  (mut_info["status"], mut_info["problem"]), ("populated", None))
            check("mutation: header-scan helper accepts body NUL completeness",
                  mut.check_completeness(str(d), BARCODE), [])
            mut_report = mut.verify_sample(str(d))
            check("mutation: header-scan helper leaves completeness missing empty",
                  mut_report.get("missing"), [])
            check("mutation: strict parser still fails body NUL conservation",
                  mut_report.get("pass"), False)
            fixed_info = vb._trust4_airr_info(str(d), BARCODE)
            check("mutation: fixed helper reports body NUL",
                  (fixed_info["status"], fixed_info["problem"]),
                  ("invalid", nul_reason))
            check("mutation: fixed check rejects body NUL",
                  any(nul_reason in m
                      for m in vb.check_completeness(str(d), BARCODE)), True)
            check("mutation: fixed path fails body NUL sample",
                  vb.verify_sample(str(d)).get("pass"), False)

    with tempfile.TemporaryDirectory() as td:
        d = build(td)
        (d / f"{BARCODE}.trust4.done").unlink()
        missing = vb.check_completeness(str(d), BARCODE)
        check("missing trust4.done", any("trust4.done" in m for m in missing), True)

    print(f"{total - failures}/{total} cases pass")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
