#!/usr/bin/env python3
"""Self-test for scripts/standardize_clonotypes.py.

Covers the 2026-11-27 review fixes and 2026-12-22 fail-closed input validation:
  * per-sample MiXCR count_unit from the readinfo file (paired-end -> read_pair,
    single-end -> read) instead of a hardcoded read_pair;
  * atomic output write (no truncated table under an old sentinel);
  * safe_int strictly accepts finite non-negative integers and rejects
    inf/NaN/blank/text/negative/fractional counts and any raw control bytes
    (including leading/trailing newline/tab/vertical-tab before stripping);
  * binary/NUL bytes anywhere in MiXCR/AIRR/readinfo inputs are rejected with
    structured stderr + exit 2 and leave the previous unified table untouched;
  * malformed count fields in either tool are rejected the same way;
  * TRUST4 clone_count is normalized like read_count;
  * a source mutation restoring the old safe_int passthrough and no-op binary
    scan lets NUL/malformed counts reach unified.tsv, while fixed code rejects;
    a strip-order mutation re-accepting vertical-tab counts is caught too.

Run: python3 -I test/standardize_clonotypes_selftest.py
"""
import csv
import importlib.util
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import time

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "standardize_clonotypes.py"
_SPEC = importlib.util.spec_from_file_location("standardize_clonotypes", SCRIPT)
sc = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(sc)

BARCODE = "TCGA-AA-3870-01A-01R-1022-07"
CANCER = "COAD"

MIXCR_HEADER = ["chain", "allVHitsWithScore", "allJHitsWithScore",
                "allCHitsWithScore", "aaSeqCDR3", "nSeqCDR3", "readCount"]
TRUST4_HEADER = ["locus", "junction", "junction_aa", "consensus_count",
                 "v_call", "j_call", "c_call"]


def write_mixcr(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(MIXCR_HEADER)
        w.writerows(rows)


def write_airr(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(TRUST4_HEADER)
        w.writerows(rows)


def write_readinfo(path, layout, uuid="4aa404c5-683d-4275-8806-45568beda8ea"):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([uuid, 75, layout, 163])


def run_cli_raw(tmp, script=SCRIPT):
    out = os.path.join(tmp, "unified.tsv")
    mixcr = os.path.join(tmp, f"{BARCODE}.mixcr.clones.tsv")
    airr = os.path.join(tmp, "airr.tsv")
    r = subprocess.run([sys.executable, "-I", str(script),
                        "--mixcr", mixcr, "--trust4-airr", airr,
                        "--barcode", BARCODE, "--cancer", CANCER,
                        "--output", out],
                       capture_output=True, text=True)
    return r, out


def run_cli(tmp):
    r, out = run_cli_raw(tmp)
    if r.returncode != 0:
        raise AssertionError(f"script failed: {r.stdout}\n{r.stderr}")
    return out


def read_rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


TOTAL = 0


def check(failures, name, got, expected):
    global TOTAL
    TOTAL += 1
    status = "PASS" if got == expected else "FAIL"
    if got != expected:
        failures += 1
    print(f"{status}  {name}: expected {expected}, got {got}")
    return failures


def main():
    failures = 0

    # --- pure-function checks ---
    failures = check(failures, "safe_int float string", sc.safe_int("4472.0"), 4472)
    failures = check(failures, "safe_int zero", sc.safe_int("0"), 0)

    def raises_input_error(fn):
        try:
            fn()
            return False
        except sc.StandardizeInputError:
            return True

    for label, raw in (("inf", "inf"), ("NaN", "nan"), ("text", "abc"),
                       ("empty", ""), ("negative", "-5"), ("fractional", "1.5"),
                       ("NUL", "5\x00"), ("control", "5\x01"),
                       ("trailing newline", "5\n"), ("trailing tab", "5\t"),
                       ("vertical tabs", "\x0b5\x0b")):
        failures = check(failures, f"safe_int rejects {label}",
                         raises_input_error(lambda raw=raw: sc.safe_int(raw)), True)
    failures = check(failures, "PE -> read_pair",
                     sc.count_unit_for_layout("paired-end"), "read_pair")
    failures = check(failures, "SE -> read",
                     sc.count_unit_for_layout("single-end"), "read")
    with tempfile.TemporaryDirectory() as td:
        mixcr = os.path.join(td, f"{BARCODE}.mixcr.clones.tsv")
        readinfo = os.path.join(td, f"{BARCODE}.mixcr.readinfo.tsv")
        failures = check(failures, "missing readinfo -> unknown layout",
                         sc.read_layout(mixcr, BARCODE), "")
        with open(readinfo, "w") as f:
            f.write("u\t75\tNA\tNA\n")
        failures = check(failures, "NA readinfo -> unknown layout",
                         sc.read_layout(mixcr, BARCODE), "")
        with open(readinfo, "w") as f:
            f.write("u\t75\tSINGLE-END\t16\n")
        failures = check(failures, "single-end readinfo normalized",
                         sc.read_layout(mixcr, BARCODE), "single-end")
        with open(readinfo, "w") as f:
            f.write("u\t75\tweird\t16\n")
        failures = check(failures, "malformed layout -> unknown",
                         sc.read_layout(mixcr, BARCODE), "")
    rows = [
        {"tool": "mixcr", "chain": "TRB", "read_count": 3, "clone_fraction": ""},
        {"tool": "mixcr", "chain": "TRB", "read_count": 7, "clone_fraction": ""},
        {"tool": "mixcr", "chain": "IGH", "read_count": 5, "clone_fraction": ""},
    ]
    frac = sc.assign_chain_fractions(rows)
    sums = {}
    for r in frac:
        sums[r["chain"]] = sums.get(r["chain"], 0) + float(r["clone_fraction"])
    failures = check(failures, "TRB fraction sum", round(sums["TRB"], 6), 1.0)
    failures = check(failures, "IGH fraction sum", round(sums["IGH"], 6), 1.0)

    # --- end-to-end CLI: paired-end and single-end ---
    for layout, expected_unit in (("paired-end", "read_pair"),
                                  ("single-end", "read")):
        with tempfile.TemporaryDirectory() as td:
            mixcr = os.path.join(td, f"{BARCODE}.mixcr.clones.tsv")
            airr = os.path.join(td, "airr.tsv")
            readinfo = os.path.join(td, f"{BARCODE}.mixcr.readinfo.tsv")
            write_mixcr(mixcr, [
                ["TRB", "TRBV28(100)", "TRBJ1-1(100)", "TRBC1(100)",
                 "CASSLGQAYEQYF", "TGTGCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC", "10.0"],
                ["IGH", "IGHV1-2(100)", "IGHJ4(100)", "IGHM(100)",
                 "CARDW", "TGTGCGAGAGACTGG", "7.0"],
            ])
            write_airr(airr, [
                ["TRB", "TGTGCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC",
                 "CASSLGQAYEQYF", "4", "TRBV28", "TRBJ1-1", "TRBC1"],
                ["IGH", "TGTGCGAGAGACTGG", "CARDW", "3", "IGHV1-2", "IGHJ4", "IGHM"],
            ])
            write_readinfo(readinfo, layout)
            out_path = os.path.join(td, "unified.tsv")
            stale = out_path + ".tmp.999"
            with open(stale, "w") as f:
                f.write("stale")
            old = time.time() - 7200
            os.utime(stale, (old, old))
            out = run_cli(td)
            got = read_rows(out)
            units = {(r["tool"], r["count_unit"]) for r in got}
            failures = check(failures, f"{layout} units", units,
                             {("mixcr", expected_unit), ("trust4", "read")})
            failures = check(failures, f"{layout} rows", len(got), 4)
            leftovers = [x for x in os.listdir(td) if ".tmp." in x]
            failures = check(failures, f"{layout} no temp leftovers", leftovers, [])
            failures = check(failures, f"{layout} stale tmp removed",
                             os.path.exists(stale), False)

    # --- oversized MiXCR field ---
    # A clone assembled from many low-abundance reads packs every target
    # sequence into one field; it must not trip the csv module's field cap.
    with tempfile.TemporaryDirectory() as td:
        mixcr = os.path.join(td, f"{BARCODE}.mixcr.clones.tsv")
        airr = os.path.join(td, "airr.tsv")
        header = MIXCR_HEADER + ["targetSequences"]
        with open(mixcr, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerow(["TRB", "TRBV28(100)", "TRBJ1-1(100)", "TRBC1(100)",
                        "CASSLGQAYEQYF",
                        "TGTGCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC",
                        "10.0", "N" * 200_000])
        write_airr(airr, [])
        out = run_cli(td)
        failures = check(failures, "oversized field parsed",
                         len(read_rows(out)) > 0, True)

    # --- a field that STARTS with a double quote must not swallow the rows
    # after it (a quality string can begin with `"` = Phred 1) ---
    with tempfile.TemporaryDirectory() as td:
        mixcr = os.path.join(td, f"{BARCODE}.mixcr.clones.tsv")
        airr = os.path.join(td, "airr.tsv")
        header = MIXCR_HEADER + ["targetQualities"]
        row1 = ["TRB", "TRBV28(100)", "TRBJ1-1(100)", "TRBC1(100)",
                "CASSLGQAYEQYF", "TGTGCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC",
                "10.0"]
        row2 = ["IGH", "IGHV1-2(100)", "IGHJ4(100)", "IGHM(100)",
                "CARDW", "TGTGCGAGAGACTGG", "7.0"]
        # written by hand: MiXCR emits plain TSV, so the quote stays literal
        with open(mixcr, "w", newline="") as f:
            f.write("\t".join(header) + "\n")
            f.write("\t".join(row1 + ['"#NNNNJJJJ']) + "\n")
            f.write("\t".join(row2 + ["IIIII[[[["]) + "\n")
        write_airr(airr, [])
        out = run_cli(td)
        got = {r["chain"]: r for r in read_rows(out) if r["tool"] == "mixcr"}
        failures = check(failures, "quote-led field keeps both rows",
                         sorted(got), ["IGH", "TRB"])
        failures = check(failures, "quote-led field keeps row values",
                         (got["TRB"]["cdr3_aa"], got["IGH"]["cdr3_aa"]),
                         ("CASSLGQAYEQYF", "CARDW"))

    # --- fail-closed input validation (2026-12-22 round-3 review) ---
    base_mixcr = ["TRB", "TRBV28(100)", "TRBJ1-1(100)", "TRBC1(100)",
                  "CASSLGQAYEQYF", "TGTGCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC",
                  "10.0"]
    base_airr = ["TRB", "TGTGCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC",
                 "CASSLGQAYEQYF", "4", "TRBV28", "TRBJ1-1", "TRBC1"]

    def write_valid_inputs(td, airr_row=None, mixcr_row=None, layout="paired-end"):
        mixcr = os.path.join(td, f"{BARCODE}.mixcr.clones.tsv")
        airr = os.path.join(td, "airr.tsv")
        write_mixcr(mixcr, [mixcr_row if mixcr_row is not None else base_mixcr])
        write_airr(airr, [airr_row if airr_row is not None else base_airr])
        if layout is not None:
            write_readinfo(os.path.join(td, f"{BARCODE}.mixcr.readinfo.tsv"), layout)
        return mixcr, airr

    def replace_bytes(path, old, new):
        with open(path, "rb") as f:
            data = f.read()
        if old not in data:
            raise AssertionError(f"{old!r} not found in {path}")
        with open(path, "wb") as f:
            f.write(data.replace(old, new, 1))

    def check_rejected(label, mutate, expect_msg):
        nonlocal failures
        with tempfile.TemporaryDirectory() as td:
            mixcr, airr = write_valid_inputs(td)
            mutate(td, mixcr, airr)
            out = os.path.join(td, "unified.tsv")
            with open(out, "w") as f:
                f.write("OLD\n")
            r, _ = run_cli_raw(td)
            msgs = expect_msg if isinstance(expect_msg, tuple) else (expect_msg,)
            got = (r.returncode, all(m in r.stderr for m in msgs),
                   "Traceback" not in r.stderr, open(out).read())
            failures = check(failures, label, got, (2, True, True, "OLD\n"))

    airr_nul_fields = [
        ("AIRR header locus", b"locus", b"loc\x00us"),
        ("AIRR locus", b"TRB\t", b"TR\x00B\t"),
        ("AIRR junction", b"TGTGCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC",
         b"TGT\x00GCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC"),
        ("AIRR junction_aa", b"CASSLGQAYEQYF", b"CASSL\x00GQAYEQYF"),
        ("AIRR consensus_count", b"\t4\t", b"\t4\x00\t"),
        ("AIRR v_call", b"TRBV28", b"TRB\x00V28"),
        ("AIRR j_call", b"TRBJ1-1", b"TRBJ1\x00-1"),
        ("AIRR c_call", b"TRBC1", b"TRBC\x001"),
    ]
    for label, old, new in airr_nul_fields:
        check_rejected(
            f"NUL in {label} rejected",
            lambda td, mixcr, airr, old=old, new=new: replace_bytes(airr, old, new),
            "binary/NUL content")

    mixcr_nul_fields = [
        ("MiXCR chain", b"TRB\t", b"TR\x00B\t"),
        ("MiXCR allVHitsWithScore", b"TRBV28(100)", b"TRB\x00V28(100)"),
        ("MiXCR allJHitsWithScore", b"TRBJ1-1(100)", b"TRBJ1\x00-1(100)"),
        ("MiXCR allCHitsWithScore", b"TRBC1(100)", b"TRBC\x001(100)"),
        ("MiXCR aaSeqCDR3", b"CASSLGQAYEQYF", b"CASSL\x00GQAYEQYF"),
        ("MiXCR nSeqCDR3", b"TGTGCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC",
         b"TGT\x00GCCAGCAGCTTGGGACAGGCCTACGAGCAGTACTTC"),
        ("MiXCR readCount", b"\t10.0\n", b"\t10.0\x00\n"),
    ]
    for label, old, new in mixcr_nul_fields:
        check_rejected(
            f"NUL in {label} rejected",
            lambda td, mixcr, airr, old=old, new=new: replace_bytes(mixcr, old, new),
            "binary/NUL content")

    check_rejected(
        "NUL in MiXCR readinfo rejected",
        lambda td, mixcr, airr: replace_bytes(
            os.path.join(td, f"{BARCODE}.mixcr.readinfo.tsv"),
            b"paired-end", b"paired\x00-end"),
        "binary/NUL content in MiXCR readinfo input")

    malformed_counts = (
        ("empty", "", "empty value"),
        ("NA", "NA", "not numeric"),
        ("text", "abc", "not numeric"),
        ("inf", "inf", "non-finite"),
        ("nan", "nan", "non-finite"),
        ("negative", "-5", "not a non-negative integer"),
        ("fractional", "1.5", "not a non-negative integer"),
    )
    for label, value, detail in malformed_counts:
        def mutate_airr(td, mixcr, airr, value=value):
            write_airr(airr, [base_airr[:3] + [value] + base_airr[4:]])
        check_rejected(
            f"malformed AIRR consensus_count ({label}) rejected",
            mutate_airr, ("invalid TRUST4 consensus_count", detail))
        def mutate_mixcr(td, mixcr, airr, value=value):
            write_mixcr(mixcr, [base_mixcr[:6] + [value]])
        check_rejected(
            f"malformed MiXCR readCount ({label}) rejected",
            mutate_mixcr, ("invalid MiXCR readCount/cloneCount", detail))

    def make_mutated_standardize(td):
        src = SCRIPT.read_text()
        old_safe = '''def safe_int(x, field="count", context=""):
    try:
        f = float(x)
        return int(f) if f == int(f) else f
    except (TypeError, ValueError, OverflowError):
        return x'''
        old_bin = '''def _reject_binary_input(path, label):
    return None'''
        mutated, n1 = re.subn(
            r'def safe_int\(x, field="count", context=""\):.*?(?=\n\ndef assign_chain_fractions)',
            lambda _m: old_safe, src, count=1, flags=re.S)
        mutated, n2 = re.subn(
            r'def _reject_binary_input\(path, label\):.*?(?=\n\ndef )',
            lambda _m: old_bin, mutated, count=1, flags=re.S)
        if (n1, n2) != (1, 1):
            raise AssertionError(f"mutation regex failed: {n1}, {n2}")
        path = pathlib.Path(td) / "standardize_clonotypes_mutated.py"
        path.write_text(mutated)
        return path

    with tempfile.TemporaryDirectory() as mtd:
        mutated_script = make_mutated_standardize(mtd)
        for label, value in (("consensus_count NUL", "5\x00"),
                             ("malformed consensus_count", "abc")):
            with tempfile.TemporaryDirectory() as td:
                mixcr, airr = write_valid_inputs(
                    td, airr_row=base_airr[:3] + [value] + base_airr[4:])
                out = os.path.join(td, "unified.tsv")
                r_mut, _ = run_cli_raw(td, script=mutated_script)
                rows = read_rows(out) if os.path.exists(out) else []
                got = (r_mut.returncode,
                       [row["read_count"] for row in rows],
                       "Traceback" not in r_mut.stderr)
                failures = check(
                    failures, f"mutation: old safe_int/binary scan emits {label}",
                    got, (0, ["10", value], True))
                failures = check(
                    failures, f"mutation caught: fixed CLI rejects {label}",
                    run_cli_raw(td)[0].returncode, 2)

    def make_strip_order_mutant(td):
        src = SCRIPT.read_text()
        fixed_order = '''    if any(ord(ch) < 32 or ord(ch) == 127 for ch in x):
        raise StandardizeInputError(
            f"invalid {field}{where}: control byte in {x!r}")
    text = x.strip()
    if not text:
        raise StandardizeInputError(f"invalid {field}{where}: empty value")'''
        old_order = '''    text = x.strip()
    if not text:
        raise StandardizeInputError(f"invalid {field}{where}: empty value")
    if any(ord(ch) < 32 or ord(ch) == 127 for ch in text):
        raise StandardizeInputError(
            f"invalid {field}{where}: control byte in {x!r}")'''
        if src.count(fixed_order) != 1:
            raise AssertionError("fixed control-check order block not found once")
        path = pathlib.Path(td) / "standardize_clonotypes_strip_order.py"
        path.write_text(src.replace(fixed_order, old_order))
        return path

    with tempfile.TemporaryDirectory() as mtd:
        strip_mutant = make_strip_order_mutant(mtd)
        with tempfile.TemporaryDirectory() as td:
            write_valid_inputs(td, airr_row=base_airr[:3] + ["5\x0b"] + base_airr[4:])
            out = os.path.join(td, "unified.tsv")
            r_mut, _ = run_cli_raw(td, script=strip_mutant)
            rows = read_rows(out) if os.path.exists(out) else []
            failures = check(
                failures, "mutation: strip-order safe_int accepts vertical-tab count",
                (r_mut.returncode, [row["read_count"] for row in rows]),
                (0, ["10", "5"]))
        with tempfile.TemporaryDirectory() as td:
            write_valid_inputs(td, airr_row=base_airr[:3] + ["5\x0b"] + base_airr[4:])
            failures = check(
                failures, "mutation caught: fixed CLI rejects vertical-tab count",
                run_cli_raw(td)[0].returncode, 2)

    total = TOTAL
    print(f"{total - failures}/{total} cases pass")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
