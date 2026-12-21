#!/usr/bin/env python3
"""verify_batch.py — independent verification of completed per-sample outputs.

Checks every sample that has a `*.unified.tsv`:

  A. completeness   all declared outputs + completion sentinels + cleanup marker
  B. provenance     what the mixcr sentinel says (current / pre-cutover / legacy / unknown)
  C. conservation   the unified table must reproduce EXACTLY the rows the
                    production parser derives from the two source files, as a
                    multiset (no lost/duplicated/altered rows). Reuses the
                    production parsers so the check tests the pipeline, not a
                    re-implementation of it.
  D. self-consistency  clone_fraction sums to 1 per (tool, chain); chain
                    agrees with the V-gene prefix; barcodes match the path;
                    counts are non-negative integers; clone_count == read_count
                    for MiXCR (by design).
  E. cross-tool     Jaccard (top-100 UNIQUE productive CDR3 aa, dedupe-first),
                    Spearman (V-gene usage) and Pearson on log clone_fraction
                    of shared CDR3s, all per chain. Reported, not gated — the
                    expected range is biological, not fixed. Read counts are
                    never compared across tools (pair vs read; locus-dependent
                    ratio).

Exit status: 0 if every sample passes A-D, 1 otherwise.
Stdlib only.

Usage:
  python3 scripts/verify_batch.py --results shards/shard1/results [...]
  python3 scripts/verify_batch.py --results shards/shard*/results --json out.json
"""
import argparse
import csv
import glob
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import standardize_clonotypes as sc  # noqa: E402  (production parser, reused on purpose)
import repertoire_sets as rs  # noqa: E402  (shared dedupe-first top-N)
import sample_metrics as sm  # noqa: E402  (shared sentinel-generation classification)

COLUMNS = sc.COLUMNS

# Below this many distinct CDR3 amino acids in a chain, a Jaccard index between
# two tools is dominated by the size of the universe rather than by agreement:
# two random subsets of sizes a/b drawn from U share ~U*(a/U)*(b/U) sequences.
# TCGA-13-0886's TRB had U=53 with sets of 37 and 48, giving a chance J of 0.65
# against an observed 0.60 — i.e. the "agreement" was below chance. Chains
# under this threshold are reported as degenerate, not as evidence.
MIN_UNIVERSE_FOR_JACCARD = 500

RULES = {
    "mixcr": ("{b}.mixcr.clones.tsv", "{b}.mixcr.qc.json", "{b}.mixcr.done"),
    "trust4": ("{b}.trust4_cdr3.out", "{b}.trust4_report.tsv",
               "{b}.trust4_airr.tsv", "{b}.trust4.done"),
    "standardize": ("{b}.unified.tsv", "{b}.unified.done"),
    "cleanup": ("{b}.tmp_cleaned",),
}


class UnifiedTableError(ValueError):
    """Structured failure loading unified.tsv (UTF-8, CSV or OS error)."""


def read_unified(path):
    """Read a unified table, normalising the post-2026-11-18 `count_unit` column.

    Tables written before the count_unit column existed are still valid — the
    unit is a property of the tool, not of the row — so infer it rather than
    reporting 8,000 "missing" rows for a sample that is simply older. This keeps
    old and new output comparable during the schema transition.

    Decode/CSV/OS failures are wrapped in UnifiedTableError so verify_sample()
    can emit a structured failing report instead of an uncaught traceback.
    """
    try:
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    except UnicodeDecodeError as exc:
        raise UnifiedTableError(f"invalid utf-8: {exc}") from exc
    except csv.Error as exc:
        raise UnifiedTableError(f"malformed TSV: {exc}") from exc
    except OSError as exc:
        raise UnifiedTableError(f"unreadable: {exc}") from exc
    for r in rows:
        if not r.get("count_unit"):
            r["count_unit"] = {"mixcr": "read_pair", "trust4": "read"}.get(r.get("tool", ""), "")
    return rows


def as_tuple(row):
    return tuple(str(row.get(c, "")) for c in COLUMNS)


TRUST4_NATIVE_FILES = ("trust4_cdr3.out", "trust4_report.tsv")

# Canonical TRUST4 AIRR header contract: the 24 columns emitted by TRUST4
# v1.1.5 (pixi.toml pin) and shipped in scripts/templates/trust4_airr_header.tsv,
# which the trust4 rule copies byte-for-byte as its zero-clone stub. The
# standardizer addresses columns by name, so a blank, partial, reordered,
# duplicated or extra-column header can silently mis-associate fields; this repo
# sanctions no superset, so the header must match exactly, in order. Keeping
# the tuple here (rather than reading the template at runtime) makes
# verify_batch.py self-contained and fail-closed even when run from a copied
# scripts/ directory; test/verify_batch_zero_clone_selftest.py asserts it stays
# in sync with the template.
TRUST4_AIRR_COLUMNS = (
    "sequence_id", "sequence", "rev_comp", "productive", "locus",
    "v_call", "d_call", "j_call", "c_call", "sequence_alignment",
    "germline_alignment", "cdr1", "cdr2", "junction", "junction_aa",
    "v_cigar", "d_cigar", "j_cigar", "c_cigar", "v_identity",
    "j_identity", "cell_id", "complete_vdj", "consensus_count",
)


def _airr_header_problem(header):
    """Return None for the canonical Trust4 AIRR header, else a structured reason."""
    columns = header.split("\t")
    if tuple(columns) == TRUST4_AIRR_COLUMNS:
        return None
    expected_n = len(TRUST4_AIRR_COLUMNS)
    if not header.strip():
        return "invalid AIRR header: blank or whitespace-only header line"
    if len(columns) == 1:
        return (f"invalid AIRR header: expected {expected_n} canonical columns, "
                f"got 1 column {columns[0]!r}")
    duplicates = sorted({c for c in columns if columns.count(c) > 1})
    if duplicates:
        return f"invalid AIRR header: duplicate column(s) {duplicates!r}"
    missing = [c for c in TRUST4_AIRR_COLUMNS if c not in columns]
    extra = [c for c in columns if c not in TRUST4_AIRR_COLUMNS]
    if missing or extra:
        return (f"invalid AIRR header: {len(columns)} columns vs {expected_n} "
                f"canonical; missing={missing!r}; unexpected={extra!r}")
    for index, (got, want) in enumerate(zip(columns, TRUST4_AIRR_COLUMNS), 1):
        if got != want:
            return (f"invalid AIRR header: column {index} is {got!r}, "
                    f"expected {want!r} (canonical order)")
    return f"invalid AIRR header: does not match the canonical {expected_n}-column header"


_AIRR_SCAN_CHUNK = 64 * 1024
_AIRR_HEADER_MAX_BYTES = 4096  # canonical header is 235 bytes


def _trust4_airr_info(sample_dir, barcode):
    """Strictly inspect the TRUST4 AIRR table in bounded-memory chunk reads.

    Scans the WHOLE file for NUL bytes: check_tsv_integrity decodes NUL as
    valid UTF-8 and only checks column counts, and the QUOTE_NONE AIRR parser
    accepts NUL inside fields, so a NUL in a populated body field would
    otherwise pass completeness, conservation and verify_sample. Only the
    (capped) first line and whether a second line exists are retained.

    Returns {"status", "problem", "header_only"}:
      missing      file absent / broken symlink (problem None)
      invalid      unreadable, binary/NUL anywhere, invalid UTF-8 in the
                   header, empty, truncated, oversized header, or a header
                   that is not the exact canonical 24-column header (problem
                   is a structured reason)
      header_only  canonical header as the only line, ending in LF
      populated    canonical header followed by at least one more line

    Header UTF-8 is decoded strictly here; a populated body is fully decoded
    later by check_tsv_integrity/parse_trust4_airr, whose decode errors are
    reported structurally instead of escaping as tracebacks.
    """
    airr = os.path.join(sample_dir, f"{barcode}.trust4_airr.tsv")
    first_line = bytearray()
    first_complete = False
    has_second_line = False
    total = 0
    try:
        with open(airr, "rb") as f:
            while True:
                chunk = f.read(_AIRR_SCAN_CHUNK)
                if not chunk:
                    break
                if b"\x00" in chunk:
                    return {"status": "invalid",
                            "problem": "binary/NUL content in AIRR table",
                            "header_only": False}
                total += len(chunk)
                if first_complete:
                    has_second_line = True
                    continue
                newline = chunk.find(b"\n")
                if newline == -1:
                    if len(first_line) + len(chunk) > _AIRR_HEADER_MAX_BYTES:
                        return {"status": "invalid",
                                "problem": (f"invalid AIRR header: header line "
                                            f"longer than {_AIRR_HEADER_MAX_BYTES} bytes"),
                                "header_only": False}
                    first_line.extend(chunk)
                    continue
                line_end = newline + 1
                if len(first_line) + line_end > _AIRR_HEADER_MAX_BYTES:
                    return {"status": "invalid",
                            "problem": (f"invalid AIRR header: header line "
                                        f"longer than {_AIRR_HEADER_MAX_BYTES} bytes"),
                            "header_only": False}
                first_line.extend(chunk[:line_end])
                first_complete = True
                if line_end < len(chunk):
                    has_second_line = True
    except FileNotFoundError:
        return {"status": "missing", "problem": None, "header_only": False}
    except OSError as exc:
        return {"status": "invalid", "problem": f"unreadable: {exc}",
                "header_only": False}
    if total == 0:
        return {"status": "invalid", "problem": "empty file",
                "header_only": False}
    try:
        first = bytes(first_line).decode("utf-8")
    except UnicodeDecodeError as exc:
        return {"status": "invalid", "problem": f"invalid utf-8: {exc}",
                "header_only": False}
    header = first[:-1] if first_complete else first
    problem = _airr_header_problem(header)
    if problem is not None:
        return {"status": "invalid", "problem": problem, "header_only": False}
    if not first_complete:
        return {"status": "invalid",
                "problem": "truncated: no trailing newline",
                "header_only": False}
    if not has_second_line:
        return {"status": "header_only", "problem": None, "header_only": True}
    return {"status": "populated", "problem": None, "header_only": False}


def _trust4_airr_header_only(sample_dir, barcode):
    """True only for a genuine canonical-header-only TRUST4 AIRR table."""
    return _trust4_airr_info(sample_dir, barcode)["header_only"]


def _trust4_zero_clone_native_problems(sample_dir, barcode):
    """Fail-closed native-file checks for a header-only AIRR table.

    The zero-clone contract (shard.oxoflow) is a header-only AIRR table plus
    BOTH native files truly empty. A header-only AIRR table with a populated
    or missing native file is a truncated/inconsistent write, and checking
    only the AIRR line count let it pass completeness and conservation (which
    rebuild expected rows from AIRR alone). Returns {filename: message} for
    every offending native file; empty dict when the AIRR table is not
    header-only or the zero-clone contract holds.
    """
    if not _trust4_airr_header_only(sample_dir, barcode):
        return {}
    problems = {}
    for filename in TRUST4_NATIVE_FILES:
        path = os.path.join(sample_dir, f"{barcode}.{filename}")
        if not os.path.isfile(path):
            problems[filename] = "missing native file with header-only AIRR table"
        elif os.path.getsize(path) != 0:
            problems[filename] = "non-empty native file with header-only AIRR table"
    return problems


def _trust4_zero_clone(sample_dir, barcode):
    """True when TRUST4 legitimately assembled zero clonotypes.

    TRUST4 writes no native output in that case, so the trust4 rule records
    the state as a truly EMPTY cdr3.out/report.tsv plus a header-only AIRR
    table (shard.oxoflow). Empty is legitimate only in exactly that
    combination: an empty native file beside a populated AIRR table is a
    truncated write, and a populated native file beside a header-only AIRR
    table is a zero-clone contract violation; both must fail. Without this,
    one zero-clone sample would keep verify_batch below EXPECTED forever and
    the driver could never finish cleanly.
    """
    return (_trust4_airr_header_only(sample_dir, barcode)
            and not _trust4_zero_clone_native_problems(sample_dir, barcode))


def check_completeness(sample_dir, barcode):
    """Every declared output must exist AND be structurally complete.

    Existence alone is not enough (review H8): a job killed mid-write leaves a
    truncated TSV that still "exists", and the engine's skip test plus the
    driver's counting both trusted existence.
    """
    import check_tsv_integrity as cti
    missing = []
    airr_info = _trust4_airr_info(sample_dir, barcode)
    zero_native_problems = (
        _trust4_zero_clone_native_problems(sample_dir, barcode)
        if airr_info["header_only"] else {})
    airr_name = f"{barcode}.trust4_airr.tsv"
    native_names = {f"{barcode}.{name}" for name in TRUST4_NATIVE_FILES}
    for rule, patterns in RULES.items():
        for p in patterns:
            rel = p.format(b=barcode)
            path = os.path.join(sample_dir, rel)
            base = os.path.basename(path)
            if rule == "trust4" and base == airr_name:
                if airr_info["problem"] is not None:
                    # Blank/partial/duplicate/extra/reordered/NUL/invalid-UTF-8
                    # AIRR headers pass check_tsv_integrity's column-count-only
                    # test, so report the genuine header/encoding failure here.
                    missing.append(f"{rule}:{rel} ({airr_info['problem']})")
                    continue
                if not os.path.isfile(path):
                    missing.append(f"{rule}:{rel}")
                    continue
            if not os.path.isfile(path):
                if rule == "trust4" and base in native_names:
                    native = base[len(barcode) + 1:]
                    if native in zero_native_problems:
                        # Header-only AIRR beside a missing native file: report
                        # the explicit zero-clone contract violation instead of
                        # the generic short-circuit that hid it (defect 3).
                        missing.append(
                            f"{rule}:{rel} ({zero_native_problems[native]})")
                        continue
                missing.append(f"{rule}:{rel}")
                continue
            if path.endswith((".tsv", ".out", ".fa", ".json")):
                if path.endswith(".json"):
                    try:
                        with open(path) as f:
                            json.load(f)
                    except (OSError, json.JSONDecodeError):
                        missing.append(f"{rule}:{rel} (invalid json)")
                    continue
                if rule == "trust4" and base in native_names:
                    native = base[len(barcode) + 1:]
                    if native in zero_native_problems:
                        # Header-only AIRR + populated native: report the
                        # contract violation (and any structural detail for a
                        # populated file) instead of accepting cti alone.
                        missing.append(
                            f"{rule}:{rel} ({zero_native_problems[native]})")
                        if os.path.getsize(path) > 0:
                            ok, detail = cti.check(path)
                            if not ok:
                                missing.append(f"{rule}:{rel} ({detail})")
                        continue
                if (os.path.getsize(path) == 0
                        and base.endswith(("_cdr3.out", "_report.tsv"))
                        and airr_info["header_only"]
                        and _trust4_zero_clone(sample_dir, barcode)):
                    continue
                ok, detail = cti.check(path)
                if not ok:
                    missing.append(f"{rule}:{rel} ({detail})")
    return missing


def provenance(sample_dir, barcode):
    """Classify the MiXCR sentinel exactly like sample_metrics.generation_of().

    Returns current / pre-cutover / legacy / unknown.  A pre-cutover sentinel
    starts with ``backfilled``; a current one starts with ``mixcr-v2``; older
    cluster sentinels (e.g. ``date -Is ok``) are legacy; an absent sentinel is
    unknown.  Keeping this in sync with sample_metrics avoids labelling a
    legacy genomic+chimeric or pre-C1 table as current in verification reports.
    """
    path = os.path.join(sample_dir, f"{barcode}.mixcr.done")
    try:
        with open(path) as f:
            text = f.read()
    except OSError:
        return "unknown", ""
    stripped = text.strip()
    kind = sm.classify_generation(stripped)
    return kind, stripped.splitlines()[0] if stripped else ""


def check_conservation(sample_dir, barcode, cancer, actual):
    """Rebuild the expected rows from the sources with the production parser."""
    airr_info = _trust4_airr_info(sample_dir, barcode)
    if airr_info["problem"] is not None:
        return False, f"trust4 AIRR invalid ({airr_info['problem']})"
    if airr_info["status"] == "missing":
        return False, "trust4 AIRR missing"
    zero_problems = (
        _trust4_zero_clone_native_problems(sample_dir, barcode)
        if airr_info["header_only"] else {})
    if zero_problems:
        details = ", ".join(
            f"{name}: {message}" for name, message in sorted(zero_problems.items())
        )
        return False, f"trust4 zero-clone contract violation ({details})"
    mixcr_path = os.path.join(sample_dir, f"{barcode}.mixcr.clones.tsv")
    airr_path = os.path.join(sample_dir, f"{barcode}.trust4_airr.tsv")
    # Use the SAME per-sample count_unit as standardize: MiXCR counts pairs on
    # paired-end and reads on single-end. Assuming read_pair here made every
    # single-end sample fail conservation (2026-11-28 audit H1).
    try:
        layout = sc.read_layout(mixcr_path, barcode)
        mixcr_rows = sc.parse_mixcr(mixcr_path, barcode, cancer,
                                    sc.count_unit_for_layout(layout))
    except sc.StandardizeInputError as exc:
        return False, f"invalid MiXCR input: {exc}"
    except UnicodeDecodeError as exc:
        return False, f"invalid utf-8 in MiXCR input: {exc}"
    except (OSError, csv.Error) as exc:
        return False, f"unreadable MiXCR input: {exc}"
    try:
        trust4_rows = sc.parse_trust4_airr(airr_path, barcode, cancer)
    except sc.StandardizeInputError as exc:
        return False, f"invalid TRUST4 AIRR: {exc}"
    except UnicodeDecodeError as exc:
        return False, f"invalid utf-8 in TRUST4 AIRR: {exc}"
    except (OSError, csv.Error) as exc:
        return False, f"unreadable TRUST4 AIRR: {exc}"
    rows = mixcr_rows + trust4_rows
    expected = [as_tuple(r) for r in sc.assign_chain_fractions(rows)]
    got = [as_tuple(r) for r in actual]
    if sorted(expected) == sorted(got):
        return True, ""
    exp_counts = {}
    for t in expected:
        exp_counts[t] = exp_counts.get(t, 0) + 1
    got_counts = {}
    for t in got:
        got_counts[t] = got_counts.get(t, 0) + 1
    only_exp = sum(max(exp_counts.get(t, 0) - got_counts.get(t, 0), 0) for t in exp_counts)
    only_got = sum(max(got_counts.get(t, 0) - exp_counts.get(t, 0), 0) for t in got_counts)
    return False, f"expected {len(expected)} rows, got {len(got)}; missing={only_exp} extra={only_got}"


def check_self_consistency(actual, barcode, cancer, sample_dir):
    problems = []
    ambiguous_rows = 0
    sums = {}
    for r in actual:
        rc = r.get("read_count", "")
        try:
            val = float(rc)
        except (TypeError, ValueError):
            problems.append(f"non-numeric read_count {rc!r}")
            continue
        if not math.isfinite(val):
            problems.append(f"non-finite read_count {rc!r}")
            continue
        if val < 0:
            problems.append(f"negative read_count {rc}")
        frac = r.get("clone_fraction", "")
        if frac == "" :
            if val > 0:
                problems.append("empty clone_fraction on a positive count")
            continue
        try:
            frac_val = float(frac)
        except (TypeError, ValueError):
            problems.append(f"non-numeric clone_fraction {frac!r}")
            continue
        if not math.isfinite(frac_val):
            problems.append(f"non-finite clone_fraction {frac!r}")
            continue
        if frac_val < 0:
            problems.append(f"negative clone_fraction {frac!r}")
            continue
        if frac_val > 1:
            problems.append(f"clone_fraction out of range [0, 1] {frac!r}")
            continue
        key = (r.get("tool", ""), r.get("chain", ""))
        sums[key] = sums.get(key, 0.0) + frac_val
        if r.get("tool") == "mixcr" and str(rc) != str(r.get("clone_count", "")):
            problems.append("mixcr clone_count != read_count")
        v = r.get("v_gene", "")
        if v:
            inferred = sc.infer_chain(v, r.get("j_gene", ""))
            # Only a different RECEPTOR SYSTEM is a defect. Within the TCR,
            # cross-locus rearrangements are real biology — TRDV1 rearranges
            # to TRAJ segments and TRUST4 reports locus=TRA for those; the
            # standardizer intentionally prefers the tool's own locus.
            system = {"TRA": "TCR", "TRB": "TCR", "TRG": "TCR", "TRD": "TCR",
                      "IGH": "BCR", "IGK": "BCR", "IGL": "BCR"}
            # `ambiguous` means the clone was exported with an EMPTY chain
            # suffix, i.e. MiXCR could not put it in any single locus — the M2
            # rule deliberately avoids filing such a clone under whatever chain
            # its V gene suggests. A real example (TCGA-VQ-AA6F, 2026-11-19):
            # V=TRBV21-1 with J=IGHJ4 and C=IGHG1, a TCR/Ig trans-rearrangement.
            # There is no chain claim, so there is nothing to disagree with;
            # count them instead of failing, and keep them visible.
            if r.get("chain") == "ambiguous":
                ambiguous_rows += 1
            elif (inferred and r.get("chain")
                    and system.get(inferred) != system.get(r.get("chain"))):
                problems.append(
                    f"chain {r.get('chain')} disagrees with V gene {v}")
        if r.get("barcode_28", "") != barcode:
            problems.append(f"barcode_28 {r.get('barcode_28', '')} != {barcode}")
        if r.get("barcode_12", "") != "-".join(barcode.split("-")[:3]):
            problems.append("barcode_12 mismatch")
        if r.get("cancer_type", "") != cancer:
            problems.append(f"cancer_type {r.get('cancer_type', '')} != {cancer}")
    for key, total in sums.items():
        if not (0.999 <= total <= 1.001):
            problems.append(f"fraction sum {total:.6f} for {key}")
    # the MiXCR QC report must parse and report a positive library size
    qc_path = os.path.join(sample_dir, f"{barcode}.mixcr.qc.json")
    try:
        with open(qc_path) as f:
            qc = json.load(f)
        # a zero-clonotype sample legitimately gets a placeholder `[]` (the
        # mixcr rule writes one when MiXCR exported no qc.json) — that is a
        # valid provenance marker, not a defect
        if isinstance(qc, dict):
            if not (qc.get("inputFiles") or qc.get("qc") or qc):
                problems.append("qc.json is empty")
        elif not isinstance(qc, list):
            problems.append(f"qc.json has unexpected type {type(qc).__name__}")
    except (OSError, json.JSONDecodeError) as exc:
        problems.append(f"qc.json unreadable: {exc}")
    return problems, ambiguous_rows


def rank(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return float("nan")
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return num / (dx * dy) if dx and dy else float("nan")


def is_productive_cdr3(row):
    """Complete, in-frame CDR3aa (shared with compare_tools/sample_metrics).

    Cross-tool agreement must not be computed on frameshift (`_`) or stop (`*`)
    rows: they are mis-assembled tails whose abundance depends on the tool's
    error correction, not on the repertoire. The 2026-11-27 review found the
    top-100 Jaccard and the count correlation were including them.
    """
    return rs.is_productive_cdr3(row)


def _safe_log_fraction(value):
    """Return log10(value + 1e-12), or None for negative/non-finite values.

    clone_fraction is a non-negative per-chain share; an invalid value must
    never reach math.log10 (which raises ValueError and would abort
    verify_batch before the JSON report is written).
    """
    if not math.isfinite(value) or value < 0:
        return None
    arg = value + 1e-12
    if not math.isfinite(arg) or arg <= 0:
        return None
    return math.log10(arg)


def cross_tool(actual):
    """Cross-tool agreement, computed PER CHAIN (review M4).

    Pooling chains mixes two receptor systems: Ig reads usually outnumber TCR
    reads 100:1, so a pooled V-gene Spearman is really an Ig measurement.
    Jaccard is inherently depth-sensitive (VDJtools), so treat it as
    descriptive, not a pass/fail gate.

    Agreement is measured on productive clones: Jaccard of the top-100 UNIQUE
    CDR3aa (dedupe-first by best read count),
    and Pearson of log clone_fraction (a dimensionless, per-chain-normalized
    quantity). Read counts are NOT compared across tools — MiXCR counts pairs
    and TRUST4 counts reads, and the ratio is locus-dependent.
    """
    out = {}
    by_tool = {"mixcr": [], "trust4": []}
    for r in actual:
        by_tool.setdefault(r.get("tool", ""), []).append(r)

    def usage(tool, chain=None):
        counts = {}
        for r in by_tool.get(tool, []):
            if not (r.get("v_gene") and is_productive_cdr3(r)
                    and (chain is None or r.get("chain") == chain)):
                continue
            try:
                count = float(r.get("read_count") or 0)
            except (TypeError, ValueError):
                continue
            if not math.isfinite(count) or count < 0:
                continue
            gene = r["v_gene"]
            counts[gene] = counts.get(gene, 0) + count
        total = sum(counts.values())
        return {g: c / total for g, c in counts.items()} if total else {}

    def fractions_by_aa(tool, chain=None):
        """Sum clone_fraction per CDR3aa (dimensionless, per-chain normalized)."""
        c = {}
        for r in by_tool.get(tool, []):
            if (is_productive_cdr3(r)
                    and (chain is None or r.get("chain") == chain)):
                try:
                    frac = float(r.get("clone_fraction") or "")
                except (TypeError, ValueError):
                    continue
                if not math.isfinite(frac) or frac < 0 or frac > 1:
                    continue
                aa = r.get("cdr3_aa", "")
                c[aa] = c.get(aa, 0.0) + frac
        return c

    # pooled V-gene Spearman kept for continuity; it is Ig-dominated by design
    um, ut = usage("mixcr"), usage("trust4")
    genes = sorted(set(um) & set(ut))
    if len(genes) >= 5:
        out["spearman_vgene_pooled"] = pearson(rank([um[g] for g in genes]),
                                              rank([ut[g] for g in genes]))

    chains = sorted({r.get("chain", "") for r in actual if r.get("chain")})
    for chain in chains:
        rows_m = [r for r in by_tool.get("mixcr", [])
                  if r.get("chain") == chain and is_productive_cdr3(r)]
        rows_t = [r for r in by_tool.get("trust4", [])
                  if r.get("chain") == chain and is_productive_cdr3(r)]
        if not rows_m or not rows_t:
            continue
        # Dedupe-first top-100 UNIQUE CDR3aa (shared with compare_tools):
        # taking the first 100 rows then a set yields <100 uniques when the
        # same junction appears on multiple contigs (OV: 8,957 duplicate-aa
        # rows), biasing Jaccard and its chance baseline.
        a = rs.top_cdr3aa(rows_m, 100)
        b = rs.top_cdr3aa(rows_t, 100)
        j = len(a & b) / len(a | b)
        out[f"jaccard_{chain}"] = j
        # A Jaccard value is only interpretable relative to the size of the CDR3
        # universe it is drawn from. On TCGA-13-0886 the whole sample held 53
        # distinct TRB aa, and two random sets of 37 and 48 drawn from 53 have an
        # expected Jaccard of 0.65 — higher than the observed 0.60. Reporting
        # 0.60 as "agreement" would be backwards, so record the universe size
        # and the chance baseline next to every value, and flag the chains where
        # the statistic is degenerate.
        universe = len({r.get("cdr3_aa", "") for r in rows_m}
                       | {r.get("cdr3_aa", "") for r in rows_t})
        out[f"universe_{chain}"] = universe
        if len(a) and len(b) and universe:
            # E[J] for two random subsets of these sizes drawn from `universe`
            ea, eb = len(a) / universe, len(b) / universe
            expected_inter = universe * ea * eb
            expected_union = universe * (ea + eb - ea * eb)
            out[f"jaccard_chance_{chain}"] = expected_inter / expected_union
        if universe < MIN_UNIVERSE_FOR_JACCARD:
            out[f"jaccard_{chain}_degenerate"] = universe
        um_c, ut_c = usage("mixcr", chain), usage("trust4", chain)
        g = sorted(set(um_c) & set(ut_c))
        if len(g) >= 5:
            out[f"spearman_vgene_{chain}"] = pearson(rank([um_c[x] for x in g]),
                                                    rank([ut_c[x] for x in g]))
        fm_c, ft_c = fractions_by_aa("mixcr", chain), fractions_by_aa("trust4", chain)
        sh = sorted(set(fm_c) & set(ft_c))
        if len(sh) >= 5:
            xs, ys = [], []
            for x in sh:
                lx = _safe_log_fraction(fm_c[x])
                ly = _safe_log_fraction(ft_c[x])
                if lx is not None and ly is not None:
                    xs.append(lx)
                    ys.append(ly)
            if len(xs) >= 5:
                out[f"pearson_logfraction_{chain}"] = pearson(xs, ys)
                out[f"n_cdr3_shared_{chain}"] = len(xs)
    return out


def verify_sample(sample_dir):
    barcodes = [os.path.basename(p).replace(".unified.tsv", "")
                for p in glob.glob(os.path.join(sample_dir, "*.unified.tsv"))]
    if len(barcodes) != 1:
        return {"sample_dir": sample_dir, "error": f"{len(barcodes)} unified files"}
    barcode = barcodes[0]
    cancer = sample_dir.split(os.sep)[-3]
    row = {"sample_dir": sample_dir, "barcode": barcode, "cancer": cancer}

    missing = check_completeness(sample_dir, barcode)
    row["missing"] = missing
    prov_kind, prov_text = provenance(sample_dir, barcode)
    row["provenance"] = prov_kind
    unified_path = os.path.join(sample_dir, f"{barcode}.unified.tsv")
    try:
        actual = read_unified(unified_path)
    except UnifiedTableError as exc:
        detail = f"unreadable unified.tsv: {exc}"
        row["error"] = detail
        row["rows"] = 0
        row["rows_mixcr"] = 0
        row["rows_trust4"] = 0
        row["conservation_ok"] = False
        row["conservation_detail"] = detail
        row["consistency_problems"] = [detail]
        row["ambiguous_chain_rows"] = 0
        row["pass"] = False
        return row
    row["rows"] = len(actual)
    row["rows_mixcr"] = sum(1 for r in actual if r.get("tool") == "mixcr")
    row["rows_trust4"] = sum(1 for r in actual if r.get("tool") == "trust4")

    ok, detail = check_conservation(sample_dir, barcode, cancer, actual)
    row["conservation_ok"] = ok
    row["conservation_detail"] = detail
    row["consistency_problems"], row["ambiguous_chain_rows"] = \
        check_self_consistency(actual, barcode, cancer, sample_dir)
    row.update(cross_tool(actual))
    row["pass"] = (not missing) and ok and not row["consistency_problems"]
    return row


def fmt(value):
    if isinstance(value, float):
        return "nan" if value != value else f"{value:.3f}"
    return str(value)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", nargs="+", required=True)
    ap.add_argument("--json", help="write the full per-sample report here")
    ap.add_argument("--limit", type=int, default=0, help="verify at most N samples")
    ap.add_argument("--print-ok-count", action="store_true",
                    help="print only the number of samples that pass (for driver_shard.sh)")
    args = ap.parse_args()

    sample_dirs = []
    for root in args.results:
        for path in glob.glob(os.path.join(root, "**", "*.unified.tsv"), recursive=True):
            sample_dirs.append(os.path.dirname(path))
    sample_dirs = sorted(set(sample_dirs))
    if args.limit:
        sample_dirs = sample_dirs[: args.limit]
    if not sample_dirs:
        print("no unified.tsv found — nothing to verify")
        return 1

    reports = [verify_sample(d) for d in sample_dirs]
    if args.print_ok_count:
        print(sum(1 for r in reports if r.get("pass")))
        return 0
    # cross_tool() emits the pooled V-gene key only; per-chain values stay in
    # --json. The read-count Pearson was removed on 2026-11-27 (pair vs read;
    # locus-dependent), so its summary column no longer exists.
    # The pooled Spearman is ~97% Ig by read mass on a real TCGA sample
    # (measured 2026-11-18: IGH+IGK+IGL 2,542 clones vs TRA+TRB 63).
    alias = {"spearman_vgene_pooled_all": "spearman_vgene_pooled"}
    header = ["barcode", "cancer", "provenance", "rows", "rows_mixcr", "rows_trust4",
              "conservation_ok", "jaccard_TRB", "universe_TRB", "chance_TRB",
              "jaccard_IGH", "universe_IGH", "chance_IGH",
              "jaccard_IGK", "universe_IGK", "chance_IGK",
              "spearman_vgene_pooled_all", "pass"]
    print("\t".join(header))
    for r in reports:
        if "error" in r:
            print(f"{os.path.basename(r['sample_dir'])}\tERROR {r['error']}")
            continue
        view = dict(r)
        for h in header:                      # map table names to report keys
            if h.startswith("chance_"):
                view[h] = r.get(f"jaccard_chance_{h[len('chance_'):]}", "")
        print("\t".join(fmt(view.get(alias.get(h, h), "")) for h in header))
        degen = {k: v for k, v in r.items() if k.endswith("_degenerate")}
        if degen:
            print(f"  NOTE {r.get('barcode')}: Jaccard degenerate (too few distinct"
                  f" CDR3 in the chain universe): "
                  + ", ".join(f"{k.split('_')[1]}={v}" for k, v in sorted(degen.items())))
    failures = [r for r in reports if not r.get("pass")]
    print(f"\n{len(reports)} sample(s): {len(reports) - len(failures)} pass, {len(failures)} fail")
    for r in failures:
        print(f"  FAIL {r.get('barcode', r['sample_dir'])}: "
              f"missing={r.get('missing', [])} conservation={r.get('conservation_detail', '')} "
              f"consistency={r.get('consistency_problems', [])[:3]}")
    if args.json:
        with open(args.json, "w") as f:
            json.dump(reports, f, indent=2)
        print(f"report: {args.json}")
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
