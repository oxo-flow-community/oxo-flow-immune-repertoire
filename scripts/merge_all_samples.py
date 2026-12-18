#!/usr/bin/env python3
"""merge_all_samples.py — cohort-level merge of per-sample unified tables.

Production results live under shards/shard{1..4}/results, not one tree (the
old PLAN's single-root merge script never existed). This tool discovers every
`*.unified.tsv` under any number of roots, normalises the count_unit column,
rejects duplicate samples across roots, optionally checks coverage against the
shard manifests, and writes one deterministic TSV.

Usage:
  python3 -I scripts/merge_all_samples.py \
    --results-root shards/shard1/results --results-root shards/shard2/results \
    --results-root shards/shard3/results --results-root shards/shard4/results \
    --manifest shards/shard1/manifests/metadata.tsv \
    --manifest shards/shard2/manifests/metadata.tsv \
    --manifest shards/shard3/manifests/metadata.tsv \
    --manifest shards/shard4/manifests/metadata.tsv \
    --output results/all_unified.tsv

Exit 1 on a duplicate sample, a schema mismatch, or (unless --allow-missing)
a manifest sample without a unified table.
"""
import argparse
import csv
import glob
import os
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import standardize_clonotypes as sc  # noqa: E402

csv.field_size_limit(10**9)
COLUMNS = sc.COLUMNS


def discover(roots):
    """sample_dir -> unified path; error when a dir holds more than one."""
    found = {}
    for root in roots:
        for path in glob.glob(os.path.join(root, "**", "*.unified.tsv"), recursive=True):
            d = os.path.dirname(path)
            if d in found:
                raise SystemExit(f"two unified tables in {d}: "
                                 f"{os.path.basename(found[d])}, {os.path.basename(path)}")
            found[d] = path
    return dict(sorted(found.items()))


def read_rows(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        fields = r.fieldnames or []
        allowed = COLUMNS if "count_unit" in fields else COLUMNS[:-1]
        if fields != allowed:
            raise SystemExit(f"schema mismatch in {path}: {fields}")
        rows = list(r)
    out = []
    for row in rows:
        if not row.get("count_unit"):
            row["count_unit"] = {"mixcr": "read_pair", "trust4": "read"}.get(
                row.get("tool", ""), "")
        out.append([str(row.get(c, "")) for c in COLUMNS])
    return out


def manifest_ids(paths):
    ids = set()
    for path in paths:
        with open(path, newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                ids.add(row["sample"])
    return ids


def unified_barcode(path):
    """Barcode encoded in a `<barcode>.unified.tsv` filename."""
    name = os.path.basename(path)
    suffix = ".unified.tsv"
    return name[:-len(suffix)] if name.endswith(suffix) else name


def iter_sample_identities(sample_dir, path, rows, columns):
    """Yield `(kind, value)` sample identities independent of data rows.

    A header-only unified table (zero clonotypes) still represents a sample.
    Its directory name (the sample UUID) and filename barcode must be tracked
    even when there are no rows, so a duplicate across roots cannot slip past
    row-level barcode checks.
    """
    yield "sample_dir", Path(sample_dir).name
    file_barcode = unified_barcode(path)
    if file_barcode:
        yield "barcode", file_barcode
    for row in rows:
        yield "barcode", row[columns.index("barcode_28")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-root", action="append", required=True)
    ap.add_argument("--manifest", action="append", default=[])
    ap.add_argument("--output", required=True)
    ap.add_argument("--allow-missing", action="store_true",
                    help="write the table even when manifest samples are missing")
    args = ap.parse_args()

    found = discover(args.results_root)
    if not found:
        raise SystemExit("no unified.tsv found under the given roots")

    seen_dirs = {}
    seen_barcodes = {}
    out_rows = []
    per_tool = Counter()
    per_chain = Counter()
    for sample_dir, path in found.items():
        rows = read_rows(path)
        for kind, ident in iter_sample_identities(sample_dir, path, rows, COLUMNS):
            seen = seen_dirs if kind == "sample_dir" else seen_barcodes
            if ident in seen and seen[ident] != path:
                raise SystemExit(f"duplicate sample {kind} {ident}: "
                                 f"{seen[ident]} and {path}")
            seen[ident] = path
        for row in rows:
            per_tool[row[COLUMNS.index("tool")]] += 1
            per_chain[row[COLUMNS.index("chain")]] += 1
        out_rows.extend(rows)

    missing = set()
    if args.manifest:
        expected = manifest_ids(args.manifest)
        present = {Path(d).name for d in found}
        missing = expected - present
        extra = present - expected
        if extra:
            raise SystemExit(f"{len(extra)} unified sample(s) not in the manifests, "
                             f"e.g. {sorted(extra)[:3]}")
        if missing and not args.allow_missing:
            raise SystemExit(f"{len(missing)} manifest sample(s) have no unified table, "
                             f"e.g. {sorted(missing)[:3]} (use --allow-missing to write anyway)")

    tmp = args.output + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(out_rows)
    os.replace(tmp, args.output)

    print(f"wrote {args.output}: {len(found)} sample(s), {len(out_rows)} row(s)")
    print(f"  by tool: {dict(sorted(per_tool.items()))}")
    print(f"  by chain: {dict(sorted(per_chain.items()))}")
    if missing:
        print(f"  WARNING: {len(missing)} manifest sample(s) missing "
              f"(table written because --allow-missing)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
