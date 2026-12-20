#!/usr/bin/env python3
"""Shared productive-CDR3 set helpers for cross-tool comparison.

Both ``compare_tools.py`` (the validated comparator) and ``verify_batch.py``
(the cohort verifier) must use the same productive-CDR3 definition and the
same dedupe-first top-N selection; otherwise the verifier disagrees with the
validated metric on samples with duplicate junction rows (documented for
TRUST4; OV had 8,957 duplicate-aa rows).  Keeping the rule in one module makes
the contract impossible to drift.
"""
import re

# Comparable subset: complete, in-frame CDR3 amino-acid sequences
# (IMGT-anchored: leading C, trailing F/W, no stop/gap).
COMPLETE_CDR3 = re.compile(r"^C[A-Z]*[FW]$")


def is_productive_cdr3(row):
    """Complete, in-frame CDR3aa: starts C, ends F/W, no stop/gap, frame-consistent nt."""
    aa = (row.get("cdr3_aa") or "").strip()
    nt = (row.get("cdr3_nt") or "").strip()
    if not aa or "*" in aa or "_" in aa or not COMPLETE_CDR3.match(aa):
        return False
    return not nt or len(nt) % 3 == 0


def top_cdr3aa(rows, n=100):
    """Return the top-n UNIQUE productive CDR3aa by best read count.

    Rows are deduplicated per CDR3aa *before* ranking: a repeated junction
    (whether duplicate contigs or multiple rows for the same aa) must consume
    one slot, not n slots.  Counts are best (maximum) read_count per aa.
    """
    best = {}
    for r in rows:
        if not is_productive_cdr3(r):
            continue
        aa = (r.get("cdr3_aa") or "").strip()
        if not aa:
            continue
        try:
            count = float(r.get("read_count") or 0)
        except (TypeError, ValueError):
            count = 0.0
        if aa not in best or count > best[aa]:
            best[aa] = count
    ranked = sorted(best.items(), key=lambda kv: kv[1], reverse=True)
    return {aa for aa, _ in ranked[:n]}
