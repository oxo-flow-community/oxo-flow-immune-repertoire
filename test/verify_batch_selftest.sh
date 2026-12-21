#!/usr/bin/env bash
# verify_batch_selftest.sh — regression test for scripts/verify_batch.py.
#
# Builds one synthetic sample with the production standardizer, confirms the
# verifier passes, then mutates the output in three ways that MUST be caught:
#   (1) a dropped row        -> conservation failure
#   (2) an altered fraction  -> conservation + fraction-sum failure
#   (3) a missing sentinel   -> completeness failure
# Exits non-zero if any expectation is not met.
set -euo pipefail

BASE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "${WORK:?}"' EXIT
cd "$WORK"

B=TCGA-AA-0001-01A-01R-1022-07
D=results/COAD/TCGA-AA-0001/11111111-2222-3333-4444-555555555555
mkdir -p "$D"

printf 'cloneId\tallVHitsWithScore\tallJHitsWithScore\tallCHitsWithScore\taaSeqCDR3\tnSeqCDR3\treadCount\tchain\n1\tTRBV28(100,25/262)\tTRBJ2-7(100)\tTRBC2(100)\tCASSLGQAYEQYF\tTGTGCCAGCAGCTTAGGACAGGCCTATGAACAGTACTTC\t4472.0\tTRB\n2\tIGHV1-2(100)\tIGHJ4(100)\tIGHM(100)\tCARDRGYSYGYFDY\tTGTGCGAGAGATAGGGGGTATAGCTATGGTTACTTTGACTAC\t120.0\tIGH\n' > "$D/$B.mixcr.clones.tsv"

# Canonical 24-column Trust4 AIRR header (same template the zero-clone stub
# copies), populated with the same three fixture clonotypes as before.
python3 - "$BASE/scripts/templates/trust4_airr_header.tsv" "$D/$B.trust4_airr.tsv" <<'PY'
import sys
header = open(sys.argv[1]).read().strip().split("\t")
rows = [
    {"sequence_id": "assemble0", "productive": "T", "locus": "TRB",
     "v_call": "TRBV28*01", "j_call": "TRBJ2-7*01", "c_call": "TRBC2*01",
     "junction": "TGTGCCAGCAGCTTAGGACAGGCCTATGAACAGTACTTC",
     "junction_aa": "CASSLGQAYEQYF", "complete_vdj": "T", "consensus_count": "3100"},
    {"sequence_id": "assemble1", "productive": "T", "locus": "IGH",
     "v_call": "IGHV1-2*01", "j_call": "IGHJ4*01", "c_call": "IGHM*01",
     "junction": "TGTGCGAGAGATAGGGGGTATAGCTATGGTTACTTTGACTAC",
     "junction_aa": "CARDRGYSYGYFDY", "complete_vdj": "T", "consensus_count": "60"},
    {"sequence_id": "assemble2", "productive": "T", "locus": "TRB",
     "v_call": "TRBV28*01", "j_call": "TRBJ2-7*01", "c_call": "TRBC2*01",
     "junction": "TGTGCCAGCAGCTTAGGACAGGCCTATGAACAGTACTTA",
     "junction_aa": "CASSLGQAYEQYF", "complete_vdj": "T", "consensus_count": "12"},
]
with open(sys.argv[2], "w") as f:
    f.write("\t".join(header) + "\n")
    for row in rows:
        f.write("\t".join(row.get(c, "") for c in header) + "\n")
PY

printf '{"inputFiles":{"x":1}}\n' > "$D/$B.mixcr.qc.json"
# header-only stubs, like the rule writes for a zero-clonotype sample
# (an *empty* file is now a completeness failure — review H8)
printf '#count\tfrequency\tCDR3nt\tCDR3aa\tV\tD\tJ\tC\n' > "$D/$B.trust4_cdr3.out"
printf 'count\tfrequency\tCDR3nt\tCDR3aa\tV\tD\tJ\tC\n' > "$D/$B.trust4_report.tsv"
echo "mixcr-v2 genomic-only threads=4 xmx=40g $(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$D/$B.mixcr.done"
echo ok > "$D/$B.trust4.done"
: > "$D/$B.tmp_cleaned"

standardize() {
  python3 "$BASE/scripts/standardize_clonotypes.py" \
    --mixcr "$D/$B.mixcr.clones.tsv" --trust4-airr "$D/$B.trust4_airr.tsv" \
    --barcode "$B" --cancer COAD --output "$D/$B.unified.tsv" >/dev/null
  echo ok > "$D/$B.unified.done"
}

expect() {
  local want=$1 label=$2
  set +e
  python3 "$BASE/scripts/verify_batch.py" --results results >/dev/null 2>&1
  local rc=$?
  set -e
  if [ "$rc" -ne "$want" ]; then
    echo "FAIL: $label (verify_batch rc=$rc, want $want)"
    exit 1
  fi
  echo "ok: $label"
}

standardize
expect 0 "clean sample passes"

# 2026-11-28 audit H1: a single-end sample's unified table says count_unit=read;
# verify_batch must rebuild the expected rows with the same unit, not read_pair.
printf '11111111-2222-3333-4444-555555555555\t75\tsingle-end\t0\n' \
  > "$D/$B.mixcr.readinfo.tsv"
standardize
expect 0 "single-end sample passes (count_unit=read)"
printf '11111111-2222-3333-4444-555555555555\t75\tpaired-end\t163\n' \
  > "$D/$B.mixcr.readinfo.tsv"
standardize

grep -v IGHM "$D/$B.unified.tsv" > "$D/u.tmp" && mv "$D/u.tmp" "$D/$B.unified.tsv"
expect 1 "dropped row is caught"
standardize

python3 - "$D/$B.unified.tsv" <<'PY'
import sys
p = sys.argv[1]
lines = open(p).read().splitlines()
f = lines[1].split("\t")
f[12] = "0.9"
lines[1] = "\t".join(f)
open(p, "w").write("\n".join(lines) + "\n")
PY
expect 1 "altered fraction is caught"
standardize

rm "${D:?}/${B:?}.mixcr.done"
expect 1 "missing sentinel is caught"

echo "all verify_batch self-tests passed"
