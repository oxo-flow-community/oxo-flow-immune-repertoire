#!/usr/bin/env bash
# cleanup_trust4_annot.sh — delete TRUST4's *_annot.fa leftovers.
#
# TRUST4 writes an annotated-contig FASTA per sample (~14 MB); the workflow
# does not declare or consume it, so it accumulates (~9 GB at 600 samples,
# ~160 GB at 11k). Deleting it is safe: standardize reads the AIRR table.
#
# Dry run by default. Skips any sample whose scratch dir still exists (a job
# may be writing). Only files older than --min-age-days are touched.
#
# Usage: cleanup_trust4_annot.sh [--apply] [--min-age-days 7]
set -uo pipefail
BASE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
APPLY=0
MIN_AGE=7
while [ $# -gt 0 ]; do
  case "$1" in
    --apply) APPLY=1 ;;
    --min-age-days) MIN_AGE=${2:?}; shift ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
  shift
done

total_files=0
total_bytes=0
skipped_running=0
while IFS= read -r -d '' f; do
  shard=$(printf '%s' "$f" | sed -E 's#^.*/(shards/shard[0-9])/results/.*#\1#')
  uuid=$(basename "$(dirname "$f")")
  if [ -d "$BASE/$shard/tmp/$uuid" ]; then
    skipped_running=$((skipped_running + 1))
    echo "SKIP (job scratch present): $f"
    continue
  fi
  size=$(stat -c %s "$f" 2>/dev/null || echo 0)
  total_files=$((total_files + 1))
  total_bytes=$((total_bytes + size))
  if [ "$APPLY" -eq 1 ]; then
    rm -f "$f" && echo "DELETED: $f"
  fi
done < <(find "$BASE"/shards/shard*/results -name '*.trust4_annot.fa' -mtime +"$MIN_AGE" -print0 2>/dev/null)

printf '%s %d file(s), %.2f GB, %d skipped (running)%s\n' \
  "$([ "$APPLY" -eq 1 ] && echo "deleted" || echo "would delete")" \
  "$total_files" "$(awk -v b="$total_bytes" 'BEGIN {print b/1e9}')" \
  "$skipped_running" \
  "$([ "$APPLY" -eq 1 ] && echo "" || echo " — dry run, pass --apply")"
