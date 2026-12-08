#!/usr/bin/env bash
# progress_probe.sh — catch a STALLED pipeline, not just a dead driver.
#
# The watchdog only asks "does the driver process exist?". A drained node, an
# NFS wedge (hard mounts wait forever) or a shard that idles at a chunk
# boundary leaves the driver alive but the pipeline stopped, sometimes for
# days (2026-12-02: <node> drained for 5.5 h). This probe checks progress
# signals, writes an ALERT line to logs/progress_probe.log and exits 1 when
# anything fires. Read-only.
#
# Run from root's crontab on <node> (the per-node D-state check needs ssh):
#   */15 * * * * path/to/repo/scripts/progress_probe.sh
# Optional: ALERT_WEBHOOK=<url> posts the new ALERT lines.
set -uo pipefail

# cron's PATH is /usr/bin:/bin on this host, but squeue lives in /usr/local/bin
# (same trap driver_shard.sh documents). Pin it explicitly or every cron run
# reports "no RUNNING job".
export PATH="/usr/local/bin:/usr/bin:/bin:${PATH:-}"

BASE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
JOB_USER=${JOB_USER:-$(stat -c %U "$BASE/shards/shard1" 2>/dev/null || echo "$USER")}
LOG=$BASE/logs/progress_probe.log
STALL_MIN=${STALL_MIN:-1440}   # no engine event for 24 h = stalled
IDLE_MIN=${IDLE_MIN:-120}      # no job at all for 2 h = stalled
PENDING_MIN=${PENDING_MIN:-120}
# shard N runs on the N-th node. The published copy has no site defaults
# (stage_community.sh rewrites the line below to require NODES).
NODES=${NODES:?set your node names, e.g. NODES="n1 n2 n3"}
SHARDS=${SHARDS:-"1 2 3 4"}
DATA_FS=${DATA_FS:-/data}
SSH_USER=${SSH_USER:-root}
read -r -a NODES_ARR <<< "$NODES"
ALERTS=0

alert() { echo "$(date -Is) ALERT $*" | tee -a "$LOG"; ALERTS=$((ALERTS + 1)); }
info() { echo "$(date -Is) $*" >> "$LOG"; }

now=$(date +%s)
new_alerts=1
[ -f "$LOG" ] && new_alerts=$(( $(wc -l < "$LOG") + 1 ))

# 1. per-shard driver + engine heartbeat
for s in $SHARDS; do
  d=$BASE/shards/shard$s
  marker=$BASE/logs/.shard${s}_complete
  if ! pgrep -f "driver_shar[d]\.sh $s$" >/dev/null 2>&1; then
    [ -f "$marker" ] || alert "shard$s driver not running"
  fi
  run=$(readlink "$d/.oxo-flow/runs/latest" 2>/dev/null || true)
  ev="$d/.oxo-flow/runs/$run/events.jsonl"
  age=""
  if [ -f "$ev" ]; then
    age=$(( (now - $(stat -c %Y "$ev")) / 60 ))
    if [ "$age" -gt "$STALL_MIN" ] && [ ! -f "$marker" ]; then
      alert "shard$s no engine event for ${age} min"
    fi
  else
    [ -f "$marker" ] || alert "shard$s has no events.jsonl"
  fi
  node=${NODES_ARR[$((s - 1))]:-}
  if [ -n "$node" ]; then
    run_jobs=$(squeue -u "$JOB_USER" -w "$node" -h -t R -o "%i" 2>/dev/null | wc -l)
    pend_jobs=$(squeue -u "$JOB_USER" -w "$node" -h -t PD -o "%i" 2>/dev/null | wc -l)
  else
    run_jobs=0
    pend_jobs=0
  fi
  if [ "$run_jobs" -eq 0 ] && [ "$pend_jobs" -eq 0 ] && [ ! -f "$marker" ] \
      && { [ -z "$age" ] || [ "$age" -gt "$IDLE_MIN" ]; }; then
    alert "shard$s has no running/pending job and no event for ${age:-?} min"
  fi
  u=$(find "$d/results" -name '*.unified.done' 2>/dev/null | wc -l)
  exp=$(awk -F'\t' 'NR>1 { s += split($2,a,",") } END { print s+0 }' "$d/manifests/groups.tsv" 2>/dev/null)
  info "shard$s unified=$u/$exp running=$run_jobs pending=$pend_jobs event_age=${age:-?}min"
done

# 2. queue: PENDING age
pend=$(squeue -u "$JOB_USER" -h -t PD -o "%i|%V|%r" 2>/dev/null || true)
if [ -n "$pend" ]; then
  while IFS='|' read -r id sub reason; do
    [ -n "$id" ] || continue
    epoch=$(date -d "$sub" +%s 2>/dev/null || echo "$now")
    age=$(( (now - epoch) / 60 ))
    [ "$age" -gt "$PENDING_MIN" ] && alert "job $id PENDING ${age} min ($reason)"
  done <<< "$pend"
fi
running=$(squeue -u "$JOB_USER" -h -t R -o "%i" 2>/dev/null | wc -l)
if [ "$running" -eq 0 ]; then
  # All shards completed on purpose is not an alert: each writes its marker.
  complete=0
  for s in $SHARDS; do
    [ -f "$BASE/logs/.shard${s}_complete" ] && complete=$((complete + 1))
  done
  nshards=$(echo "$SHARDS" | wc -w)
  [ "$complete" -lt "$nshards" ] && alert "no RUNNING job for user $JOB_USER"
fi
info "queue running=$running"

# 3. disk (the 2026-12-02 drain was a full root filesystem, not /data)
for fs in "$DATA_FS" /; do
  use=$(df -P "$fs" 2>/dev/null | awk 'NR==2 {gsub("%","",$5); print $5}')
  [ -n "$use" ] || continue
  lim=85; [ "$fs" = "/" ] && lim=80
  [ "$use" -ge "$lim" ] && alert "$fs ${use}% used"
done

# 4. D-state processes on the compute nodes (NFS-wedge signature)
for n in "${NODES_ARR[@]}"; do
  c=$(ssh -o ConnectTimeout=8 -o BatchMode=yes "$SSH_USER@$n" \
        "ps -eo stat= | grep -c '^D'" 2>/dev/null || true)
  case "$c" in
    ''|*[!0-9]*) : ;;
    *) [ "$c" -gt 0 ] && alert "$n has $c D-state process(es)" ;;
  esac
done

if [ "$ALERTS" -eq 0 ]; then
  info "ok"
else
  info "alerts=$ALERTS"
  if [ -n "${ALERT_WEBHOOK:-}" ]; then
    tail -n +"$new_alerts" "$LOG" | \
      curl -fsS -m 10 -X POST -H 'Content-Type: text/plain' --data-binary @- \
        "$ALERT_WEBHOOK" >/dev/null 2>&1 || true
  fi
fi
[ "$ALERTS" -eq 0 ] && exit 0 || exit 1
