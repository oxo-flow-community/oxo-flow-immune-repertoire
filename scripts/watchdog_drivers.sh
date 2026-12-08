#!/usr/bin/env bash
# watchdog_drivers.sh — keep one driver alive per shard without a human (or an
# SSH session) watching.
#
# The drivers are detached daemons (`setsid`, ppid=1), so they survive a
# closed workstation session; this watchdog covers the remaining failure mode:
# a driver that dies (OOM, node reboot, MAX_CYCLES exhausted) leaves the shard
# idle forever. Run it from cron every 10 minutes on <node>.
#
# Two consecutive misses are required before relaunching, so the relaunch does
# not race a normal restart; a real relaunch cancels the dead generation's
# leftovers (driver_shard.sh does that itself).
#
# Install (root on <node>, as wsx owns the files):
#   echo '*/10 * * * * $HOME/Projects/TCGA-mixcr/scripts/watchdog_drivers.sh' | crontab -
# Remove: crontab -e (delete the line).
set -uo pipefail
BASE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
LOG=$BASE/logs/watchdog.log
STATE=$BASE/logs/.watchdog_miss
JOB_USER=$(stat -c %U "$BASE/shards/shard1" 2>/dev/null || echo wsx)
mkdir -p "$BASE/logs" "$STATE"

log() { echo "$(date -Is) $*" >> "$LOG"; }

# heartbeat: one line per run so "is the watchdog actually being executed?" can
# be answered from the log (cron does not log user-crontab CMD lines on this
# host — verified 2026-11-17 with a trivial '* * * * * date' entry that ran
# without any journal entry).
log "check drivers=$(pgrep -cf 'driver_shar[d]\.sh [0-9]$')"

for n in 1 2 3 4; do
  if pgrep -f "driver_shar[d]\.sh $n$" >/dev/null 2>&1; then
    rm -f "$STATE/shard$n"
    continue
  fi
  # A shard that reached ACTUAL>=EXPECTED wrote a completion marker and
  # exited 0 on purpose. Relaunching it would re-plan every chunk and re-run
  # the full verify_batch (hours per shard) for no work — forever.
  if [ -f "$BASE/logs/.shard${n}_complete" ]; then
    rm -f "$STATE/shard$n"
    log "shard$n complete marker present — not relaunching"
    continue
  fi
  # first miss: record and wait for the next round
  if [ ! -f "$STATE/shard$n" ]; then
    date -Is > "$STATE/shard$n"
    log "shard$n driver missing (first observation)"
    continue
  fi
  # Refuse to relaunch into a cluster with no BAM export. mount-tcga-disks.service
  # is enabled on <node> (verified 2026-12-07), but a fresh boot may still be
  # loading the data disks, so keep the readability gate: skipping is safe,
  # the next cron tick retries once the mount is back.
  if ! timeout 8 ls "${BAM_ROOT:?set BAM_ROOT to the BAM export mount}" >/dev/null 2>&1; then
    log "shard$n driver missing but $BAM_ROOT is unreadable — NOT relaunching (mount it first)"
    continue
  fi
  jobs=$(squeue -u "$JOB_USER" -h -o "%j" 2>/dev/null | grep -cE '^(mixcr|trust4|standardize|cleanup)_all_')
  log "shard$n driver still missing after two checks (queue=$jobs) — relaunching"
  cd "$BASE" || exit 1
  sudo -u "$JOB_USER" setsid nohup bash "$BASE/scripts/driver_shard.sh" "$n" \
    >> "$BASE/logs/driver_shard${n}.out" 2>&1 < /dev/null &
  rm -f "$STATE/shard$n"
  sleep 2
done
