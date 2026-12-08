#!/bin/bash
# cluster_health_probe.sh — run as root on <node> (the only node that can ssh
# to <node>-3). Prints one line per node:
#   nodeN temp=<°C> load1=<1-min load> cpus=<CPUs held by project jobs>
#
# Used by the temperature/load monitor: the hard project policy is <=20 CPUs
# per node; package temperature must stay well under the 88 °C high / 98 °C
# critical thresholds (the 2026-11-15 incident hit 70 °C+ with fans at full
# speed when a run saturated all 64 cores).
BASE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
# Node list is site-specific: NODES="<node> <node> <node> <node>" ./cluster_health_probe.sh
NODES=${NODES:?set your node names, e.g. NODES="n1 n2 n3"}
# The job owner, not the login user: this probe is often run as root on the
# login/data node, while Slurm jobs belong to the shard owner.
JOB_USER=${JOB_USER:-$(stat -c %U "$BASE/shards/shard1" 2>/dev/null || echo "$USER")}
for n in $NODES; do
  if [ "$n" = "$(hostname -s)" ]; then
    out=$(JOB_USER="$JOB_USER" bash "$BASE/scripts/node_health_probe.sh")
  else
    out=$(ssh -o ConnectTimeout=5 -o BatchMode=yes "root@$n" "JOB_USER='$JOB_USER' bash -s" < "$BASE/scripts/node_health_probe.sh" 2>/dev/null)
  fi
  echo "$n ${out:-unreachable}"
done
