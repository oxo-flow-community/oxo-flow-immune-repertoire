#!/bin/bash
# Payload executed ON each node (fed over ssh stdin by cluster_health_probe.sh).
# Prints one line: temp=<pkg °C> load1=<1-min> cpus=<CPUs allocated to project jobs>
# root_fs=<use%> (<free>) — <node> was DRAINed on 2026-12-02 because its 70 GB
# root filled with another user's stale /tmp BAMs; surface it on every probe.
JOB_USER=${JOB_USER:-$USER}
t=$(sensors 2>/dev/null | awk '/Package id 0/{gsub(/[+°C]/,"",$4); print $4; exit}')
[ -z "$t" ] && t=$(sensors 2>/dev/null | awk '/^Core 0/{gsub(/[+°C]/,"",$4); print $4; exit}')
l=$(cut -d' ' -f1 /proc/loadavg)
c=$(squeue -h -u "$JOB_USER" -w "$(hostname -s)" -o "%C" 2>/dev/null | paste -sd+ - | bc 2>/dev/null)
r=$(df -h / 2>/dev/null | awk 'NR==2 {print $5" ("$4" free)"}')
echo "temp=${t:-na} load1=$l cpus=${c:-0} root_fs=${r:-na}"
