#!/usr/bin/env python3
"""heal_failed_samples.py — turn a verify failure into a targeted re-run.

The engine skips a rule whenever its declared outputs exist, so an output
that exists but is structurally wrong is never repaired; the driver only
counts it as missing and eventually exits 42. This tool asks verify_batch
which samples fail, finds the EARLIEST broken stage, and removes only that
stage's sentinel (plus downstream sentinels) so the next chunk pass
recomputes it. Attempts are capped per sample.

Dry run by default. Never touches a sample whose scratch dir exists (a job
is running) and never touches results — only sentinel files.

Usage:
  python3 -I scripts/heal_failed_samples.py                 # dry run, all shards
  python3 -I scripts/heal_failed_samples.py --shard 2
  python3 -I scripts/heal_failed_samples.py --apply
"""
import argparse
import fcntl
import json
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
VB = BASE / "scripts" / "verify_batch.py"
STATE = BASE / "logs" / "heal"

# Sentinel removal order: the earliest broken stage and everything downstream.
STAGE_SENTINELS = {
    "mixcr": [".mixcr.done", ".trust4.done", ".unified.done", ".tmp_cleaned"],
    "trust4": [".trust4.done", ".unified.done", ".tmp_cleaned"],
    "standardize": [".unified.done", ".tmp_cleaned"],
}


def earliest_stage(report):
    missing = report.get("missing") or []
    if any(m.startswith("mixcr:") for m in missing):
        return "mixcr"
    if any(m.startswith("trust4:") for m in missing):
        return "trust4"
    if not report.get("conservation_ok", True):
        return "standardize"
    if report.get("consistency_problems"):
        return "standardize"
    if any(m.startswith("standardize:") for m in missing):
        return "standardize"
    return "standardize"


def attempts_file(barcode):
    return STATE / f"{barcode}.attempts"


def read_attempts(barcode):
    try:
        return int(attempts_file(barcode).read_text().strip())
    except (OSError, ValueError):
        return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true", help="remove sentinels (default: dry run)")
    ap.add_argument("--max-attempts", type=int, default=2)
    ap.add_argument("--shard", type=int, choices=(1, 2, 3, 4), action="append")
    args = ap.parse_args()

    STATE.mkdir(parents=True, exist_ok=True)
    lock = open(STATE / ".lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print("another heal run is active — exiting")
        return 1

    shards = args.shard or [1, 2, 3, 4]
    planned = 0
    skipped = 0
    for s in shards:
        shard_dir = BASE / "shards" / f"shard{s}"
        results = shard_dir / "results"
        report_path = STATE / f"verify_shard{s}.json"
        subprocess.run(
            [sys.executable, "-I", str(VB), "--results", str(results),
             "--json", str(report_path)],
            check=False, capture_output=True, text=True,
        )
        try:
            reports = json.loads(report_path.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            print(f"shard{s}: cannot read verify report: {exc}")
            continue
        applied_here = 0
        for r in reports:
            if r.get("pass"):
                continue
            barcode = r.get("barcode", "?")
            stage = earliest_stage(r)
            sample_dir = Path(r["sample_dir"])
            uuid = sample_dir.name
            tmp_dir = shard_dir / "tmp" / uuid
            n = read_attempts(barcode)
            if tmp_dir.exists():
                print(f"SKIP {barcode}: scratch dir exists (job may be running)")
                skipped += 1
                continue
            if n >= args.max_attempts:
                print(f"SKIP {barcode}: {n} heal attempt(s) already used — manual review")
                skipped += 1
                continue
            files = [sample_dir / f"{barcode}{suf}" for suf in STAGE_SENTINELS[stage]]
            print(f"{'HEAL' if args.apply else 'PLAN'} {barcode}: stage={stage} "
                  f"missing={r.get('missing') or 'consistency/conservation'} "
                  f"remove={[f.name for f in files]} attempt={n + 1}")
            planned += 1
            if args.apply:
                for f in files:
                    try:
                        f.unlink()
                    except FileNotFoundError:
                        pass
                attempts_file(barcode).write_text(str(n + 1))
                applied_here += 1
        if args.apply and applied_here:
            # A finished shard's driver has exited; clearing the marker lets
            # the watchdog relaunch it so the repaired sample is re-run.
            marker = BASE / "logs" / f".shard{s}_complete"
            try:
                marker.unlink()
            except FileNotFoundError:
                pass
            print(f"shard{s}: removed completion marker — restart its driver "
                  f"(or wait for the watchdog) to re-run the repaired sample(s)")

    print(f"\n{planned} sample(s) {'healed' if args.apply else 'planned'}, {skipped} skipped")
    return 0


if __name__ == "__main__":
    sys.exit(main())
