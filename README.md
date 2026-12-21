# oxo-flow-immune-repertoire — TCGA RNA-seq TCR/BCR immune repertoire (MiXCR + TRUST4)

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-immune-repertoire-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-immune-repertoire-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> Part of the [oxo-flow-community](https://github.com/oxo-flow-community) pipeline catalogue.

A reproducible, oxo-flow–driven pipeline that extracts TCR/BCR clonotypes from
bulk RNA-seq BAMs (TCGA GDC harmonized) and produces per-sample, cross-tool
normalized clonotype tables plus repertoire metrics.

Built and operated by the Wang Shixiang Lab on a 4-node Slurm cluster; designed
to be reusable: any site with Slurm + a reference genome can run it.

## What it does

```
BAM (genomic only since C1, 2026-11-17)
   │
   ├── mixcr        MiXCR rna-seq preset → per-chain clones merged into one table
   ├── trust4       TRUST4 de novo assembly → AIRR table
   ├── standardize  both tools → one 15-column unified schema (per-chain fractions)
   └── cleanup      integrity check + scratch reclamation
```

Per-sample outputs (`results/{cancer}/{barcode_12}/{sample_uuid}/`):

| file | content |
|---|---|
| `<barcode>.mixcr.clones.tsv` | MiXCR clones, all chains, `chain` column appended |
| `<barcode>.mixcr.qc.json` | MiXCR QC report (`[]` for zero-clonotype samples) |
| `<barcode>.mixcr.readinfo.tsv` | read length and library layout (`paired-end`/`single-end`) from the first primary alignment |
| `<barcode>.trust4_airr.tsv` / `_cdr3.out` / `_report.tsv` | TRUST4 AIRR + native outputs |
| `<barcode>.unified.tsv` | 15-column unified clonotype table (MiXCR + TRUST4) |
| `<barcode>.*.done` | per-rule completion sentinels (see "Crash safety") |

Aggregate metrics: `oxo-flow run qc_metrics.oxoflow --rerun` →
`qc/sample_metrics.tsv` (~70+ columns per sample; column dictionary in
`docs/metrics_reference.md`). `--rerun` is required after new samples complete
or after changing `scripts/sample_metrics.py`. The QC workflow auto-discovers
the production shard layout or a main-workflow `results/` tree; custom roots
and manifests can be passed via `results_roots=` / `manifests=` config
overrides.

## Requirements

- oxo-flow ≥ 0.31.0 (`oxo-flow --version`), Rust binary on `PATH`
- Slurm (`sbatch`/`squeue`/`scancel`), pixi for environment provisioning
- NCBI/IMGT references for TRUST4 (`reference/trust4/hg38_bcrtcr.fa`,
  `human_IMGT+C.fa` — fetch from https://github.com/liulab-dfci/TRUST4; not
  committed here for licence/size reasons)
- A MiXCR academic licence (`MI_LICENSE` in `~/.config/tcga-mixcr/env`)

## Repository layout

```
main.oxoflow          runnable pipeline (bundled fixture BAM + inline sample group)
shard.oxoflow         production shape: manifests/metadata.tsv + groups.tsv,
                      one working directory per cluster node
qc_metrics.oxoflow    aggregate per-sample repertoire metrics
setup.oxoflow         environment provisioning + tool self-checks
pixi.toml             exact tool pins (mixcr 4.7.0, trust4 1.1.5, samtools 1.25, python 3.12.16)
pixi.lock             solved linux-64 closure for those pins
scripts/              standardizer, comparators, metrics, Slurm driver,
                      cutover tooling, dashboard, node health probes,
                      stall probe, failure healer, multi-root merge, cleanup
docs/                 methods, metrics reference, validation records, runbooks
manifests/            production example manifests (8-sample test set + 2-sample shard example)
test/fixtures/        tiny fixture BAM + metadata for main.oxoflow (provenance in test/fixtures/README.md)
test/run.sh           acceptance gate: validate + lint + dry-run every workflow + qc_metrics main-layout run
metadata.json         catalogue entry (oxo-flow-community registry)
```

## Quick start

```bash
./test/run.sh                                  # validate + lint + dry-run + qc_metrics main-layout run
oxo-flow dry-run main.oxoflow                  # catalogue quickstart
oxo-flow run main.oxoflow -j 2                 # local mode on the bundled fixture BAM
oxo-flow run shard.oxoflow --profile slurm     # needs profiles/slurm.toml (see Production)
```

Production (4 shards, ≤20 CPUs per node). Each shard working directory
(`shards/shard1..4`) needs `manifests/`, `scripts/`, `pixi.toml`, `reference/`
(the TRUST4 FASTAs), `logs/`, `results/` and `tmp/` before the first run;
`cutover_cluster_backend.sh --apply` creates `profiles/slurm.toml` and copies
the workflow into each shard.

```bash
bash scripts/cutover_cluster_backend.sh --apply   # deploy workflows + profiles
bash scripts/restart_drivers.sh                   # all four shards, as the job owner
python3 scripts/shards_status.py                  # dashboard
bash scripts/cluster_health_probe.sh              # temperature / CPU policy probe
```

Never start a driver from a root shell: its `$HOME` has no `pixi` and every
rule fails with `pixi: command not found`. `restart_drivers.sh` drops to the
shard owner automatically.

Production tooling:

| tool | use |
|---|---|
| `scripts/progress_probe.sh` | stall detection (driver heartbeat, long PENDING, idle shard, disk, D-state); set `NODES`/`SHARDS`; run from cron every 15 min |
| `scripts/heal_failed_samples.py` | turn a `verify_batch` failure into a targeted re-run (dry-run by default; `--apply` removes the broken stage's sentinel) |
| `scripts/merge_all_samples.py` | Phase 6 merge across the four shard result trees (`--results-root` repeatable) |
| `scripts/cleanup_trust4_annot.sh` | reclaim TRUST4 `*_annot.fa` leftovers (dry-run by default) |

`watchdog_drivers.sh` needs `BAM_ROOT` (the BAM export mount) in its cron
environment; it refuses to relaunch drivers while that path is unreadable.

## Crash safety (why the `.done` sentinels exist)

The pipeline runs for weeks. oxo-flow's cluster backend treats *output
existence* as completion, so a killed job that left a half-written file could
be skipped forever. Every rule therefore declares a **sentinel written as its
last action**; "all outputs exist" then means "the rule really finished".
Before launch, each rule also clears its own stale outputs (undeclared
per-chain exports, native/scratch files, old sentinels and result sentinels)
so a rerun, zero-clone sample or failed job can never inherit files from a
previous run. `verify_batch.py` enforces the zero-clonotype contract
fail-closed: a header-only TRUST4 AIRR table is accepted only when its header
is the exact canonical 24-column Trust4 AIRR header (same order, no duplicates
or extras) **and** BOTH native files (`trust4_cdr3.out`, `trust4_report.tsv`)
exist and are truly empty. Blank/whitespace-only, partial, truncated,
duplicate/extra-column, reordered, NUL/binary bytes anywhere in the AIRR file
(header or populated body), and invalid-UTF-8 AIRR tables fail with structured
reasons instead of being accepted or aborting the report;
populated, missing or one-missing natives beside a header-only AIRR table fail
both completeness and conservation checks. `standardize_clonotypes.py` is also
fail-closed (structured `ERROR:` on stderr, exit 2, previous unified table left
untouched) on binary/NUL bytes anywhere in MiXCR/AIRR/readinfo inputs and on
blank, non-numeric, non-finite, negative, fractional or control-byte count
fields, so control bytes can never enter `unified.tsv`; `verify_batch.py`
validates every unified `read_count` and `clone_fraction` row as finite,
non-negative and (for fractions) at most 1 before fraction-sum checks, skips
invalid values in per-chain log-fraction comparisons, and never crashes on a
legacy/malformed unified table: conservation still runs for malformed numeric
values, while invalid UTF-8/CSV or unreadable unified tables produce a
structured failing report (conservation marked unreadable) so normal verify,
`--json` and `--print-ok-count` all emit structured output without a traceback
(`test/verify_batch_zero_clone_selftest.py` and
`test/standardize_clonotypes_selftest.py` cover populated/missing/one-missing
natives, malformed headers, whole-file NUL/binary body fields, invalid UTF-8,
consensus_count NUL end-to-end, multi-row negative/compensating fractions,
malformed/unreadable unified tables, CLI JSON, and source mutations reverting
the old helpers).
The driver additionally cancels leftover jobs from a previous generation and
an output-count guard turns `rc=0` with missing samples into a retry. Details
and the upstream analysis: `docs/oxoflow_issue_cluster_backend.md`,
`docs/oxoflow_issue_cluster_status.md`.

## Validation record

Live-test evidence (every rule completed, exit 0, report snapshot) is recorded in
`docs/t1_cluster_validation.md`; the rating field in `metadata.json` stays
"community" until the catalogue team reviews it.

- `docs/phase4_validation.md` — per-sample cross-method agreement (Jaccard /
  Spearman / Pearson) and the literature conformance audit.
- `docs/t1_cluster_validation.md` — cluster-backend end-to-end validation,
  including an independent read-only re-verification of every output.

## Licence / data

TCGA data are controlled-access; do not redistribute BAMs. Code is released
for academic reuse; MiXCR requires its own academic licence.
