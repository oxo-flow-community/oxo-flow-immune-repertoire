# oxo-flow-immune-repertoire — TCGA bulk RNA-seq TCR/BCR immune repertoire (MiXCR + TRUST4)

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-immune-repertoire-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-immune-repertoire-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> Part of the [oxo-flow-community](https://github.com/oxo-flow-community) pipeline catalogue.

A reproducible, oxo-flow-driven pipeline that extracts TCR/BCR clonotypes from
bulk RNA-seq BAMs with two independent callers (MiXCR and TRUST4), normalizes
both into one per-sample clonotype table, and computes cohort-level repertoire
QC metrics.

## Contents

- [What it does](#what-it-does)
- [Requirements](#requirements)
- [Installation and setup](#installation-and-setup)
- [Quick start (bundled fixture)](#quick-start-bundled-fixture)
- [Running on your own data](#running-on-your-own-data)
- [Input manifests](#input-manifests)
- [Configure for your data](#configure-for-your-data)
- [Outputs](#outputs)
- [Reruns, zero-clone samples and crash safety](#reruns-zero-clone-samples-and-crash-safety)
- [Cohort QC metrics](#cohort-qc-metrics)
- [Production Slurm layout (optional)](#production-slurm-layout-optional)
- [Test](#test)
- [Troubleshooting and limitations](#troubleshooting-and-limitations)
- [Documentation](#documentation)
- [License and data](#license-and-data)

## What it does

```
Genomic BAM only (one BAM per sample)
   │
   ├── mixcr        MiXCR rna-seq preset → per-chain clones merged with a chain column
   ├── trust4       TRUST4 de novo assembly → AIRR table + native CDR3/report tables
   ├── standardize  both tools → one 15-column unified table (per-chain clone fractions)
   └── cleanup      validate the unified table and remove per-sample scratch
```

All four rules are default steps. The pipeline consumes the **genomic** BAM
only: the GDC chimeric BAM is a subset of the genomic BAM, so including both
double-counts reads. Per-sample outputs are written under
`results/{cancer_type}/{barcode_12}/{sample}/`; `logs/` holds rule logs and
`qc/sample_metrics.tsv` is produced by the separate `qc_metrics.oxoflow`
workflow.

Two workflow shapes are provided:

| Workflow | Use |
|---|---|
| `main.oxoflow` | Local/example shape with a bundled tiny fixture BAM and an inline sample group. Use it to validate the install and learn the inputs. |
| `shard.oxoflow` | Production shape driven by per-shard manifests (`manifests/metadata.tsv`, `manifests/groups.tsv`); optional Slurm operation. |
| `qc_metrics.oxoflow` | Cohort aggregation after per-sample outputs exist. |
| `setup.oxoflow` | Provisions the pixi environment and verifies MiXCR, TRUST4 and samtools. |

## Requirements

- **Linux x86_64** for the pinned environment (`pixi.toml` and `pixi.lock`
  resolve `linux-64`).
- **oxo-flow >= 0.36.1** (`min_version` in the workflows; tested and
  CI-pinned at v0.36.1).
- **pixi** on `PATH` to provision the pinned tool environment.
- **MiXCR 4.7.0 academic licence**: `~/.config/tcga-mixcr/env` (mode 0600)
  defines `MI_LICENSE` (or `MI_LICENSE_FILE` pointing to a key file) and the
  required companion setting `export MAX_MEMORY_OVERRIDE=12000` (see
  [step 3](#3-create-the-mixcr-licence-environment-file)).
- **TRUST4 references** (not committed): `reference/trust4/hg38_bcrtcr.fa` and
  `reference/trust4/human_IMGT+C.fa`; the setup section gives pinned public
  URLs and md5 checksums.
- **Compute/memory** (defaults): 4 threads per rule; `main.oxoflow` allocates
  64 GB for `mixcr` and 24 GB for `trust4`; `shard.oxoflow` uses 64 GB for
  both. Adjust `resources` (and `-Xmx40g` for MiXCR) for your data.
- **Slurm** (`sbatch`/`squeue`/`scancel`) and a Slurm profile are only needed
  for the optional production `shard.oxoflow` layout; the fixture run is local.

Pinned toolchain in `pixi.toml` / `pixi.lock`: `mixcr 4.7.0`,
`trust4 1.1.5`, `samtools 1.25`, `python 3.12.16` (plus their full linux-64
closure).

## Installation and setup

Run these commands from the repository root.

### 1. Install oxo-flow

Tested with **oxo-flow v0.36.1** (pinned, with SHA-256, in CI and below).
Release binary for Linux x86_64:

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
echo "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.36.1
```

Alternatively, `conda install -c bioconda oxo-flow-cli` (the package may lag
behind releases; verify `oxo-flow --version` is >= 0.36.1). Binaries for other
platforms are on the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow and install pixi

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-immune-repertoire.git
cd oxo-flow-immune-repertoire
# Install pixi if it is not already on PATH (see https://pixi.sh for options):
curl -fsSL https://pixi.sh/install.sh | bash
pixi --version
```

### 3. Create the MiXCR licence environment file

The per-sample rules in `main.oxoflow` and `shard.oxoflow` source
`$HOME/.config/tcga-mixcr/env` in their shell prelude (and fail with
`license env missing` if the file is absent); `setup.oxoflow` also requires the
file to be non-empty and to declare `MI_LICENSE` or `MI_LICENSE_FILE`.
`qc_metrics.oxoflow` only aggregates cohort tables and does **not** read the
licence file. Create it with shell `export` syntax and mode `0600`:

```bash
mkdir -p "$HOME/.config/tcga-mixcr"
cat > "$HOME/.config/tcga-mixcr/env" <<'EOF'
export MI_LICENSE='your-mixcr-license-key'
export MAX_MEMORY_OVERRIDE=12000
EOF
chmod 600 "$HOME/.config/tcga-mixcr/env"
```

`MAX_MEMORY_OVERRIDE=12000` is required for reliable MiXCR runs. The MiXCR
launcher spawns child step JVMs without their own `-Xmx` and derives their heap
from `MemFree`; page cache from concurrent BAM readers can drive `MemFree`
toward zero (observed collapse to ~1.95 GB and repeated restarts from `align`).
The override pins every launcher-spawned step JVM to the launcher's own 12 GB
default ceiling, while the top-level `mixcr -Xmx40g analyze` argument still
wins for that JVM. For an existing env file, append it idempotently with:

```bash
bash scripts/set_mixcr_mem_override.sh          # add the export if missing
bash scripts/set_mixcr_mem_override.sh --check  # verify it is present
```

`test/mixcr_mem_override_selftest.sh` checks both the heap pinning and that the
env file exports the setting; it skips cleanly when no MiXCR launcher is
installed (for example on CI).

MiXCR accepts either `MI_LICENSE` (the key string) or `MI_LICENSE_FILE` (a path
to a file containing the key). Never commit this file or a licence key. If you
keep the licence file elsewhere, edit the `shell_prelude` path in
`main.oxoflow`, `shard.oxoflow` and `setup.oxoflow` (keep all three in sync);
`qc_metrics.oxoflow` has no licence prelude to edit.

### 4. Stage the TRUST4 reference FASTAs

The default `[config]` paths are `reference/trust4/hg38_bcrtcr.fa` and
`reference/trust4/human_IMGT+C.fa`. Download them from public upstream
snapshots and verify their md5 checksums:

```bash
mkdir -p reference/trust4
curl -fL -o reference/trust4/hg38_bcrtcr.fa \
  https://raw.githubusercontent.com/liulab-dfci/TRUST4/286335cc75e33de1d50452eb7eb2801aaac9028b/hg38_bcrtcr.fa
curl -fL -o "reference/trust4/human_IMGT+C.fa" \
  "https://raw.githubusercontent.com/liulab-dfci/TRUST4/7083058bbf9ecbe61b57cf029df657389909185e/human_IMGT%2BC.fa"
md5sum reference/trust4/hg38_bcrtcr.fa "reference/trust4/human_IMGT+C.fa"
# expect:
# 236a217dd8ac72d6861ab940a16e7d56  reference/trust4/hg38_bcrtcr.fa
# 5511c50f1ac3bbeecd6fd607865a3b14  reference/trust4/human_IMGT+C.fa
```

On macOS use `md5` instead of `md5sum`. To keep the FASTAs elsewhere, override
`trust4_bcrtcr_fa` and `trust4_imgt_fa` (see
[Configure for your data](#configure-for-your-data)) or edit `[config]` in
both workflow shapes.

### 5. Bootstrap and verify the environment

`setup.oxoflow` provisions the pixi environment from `pixi.toml` +
`pixi.lock` and verifies the three tools. The three tool-probe rules
(`verify_mixcr`, `verify_samtools`, `verify_trust4`) each run under
`set -euo pipefail` with an explicit `command -v` check and require
non-empty output, so a missing or broken tool makes the rule (and the setup
run) exit non-zero instead of logging "command not found" as a success.
`verify_mixcr` runs both `mixcr -v` and `mixcr --help` (which validates the
licence). `verify_summary` runs no `command -v` check of its own — it
aggregates the already-validated probe files and refuses to aggregate
missing or empty ones:

```bash
oxo-flow validate setup.oxoflow
oxo-flow dry-run setup.oxoflow
oxo-flow run setup.oxoflow -j 4 --provenance
cat logs/verify_summary.txt
```

If you prefer to provision manually, run `pixi install` in the repository root
(the engine's pixi backend uses the same manifest and lock file).

## Quick start (bundled fixture)

The fixture commands still require the licence file and TRUST4 reference
FASTAs from the setup section; the fixture is a tiny public BAM, not a
replacement for the reference files. No Slurm installation is required for
this local shape.

```bash
# 1. Validate the workflow and preview the plan (fast; no tools executed)
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow

# 2. Run all four rules on the bundled fixture BAM
oxo-flow run main.oxoflow -j 2 --provenance
```

Expected outputs are under
`results/TEST/FIXTURE-AA-0001/00000000-0000-0000-0000-000000000001/`
(sample id and barcodes come from `test/fixtures/metadata.tsv`). Because the
fixture BAM is tiny, a sample may legitimately produce zero clonotypes; the
workflow then writes header-only tables and records the sample rather than
failing (see [Reruns, zero-clone samples and crash safety](#reruns-zero-clone-samples-and-crash-safety)).

To inspect the exact tool commands, see `main.oxoflow` and the output/log files.

## Running on your own data

Checklist for a local `main.oxoflow` run:

1. **Prepare BAMs**: one genomic RNA-seq BAM per sample. Do not pass the
   chimeric BAM (it is a subset of the genomic BAM). Paths may be absolute or
   relative to the directory containing the workflow file (the repository /
   project root), not the directory you invoke `oxo-flow` from.
2. **Create the manifest**: copy `test/fixtures/metadata.tsv` or
   `manifests/metadata.tsv` and fill the columns described in
   [Input manifests](#input-manifests). Each sample needs a unique `sample`
   ID, the sample barcode (`barcode_28`; 28 characters for TCGA rows — the
   bundled fixture uses a longer synthetic prefix), derived `barcode_15` and
   `barcode_12`, a `cancer_type`, and `bam_genomic`.
3. **Point the workflow at it**: in `main.oxoflow`, set `metadata_file` to
   your manifest and update the inline `[[sample_groups]]` sample list to the
   same sample IDs. (For the production shape, `shard.oxoflow` reads
   `metadata_file = "manifests/metadata.tsv"` and
   `sample_groups_file = "manifests/groups.tsv"`.)
4. **Set references and resources**: keep the TRUST4 references at the default
   paths or pass `trust4_bcrtcr_fa=...` / `trust4_imgt_fa=...`; edit rule
   `resources` (threads/memory) and `-Xmx40g` if your BAMs or node need
   different limits. The defaults are sized for TCGA-scale BAMs.
5. **Validate and run**:

   ```bash
   oxo-flow validate main.oxoflow
   oxo-flow dry-run main.oxoflow
   oxo-flow run main.oxoflow -j 2 --provenance
   ```

6. **Aggregate QC** after samples finish (with `--rerun` so an existing table
   is recomputed):

   ```bash
   oxo-flow run qc_metrics.oxoflow -j 1 --rerun
   ```

For repeated or cohort runs, use `shard.oxoflow` with per-shard manifests and
(optionally) the Slurm layout below. Do not mix archived tables from an earlier
workflow generation into a new cohort without stratifying — see
`docs/metrics_reference.md` (`mixcr_generation`, `chimeric_analyzed`).

## Input manifests

Both shapes use tab-separated files with a header row. Values are substituted
into rule shells and output paths through `{meta.<column>}` placeholders.

### `metadata.tsv`

| Column | Required | Meaning / use |
|---|---|---|
| `sample` | yes | Unique sample identifier; must match the sample listed in the group definition. Used in `{sample}` output paths and log names. Avoid path separators and `..`. |
| `barcode_28` | yes | Full sample barcode; prefix for per-sample output filenames. 28 characters for TCGA rows (7 dash-separated fields); synthetic fixture IDs are longer. |
| `barcode_15` | yes | Participant-to-sample barcode (first 4 fields, including the vial letter appended to the sample code); 16 characters in the shipped TCGA manifests. The column name reflects the 15-character four-field barcode without the vial letter. Recorded in the unified table. |
| `barcode_12` | yes | Participant barcode (first 3 fields; 12 characters for TCGA rows); directory component under `results/{cancer_type}/`. |
| `cancer_type` | yes | Cancer/cohort label; directory component under `results/` (for example `COAD`, `TEST`). |
| `bam_genomic` | yes | Path to the genomic BAM passed to MiXCR, TRUST4 and samtools. |
| `disk` | no | Source-disk label retained from the TCGA workflow; not used for computation. |
| `bam_chimeric` | no | Path recorded for provenance; **not** consumed by the rules (the genomic BAM only is analysed). |
| `has_chimeric` | no | 0/1 flag used by `sample_metrics.py` for the `has_chimeric` / `chimeric_analyzed` columns. |
| `file_size_bytes` | no | BAM size in bytes; used for `bam_size_gb`. All shipped manifests (including `manifests/metadata.tsv` for shards) include this column; if it is absent, blank or non-numeric, `sample_metrics.py` falls back to `stat` of `bam_genomic`. |

Minimal example row (fixture shape; replace with your own paths and IDs):

```tsv
sample	barcode_28	barcode_15	barcode_12	cancer_type	disk	bam_genomic	bam_chimeric	has_chimeric	file_size_bytes
00000000-0000-0000-0000-000000000001	FIXTURE-AA-0001-01A-01R-0000-01	FIXTURE-AA-0001-01A	FIXTURE-AA-0001	TEST	local	test/fixtures/example.bam		0	70422
```

Production example header in `manifests/metadata.tsv` uses the same columns;
`manifests/test_samples_metadata.tsv` is an additional example set. Lengths
follow the prefix: TCGA rows in `manifests/metadata.tsv` have
28/16/12-character `barcode_28`/`barcode_15`/`barcode_12` values (e.g.
`TCGA-AA-3696-01A`), while the bundled fixture row is 31/19/15 characters
because the synthetic `FIXTURE` prefix replaces the 4-character `TCGA`
project code.

### `groups.tsv` and `[[sample_groups]]`

- **Local shape (`main.oxoflow`)**: the sample list is the inline
  `[[sample_groups]]` table (`name = "test"`, `samples = [...]`). It must
  contain the `sample` IDs present in `metadata_file`. `test/fixtures/groups.tsv`
  mirrors the same group in sheet form for helper scripts.
- **Production shape (`shard.oxoflow`)**: `sample_groups_file = "manifests/groups.tsv"`
  supplies the groups. The TSV has `name` and `samples`, with `samples` as a
  comma-separated list of sample IDs:

```tsv
name	samples
shard1	643bb711-7302-4ba7-bd39-cb0e4d9c2377,0d373d8e-2507-4d88-8e19-d3f7b66955b4
```

The `metadata_file` defines one row per sample; the group table selects and
groups the samples that oxo-flow expands. Validate after editing:

```bash
oxo-flow validate shard.oxoflow
oxo-flow dry-run shard.oxoflow
```

## Configure for your data

| Where | Key / constant | Default | Change for your data? |
|---|---|---|---|
| `main.oxoflow` | `metadata_file` | `test/fixtures/metadata.tsv` | Yes — point at your manifest. |
| `main.oxoflow` | `[[sample_groups]]` `samples` | fixture UUID | Yes — list your sample IDs. |
| `shard.oxoflow` | `metadata_file`, `sample_groups_file` | `manifests/metadata.tsv`, `manifests/groups.tsv` | Yes — use per-shard manifests. |
| both workflows | `[config] trust4_bcrtcr_fa`, `trust4_imgt_fa` | `reference/trust4/hg38_bcrtcr.fa`, `reference/trust4/human_IMGT+C.fa` | Override via CLI (`trust4_bcrtcr_fa=/path/...`) or edit `[config]`. |
| `[defaults]` | `environment = { pixi = "pixi.toml" }` | `pixi.toml` + `pixi.lock` | Edit pins only with a relock (`pixi lock`); linux-64 closure. |
| `[defaults]` | `shell_prelude` | sources `$HOME/.config/tcga-mixcr/env` in main/shard/setup; `qc_metrics` uses `set -euo pipefail` only | Set the env file (mode 0600); edit the path only if you move it, keeping main/shard/setup in sync. |
| licence env file | `$HOME/.config/tcga-mixcr/env` | `MI_LICENSE` (or `MI_LICENSE_FILE`) and `export MAX_MEMORY_OVERRIDE=12000` | Required for MiXCR; keep mode 0600; `scripts/set_mixcr_mem_override.sh` appends the override idempotently. |
| `[engine]` | `dispatch_order` | `"sample"` | Leave as `sample`; requires oxo-flow >= 0.31.0 and must match between main/shard. |
| `mixcr` rule | `resources = { threads = 4, memory = "64G" }`, `-Xmx40g` | 4 threads, 64G, 40G heap | Lower for smaller data/nodes, or raise for larger BAMs; keep heap + BAM cache within the memory limit. |
| `trust4` rule | `resources = { threads = 4, memory = "24G" }` in main, `64G` in shard | main 24G; shard 64G | Set per node/data; immune-rich samples may need 64G. |
| `standardize` / `cleanup` | `resources` | 1 thread, 4G / 1G | Usually unchanged. |
| output templates | `results/{meta.cancer_type}/{meta.barcode_12}/{sample}/...` | fixed path | Edit output templates consistently in both shapes (and QC layout expectations) if you need another tree. |
| `qc_metrics.oxoflow` | `[config] results_roots`, `manifests` | `[]` (auto-discover) | Set both lists to space/comma-separated paths for a custom tree, or leave both empty. |
| `setup.oxoflow` | tool probes | fail-closed MiXCR/samtools/TRUST4 checks (non-empty output; a missing tool fails the rule) | Run after installing the licence and pixi to confirm the environment. |
| `pixi.toml` / `pixi.lock` | tool versions and platforms | `mixcr 4.7.0`, `trust4 1.1.5`, `samtools 1.25`, `python 3.12.16`; linux-64 | Only change with a deliberate version bump and relock. |

## Outputs

Per-sample layout after a successful run:

```
results/{cancer_type}/{barcode_12}/{sample}/
├── {barcode_28}.mixcr.clones.tsv       # MiXCR clones, all chains + `chain` column
├── {barcode_28}.mixcr.qc.json          # MiXCR QC report (`[]` for zero-clonotype samples)
├── {barcode_28}.mixcr.readinfo.tsv     # sample, read length, paired/single layout, flag
├── {barcode_28}.mixcr.done             # completion sentinel (generation parameters)
├── {barcode_28}.trust4_airr.tsv        # TRUST4 AIRR table (canonical header when empty)
├── {barcode_28}.trust4_cdr3.out        # TRUST4 native CDR3 output
├── {barcode_28}.trust4_report.tsv      # TRUST4 native report
├── {barcode_28}.trust4.done            # completion sentinel
├── {barcode_28}.unified.tsv            # 15-column unified MiXCR + TRUST4 table
├── {barcode_28}.unified.done           # completion sentinel
└── {barcode_28}.tmp_cleaned            # cleanup sentinel (scratch removed)
logs/{sample}.{rule}.log                # per-rule logs
qc/sample_metrics.tsv                   # after qc_metrics.oxoflow
tmp/{sample}/{mixcr,trust4}/            # rule scratch, removed by the rules
```

The unified table has 15 columns: `barcode_28`, `barcode_15`, `barcode_12`,
`cancer_type`, `tool`, `chain`, `cdr3_nt`, `cdr3_aa`, `v_gene`, `j_gene`,
`c_gene`, `read_count`, `clone_fraction`, `clone_count`, `count_unit`.
`read_count` is in the tool's own unit (MiXCR read pairs vs TRUST4 reads), so
compare tools with `clone_fraction`, not raw `read_count`. See
`docs/metrics_reference.md` for the schema and QC column dictionary.

All declared outputs are default; there are no optional/gated computation
rules in `main.oxoflow`/`shard.oxoflow`. `qc_metrics.oxoflow` is a separate
workflow and writes `qc/sample_metrics.tsv` (about 70+ columns).

## Reruns, zero-clone samples and crash safety

- **Completion sentinels**: oxo-flow treats existing declared outputs as
  completion, so every rule writes a `.done` (or `.tmp_cleaned`) sentinel as
  its last action. "All outputs exist" therefore means the rule finished, not
  merely started.
- **Stale outputs**: each rule removes its completion sentinel before running;
  `mixcr` and `trust4` also clear their rule-scoped partial outputs/scratch,
  `standardize` writes `unified.tsv` atomically (a failed rerun keeps the
  previous table but its sentinel is gone, so it cannot look complete), and
  `qc_metrics` removes its previous table/temp before recomputing. Force
  recomputation with `--rerun` after editing a rule, workflow input or
  `scripts/sample_metrics.py`; use a fresh working directory if a run was
  interrupted in an unexpected state.
- **Zero-clone samples are valid biology**: when MiXCR or TRUST4 assembles no
  clonotypes, the rules write header-only tables (plus empty native files for
  TRUST4) and a warning in the log. `verify_batch.py` accepts a header-only
  TRUST4 AIRR table only with the exact canonical header and empty native
  outputs, and validates unified read counts/fractions fail-closed.
- **Scratch isolation**: each rule uses `tmp/{sample}/{rule}` under the
  project (never `/tmp`) and removes it on completion; `cleanup` validates the
  sample name before removing `tmp/{sample}` and keeps scratch if the unified
  header is invalid.
- **No `depends_on` barrier**: dependencies are inferred per sample from
  input/output templates; do not add rule-wide `depends_on`, which would make
  all samples wait for one failed sample.

## Cohort QC metrics

`qc_metrics.oxoflow` aggregates completed per-sample `unified.tsv` tables into
`qc/sample_metrics.tsv` (one row per sample; ~70+ columns covering library
size, immune content, clonality/Gini, rarefied diversity, chain composition,
TCR/BCR-specific metrics, read layout, provenance and count units).

```bash
oxo-flow run qc_metrics.oxoflow -j 1 --rerun
```

With the default empty config it auto-discovers `shards/shard*/results`
(production layout, using each shard's `manifests/metadata.tsv`) or a
`results/` tree (main layout). For another tree, set both config keys:

```bash
oxo-flow run qc_metrics.oxoflow -j 1 --rerun \
  results_roots=/path/to/resultsA,/path/to/resultsB \
  manifests=/path/to/resultsA/metadata.tsv,/path/to/resultsB/metadata.tsv
```

`--rerun` is required because the output exists check would otherwise skip
the rule after `scripts/sample_metrics.py` or the input samples change. For
the column dictionary, thresholds (`docs/metrics_reference.md` §2a) and
TCR/BCR interpretation guidance, read `docs/metrics_reference.md`.

## Production Slurm layout (optional)

If you run a cohort through Slurm, `shard.oxoflow` uses
`manifests/metadata.tsv` + `manifests/groups.tsv` and one working directory
per shard (for example `shards/shard1/`, `shards/shard2/`, ...), each with
`manifests/`, `scripts/`, `pixi.toml`, `pixi.lock`, `reference/`, `logs/`,
`results/` and `tmp/`. A Slurm profile (`profiles/slurm.toml`, created by your
deployment or `scripts/cutover_cluster_backend.sh --apply`) supplies the
scheduler settings. The original deployment used several per-node shards;
the workflow shape works with any number of shard directories.

```bash
# NODES is required: the N-th node name runs shard N (use your site-specific
# node names). Preview first by omitting --apply.
NODES="<NODE_A> <NODE_B> <NODE_C> <NODE_D>"
export NODES
# Deploy/refresh the shard workflows and profiles, then start drivers as the
# job owner (never start a driver from a root shell; its HOME has no pixi).
bash scripts/cutover_cluster_backend.sh --apply
bash scripts/restart_drivers.sh
python3 scripts/shards_status.py
```

Operational helpers (optional; inspect and adapt scripts for your site before
use):

| Script | Purpose |
|---|---|
| `scripts/restart_drivers.sh` | Launch all shard drivers as the shard owner. |
| `scripts/shards_status.py` | Summarize shard progress and expected outputs. |
| `scripts/progress_probe.sh` | Stall detection (driver heartbeat, long PENDING, idle shard, disk, D-state); set `NODES`/`SHARDS`; run from cron every 15 min. |
| `scripts/heal_failed_samples.py` | Turn a `verify_batch` failure into a targeted re-run (dry-run by default; `--apply` removes the broken stage's sentinel). |
| `scripts/merge_all_samples.py` | Merge unified tables across shard result trees (`--results-root` repeatable). |
| `scripts/cleanup_trust4_annot.sh` | Reclaim TRUST4 `*_annot.fa` leftovers (dry-run by default). |
| `scripts/cutover_cluster_backend.sh` | Deploy/refresh shard workflow copies and `profiles/slurm.toml` (dry-run by default; `--apply` writes; requires `NODES`, N-th name runs shard N). |
| `scripts/cluster_health_probe.sh`, `scripts/fan_thermal_probe.sh`, `scripts/watch_node_mixcr_cpu.sh` | Site-specific node health/CPU probes; inspect before use. |

`scripts/watchdog_drivers.sh` expects `BAM_ROOT` (the BAM export mount) in its
environment and refuses to relaunch while that path is unreadable. Driver and
cluster details are in `docs/internal/` for maintainers.

## Test

`./test/run.sh` is the acceptance gate; it validates and lints all four
shipped workflows (`main.oxoflow`, `shard.oxoflow`, `setup.oxoflow`,
`qc_metrics.oxoflow`), dry-runs `main.oxoflow`, `shard.oxoflow` and
`setup.oxoflow`, and runs a small `qc_metrics` dry-run + engine smoke test in a
temporary copy without a pixi environment:

```bash
OXO=oxo-flow ./test/run.sh
```

CI runs that gate plus every self-test under `test/` on oxo-flow v0.36.1
(Python 3.11+ is needed for `tomllib`):

- `test/rule_shells_selftest.py` — boundary-stub execution of every rule
  shell (main, shard, setup present/missing-tool fail-closed cases, and
  qc_metrics), zero-clone/failure/rerun branches, workflow parity and mutation
  revert checks.
- `test/pins_metadata_selftest.py` — exact pixi pins, lock file, metadata,
  README and CI checks.
- `test/standardize_clonotypes_selftest.py`, `test/verify_batch_selftest.sh`,
  `test/verify_batch_zero_clone_selftest.py`,
  `test/verify_batch_audit_selftest.py`, `test/sample_metrics_selftest.py`,
  `test/merge_all_samples_selftest.py`,
  `test/python_mutations_selftest.py`, `test/mixcr_mem_override_selftest.sh` —
  standardizer, verifier, metrics, merge and mutation coverage.
  `test/mixcr_mem_override_selftest.sh` skips cleanly when no MiXCR launcher is
  installed (for example on CI); on the cluster it also requires the env file
  from step 3 to export `MAX_MEMORY_OVERRIDE=12000`.
- `test/sample_type_codes_selftest.py` — consistency guard pinning every TCGA
  sample-type label in `docs/metrics_reference.md` and
  `manifests/sample_type_distribution.txt` (and the canonical mirror
  `docs/tcga_sample_type_codes.tsv`) to the GDC sample type code table, with
  mutation checks that re-introduced legacy mislabels fail.
- `test/cutover_cluster_backend_selftest.py` — `cutover_cluster_backend.sh`
  fails closed when `NODES` names fewer nodes than requested shards, and
  writes the correct `--nodelist` per shard otherwise (isolated temp tree,
  stub `oxo-flow`/`md5sum`).

Run an individual test with `python3 -I test/<name>.py` (or
`bash test/<name>.sh`). The local tests use isolated fixture/stub data; they
do not substitute for a real cohort run.

## Troubleshooting and limitations

| Symptom | Cause / fix |
|---|---|
| `license env missing` | Create `$HOME/.config/tcga-mixcr/env` with `export MI_LICENSE='...'` (or `MI_LICENSE_FILE`), `export MAX_MEMORY_OVERRIDE=12000`, and `chmod 600` it. |
| MiXCR restarts from `align` / step heap near 1.95 GB | Page cache starved `MemFree` and the launcher derived child step-JVM heap from it; add `export MAX_MEMORY_OVERRIDE=12000` to the env file (`scripts/set_mixcr_mem_override.sh`). |
| `pixi: command not found` | Install pixi and ensure it is on `PATH` for the shell/user running oxo-flow; running a driver from a root shell often loses `PATH`. |
| `run-trust4` cannot open reference FASTA | Stage `reference/trust4/hg38_bcrtcr.fa` and `human_IMGT+C.fa` with the checksums above, or set `trust4_bcrtcr_fa` / `trust4_imgt_fa`. |
| Sample fails or is missing from plan | Check that `metadata_file` contains the sample, that `[[sample_groups]]` (main) or `groups.tsv` (shard) lists the same `sample` ID, and that all required manifest columns are non-empty. |
| Rerun skipped or stale results reused | Use `--rerun`; the engine skips when declared outputs exist. If the tree is inconsistent, start from a fresh workdir. |
| Zero clonotypes / empty tables | Expected for low-immune or tiny fixture samples; inspect `logs/{sample}.mixcr.log` and `.trust4.log` for the warning. Header-only AIRR/unified tables are valid. |
| `pixi.lock` mismatch or wrong platform | The committed lock is linux-64; on another platform rebuild the lock only if your toolchain supports it, or run in a Linux container/host. |
| Out of memory on `mixcr`/`trust4` | Increase the rule's `memory` and ensure `-Xmx40g` fits alongside BAM page cache; `shard.oxoflow` defaults TRUST4 to 64G for immune-rich samples. |
| `qc_metrics` reports no roots/manifests | Run from the repo root over `results/` or `shards/shard*/results`, or set both `results_roots=` and `manifests=` config overrides. |
| `cleanup` refuses an unsafe sample name | Use sample IDs made of letters, digits, `.`, `_`, `-` only (no `/`, `..`, leading dot/dash). |
| Wrong chain or unexpected non-productive rows | Read the raw-table facts and provenance notes in `docs/metrics_reference.md`; use `is_productive()`-equivalent filtering for amino-acid analyses. |

**Honest scope:** the workflows are tested with isolated fixture/stub suites
and a CI-pinned engine on linux-64; full-scale reference downloads and
production cohort data are deliberately not part of the repository. The
`main.oxoflow` fixture run exercises all four default rules end-to-end once
the licence and TRUST4 references are staged, while `shard.oxoflow` adds the
Slurm/manifest deployment path. No optional/gated scientific branch is
silently claimed as verified: each branch and failure/rerun path (including
`setup.oxoflow` failing closed when a tool is missing) is exercised by the
self-tests listed above.

## Documentation

- [`docs/METHODS.md`](docs/METHODS.md) — methodological basis, input
  specifics, unified schema and validation strategy.
- [`docs/metrics_reference.md`](docs/metrics_reference.md) — the
  `qc/sample_metrics.tsv` identity/provenance fields, metric column families,
  thresholds and downstream usage.
- [`docs/scientific_rationale.md`](docs/scientific_rationale.md) — literature
  evidence, parameter provenance and corrected assumptions (English).
- [`docs/sources.tsv`](docs/sources.tsv) and [`docs/parameters/`](docs/parameters/)
  — source citations and expanded MiXCR/TRUST4 parameter records.
- [`test/fixtures/README.md`](test/fixtures/README.md) — fixture provenance and
  checksum.
- [`docs/internal/`](docs/internal/README.md) — maintainer history: upstream
  issue drafts, validation records and the site-parameterized cutover runbook.
- [`AGENTS.md`](AGENTS.md) — contributor/automation invariants (storage,
  schemas, QC thresholds, troubleshooting).

## License and data

- **Code**: this repository is licensed under the [Apache License 2.0](LICENSE).
- **TCGA data**: TCGA BAMs are controlled-access data; do not redistribute
  them. Obtain access through the appropriate NIH/dbGaP process.
- **MiXCR**: requires a separate academic licence from MiXCR; keep its key
  local and out of the repository.
- **TRUST4 references and fixture**: TRUST4 reference FASTAs are downloaded
  from the public upstream repository under its terms; the bundled fixture
  BAM is MIT-licensed (see [`test/fixtures/README.md`](test/fixtures/README.md)).
