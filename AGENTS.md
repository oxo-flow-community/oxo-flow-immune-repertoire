# AGENTS.md — contributor and automation notes

This file records the invariants that the workflow code and public docs rely
on: storage rules, schema invariants, the optional cluster shape, QC
thresholds and troubleshooting. Site-specific hosts, paths, accounts and
incident logs are deliberately excluded.

## 1. Project shape

- Input: GDC harmonized RNA-seq BAMs. Use the **genomic** BAM only; the
  chimeric BAM is a subset of it, and passing both double-counts reads.
- Tools: MiXCR 4.7 (`rna-seq` preset), TRUST4 1.1.5 (default mode) and
  samtools 1.25, pinned exactly in `pixi.toml` + `pixi.lock`.
- Rules: `mixcr -> trust4 -> standardize -> cleanup`; outputs under
  `results/{cancer}/{barcode_12}/{sample}/`.
- Every rule declares a **sentinel written last** (`.mixcr.done`,
  `.trust4.done`, `.unified.done`, `.tmp_cleaned`); "all outputs exist" then
  means "the rule finished". The engine's skip test is output existence.

## 1.3 Storage and TMPDIR

- All scratch lives under the project: `TMPDIR=$PWD/tmp/{sample}/{rule}`.
  Never use `/tmp`: a 70 GB root filesystem can fill with one large BAM and
  drain the node.
- Give each rule its own subdirectory (rules for the same sample can run
  concurrently) and delete it at the end of that rule.
- Long-term artifacts are the per-sample tables and the MiXCR intermediates;
  they are the expensive part to regenerate.

## 1.3a Cleanup

The `cleanup` rule removes the per-sample scratch directory after
`standardize`. Keep it dependent on the unified sentinel so it never deletes a
running rule's scratch.

## 2.2 Remote-shell safety

Long remote commands must be script files that log their own progress, not
inline one-liners: a dropped SSH/NAT session can kill a half-run command with
no record. Gate every success echo on real success, and keep stderr visible on
launch-critical commands.

## 3.3 TRUST4

- `-b` is a single value; the wrapper reads only the first one. The chimeric
  BAM is a subset of the genomic BAM — never pass both.
- `--repseq` is for targeted, non-UMI TCR/BCR-seq, not unselected bulk
  RNA-seq.
- `--abnormalUnmapFlag` is required for GDC-style BAMs (non-standard flag
  conventions).
- Parse `*_airr.tsv`, not `trust_cdr3.out`: the native layout changes between
  versions.

## 4.4 External comparison data

The Zenodo TRUST4 pan-TCGA de-identified report is useful for aggregate
comparison only. Its IDs (`ACC_0`, `BRCA_123`, ...) cannot be mapped to TCGA
barcodes, so no sample-level comparison is valid.

## 5.3 Unified schema

15 columns: `barcode_28`, `barcode_15`, `barcode_12`, `cancer_type`, `tool`,
`chain`, `cdr3_nt`, `cdr3_aa`, `v_gene`, `j_gene`, `c_gene`, `read_count`,
`clone_fraction`, `clone_count`, `count_unit`.

- `read_count` is **not** a common unit: MiXCR counts read pairs, TRUST4
  counts reads. Never sum or compare it across tools; use `clone_fraction`.
- `clone_fraction` is normalized per `(tool, chain)`; do not sum across
  chains.
- `standardize_clonotypes.py` is the single writer of this schema;
  `verify_batch.py` deliberately reuses its parser so the check tests the
  pipeline, not a re-implementation.

## 5.4 Cluster backend

- Production runs `oxo-flow run shard.oxoflow --profile slurm`, one working
  directory per shard.
- Start drivers with `scripts/restart_drivers.sh`, which drops privileges to
  the shard owner. Never start a driver from a root shell: `$HOME=/root` has
  no `pixi` and every rule fails with `pixi: command not found`.
- A shard that reaches its expected count writes `logs/.shardN_complete`;
  the watchdog does not relaunch it. A driver start clears that marker.
- When verification fails, the driver writes `logs/verify_shardN.tsv`;
  `scripts/heal_failed_samples.py` turns the failure into a targeted re-run.

## 7. QC metrics and thresholds

### 7.1 Per-sample metrics and thresholds

The single source of truth is `docs/metrics_reference.md` §2a:

- "has BCR repertoire": `mixcr_IGH_cdr3_reads >= 50`
- "has TCR repertoire": `mixcr_TRB_cdr3_reads >= 20`
- effective depth for diversity: `mixcr_cdr3_reads >= 1,000` (rarefaction)
- lineage-specific statements use the per-chain columns, never the pooled
  `mixcr_clonality` (Ig dominates the pool).

`clonality = 1 - H / ln S`; report TCR results as population-level summaries,
BCR results per sample. Always carry `total_reads`, `cdr3_frac`,
`read_layout`, `read_length` and `sample_type` as covariates.

## 8.1 MiXCR license

MiXCR 4.x reads `MI_LICENSE` (the key string) or `MI_LICENSE_FILE` (a path),
not `MIXCR_LICENSE`. Keep it in `~/.config/tcga-mixcr/env` (mode 600) and
never commit it. `mixcr --help` checks the license; `mixcr -v` does not.
Also keep `export MAX_MEMORY_OVERRIDE=12000` in the same env file (append
idempotently with `scripts/set_mixcr_mem_override.sh`; checked by
`test/mixcr_mem_override_selftest.sh`) so launcher-spawned step JVMs do not
derive their heap from `MemFree` and collapse under page cache pressure.

## 10. Troubleshooting

- `-Xmx` must be a **MiXCR argument**. The launcher appends its own
  `-Xmx=min(12 GB, free memory)` when no argument is present, and that later
  JVM option overrides `JAVA_TOOL_OPTIONS`. Use `mixcr -Xmx40g analyze ...`
  for full-size BAMs. `MAX_MEMORY_OVERRIDE=12000` in the licence env file pins
  launcher-spawned child step JVMs to the 12 GB ceiling without changing the
  top-level analyze heap.
- `verify_batch.py --print-ok-count` is the driver's completion gate; run
  `verify_batch.py` without it to see per-sample failures.
- A zero-clonotype sample legitimately has empty TRUST4 native outputs plus a
  header-only AIRR table; `verify_batch` accepts exactly that combination.
