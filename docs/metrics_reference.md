# Repertoire Metrics Reference

> Purpose: document the `qc/sample_metrics.tsv` identity/provenance fields,
> metric column families and thresholds, how they are computed, why they are
> low or high, and how to use them downstream (covariates / filters).
> Applies to per-sample output of `scripts/sample_metrics.py` over the unified
> clonotype tables (MiXCR 4.7 + TRUST4 1.1.5 on GDC RNA-seq BAMs).
> Written 2026-11-15.

## 1. The two "lowness" questions (read this first)

**`mixcr_aligned_frac` ~ 0.01%–0.26% — why so low?**
This is NOT the BAM's overall alignment rate (that is STAR's 80–90%). It is
the fraction of reads that MiXCR could align to V/D/J/C **germline immune
templates**. In bulk tumor RNA-seq, receptor transcripts are inherently rare:
the transcriptome is dominated by housekeeping/ribosomal/tumor genes, and
lymphocyte receptor mRNA is ~1e-4 to 1e-3 of total. This matches the yields
reported in Bolotin 2017 (MiXCR RNA-seq) and Song 2021 (TRUST4). Low absolute
value is expected biology, not pipeline failure.

**`*_cdr3_frac` — even lower, why?**
It is the end of a three-stage funnel: total reads → immune-template-aligned
(aligned_frac) → reads yielding a complete CDR3 clonotype. Further losses
come from: alignments outside CDR3 (framework/UTR/intron transcription),
incomplete D-region or hypermutated templates that fail anchoring, and the
rna-seq preset's requirement that both CDR3 anchors (conserved C / F·W) be
present. BCR (IGH) suffers extra loss from somatic hypermutation.

**Interpretation rule**: absolute values are meaningless across datasets;
*relative* values across samples are the signal. `cdr3_frac` spanning
2e-6 … 1.2e-3 across our 8-sample test set tracks immune infiltration, not
technical quality.

## 2. Column dictionary

### Identity and provenance

| column | definition |
|---|---|
| `sample_id` | Sample key from the manifest (`sample` column; TCGA UUID or synthetic fixture ID). It matches the per-sample output directory name. |
| `barcode_28` | Full sample barcode from the manifest (28 characters for TCGA rows; synthetic fixture IDs are longer); prefix of the per-sample output files and the sample-level join key. |
| `cancer_type` | Manifest cohort/cancer label; also the `results/{cancer_type}/...` path component. |
| `sample_type` | Two-digit barcode field 4 sample-type code: `01` primary solid tumor, `02` recurrent solid tumor, `03` primary blood-derived cancer (peripheral blood — a **tumor** code, not normal), `05` additional new primary, `06` metastatic, `11` solid tissue normal. Normal codes are `10`-`16` (`10` blood-derived normal, `11` solid tissue normal). The authoritative GDC table is mirrored in `docs/tcga_sample_type_codes.tsv`; `manifests/sample_type_distribution.txt` summarizes the cohort composition. |
| `read_length` | Read length recorded by the `mixcr` rule in `{barcode_28}.mixcr.readinfo.tsv`; empty if the readinfo file is missing or malformed (including undecodable bytes) — a malformed readinfo never aborts the cohort QC. |
| `read_layout` | `paired-end` or `single-end` from the same readinfo file; empty when unknown. An unknown layout makes `trust4_cdr3_frac` empty rather than using a wrong denominator. |
| `mixcr_count_unit` | Unit of the MiXCR read-count columns: `read_pair` for paired-end (and the unknown-layout fallback), `read` for single-end. Matches the unified table's `count_unit`. |
| `trust4_count_unit` | Always `read`: TRUST4 `consensus_count` counts reads. Compare tools with fractions, never by summing raw read counts. |
| `rarefy_depth` | Target depth used for the `*_rare` columns (`--rarefy-depth`, default `1000`; `0` disables rarefaction). `*_rarefied` is `yes` only when subsampling actually occurred. |
| `has_chimeric`, `chimeric_analyzed`, `mixcr_generation` | Detection-sensitivity and table-provenance covariates; see the details in "Other QC / covariates" below. |

### Library size (covariates)

| column | source | meaning / use |
|---|---|---|
| `total_reads` | MiXCR `align.report` ("Total sequencing reads") | sequenced pairs entering align; primary sequencing-depth covariate |
| `mixcr_aligned_reads`, `_frac` | MiXCR align report | immune-template-aligned reads (frac stored as fraction of total) |
| `mixcr_cdr3_reads`, `trust4_cdr3_reads` | sum of clonotype read counts | repertoire captured by each tool (library size #2) |
| `bam_size_gb` | manifest `file_size_bytes` (present in all shipped manifests), else `stat` of `bam_genomic` when absent, blank or non-numeric | raw file size; coarse depth proxy |

### Immune content (the recommended filter)

| column | definition | use |
|---|---|---|
| `mixcr_cdr3_frac` | `mixcr_cdr3_reads / total_reads` (both are read pairs) | **immune-content covariate** — do NOT use it as the "has repertoire" filter (superseded 2026-11-17 by §2a: a pooled floor passes samples whose TRB reads are in the single digits). Initial test-set range 2e-6 (HNSC, cold) → 1.2e-3 (OV, infiltrated); the full cohort reaches 9.5e-3, so the test-set upper bound is not a ceiling |
| `trust4_cdr3_frac` | `trust4_cdr3_reads / (total_reads × 2 for paired-end, × 1 for single-end)`; empty when layout is unknown | After the correct read denominator, TRUST4 and MiXCR are the **same order of magnitude** (first 200 samples: median ratio 0.94, IQR 0.87–1.04, max 2.4) — the old "several-fold higher" was the ~2× inflation from dividing TRUST4 reads by MiXCR pairs. **Do not divide TRUST4 reads by MiXCR pairs** (fixed 2026-11-27). Treat any template-dependence interpretation as requiring recalibration |

### Diversity / clonality (per tool)

| column | definition | notes |
|---|---|---|
| `clonotypes` | productive rows in unified table | richness (uncorrected; not Chao1 — rarefaction-level estimators deliberately deferred) |
| `clonality` | `1 − Shannon H / ln(S)` on clonotype read counts | 0 = polyclonal, 1 = oligoclonal; standard immuno-oncology metric |
| `gini` | Gini coefficient of clonotype read distribution | skew, complementary to clonality |
| `top_clone_frac` | largest clonotype's read share | A value above 0.5 may indicate contamination or oligoclonality; calibrate against your cohort |

### Chain composition (per tool, read-share)

`frac_IGH / frac_IGK / frac_IGL / frac_TRA / frac_TRB / frac_TRD / frac_TRG`
— B vs T lineage infiltration and heavy/light balance. Examples from the
test set: OV 33% IGH (B-rich), HNSC 10% TRB (T-skewed, IGH low).

### Per-tool column families

For each tool prefix `<tool>` in {`mixcr`, `trust4`}, the table emits the same
suffix block, defined above where applicable:

- `clonotypes` (productive rows), `clonotypes_raw` (all rows), `cdr3_reads`
  (productive read total), `clonality`, `gini`, `top_clone_frac`,
  `mean_cdr3_nt` (read-weighted on productive rows);
- rarefied diversity: `clonality_rare`, `gini_rare`, `rarefied`;
- lineage blocks: `tcr_*` and `bcr_*` for `clonotypes`, `cdr3_reads`,
  `clonality`, `gini`, `top_clone_frac` (TCR = TRA/TRB/TRD/TRG; BCR =
  IGH/IGK/IGL);
- chain composition: `frac_IGH`, `frac_IGK`, `frac_IGL`, `frac_TRA`,
  `frac_TRB`, `frac_TRD`, `frac_TRG` (read share over all rows) and
  `<CHAIN>_cdr3_reads` for the same seven chains (productive rows only; these
  are the §2a threshold inputs);
- `<tool>_cdr3_frac`: `mixcr_cdr3_frac` is `mixcr_cdr3_reads / total_reads`
  (both read pairs); `trust4_cdr3_frac` uses a read denominator
  (`total_reads × 2` paired-end, `× 1` single-end) and is empty when the layout
  is unknown.

A completed two-tool sample therefore has 86 columns: the identity/provenance
fields in the table above, the library-size fields (`total_reads`,
`mixcr_aligned_reads`/`mixcr_aligned_frac`, `bam_size_gb`), and the two
per-tool suffix blocks. `*_raw` columns count rows; zero/invalid read counts are treated as 0
(see the invalid-read-counts note below).

### Other QC / covariates

| column | meaning |
|---|---|
| `mean_cdr3_nt` | mean CDR3 nucleotide length (QC: framework contamination shortens it) |
| `has_chimeric` | **1 = a chimeric BAM exists on disk**; **0 = absent** (in the cohort, 642 samples: UCEC 380, COAD 190, READ 72). It does NOT mean the chimeric reads were analysed: the current workflow processes the genomic BAM only. Use `chimeric_analyzed` as the processing covariate, not this column |
| `chimeric_analyzed` | `yes` only for samples from earlier workflow versions with `has_chimeric=1` (those versions merged genomic+chimeric BAMs); `unknown` for `legacy` sentinels (they may predate the genomic-only switch); `no` for every current sample. This is the correct detection-sensitivity covariate |
| `mixcr_generation` | provenance of the MiXCR table: `current` = produced by the rule definition now in the repository; `pre-cutover` = produced by an earlier workflow version and carried forward with a backfilled sentinel; `legacy` = a sentinel that is neither `mixcr-v2…` nor `backfilled` (earlier versions wrote `date -Is ok`); `unknown` = sentinel absent. **Generations are NOT identical**: `pre-cutover` samples with `has_chimeric=1` aligned a merged genomic+chimeric BAM; current samples align the genomic BAM only. The preset/filters (`rna-seq --species hsa --assemble-longest-contigs`, primary-alignment-only `-F 0x900`) are shared, but input composition differs — do not pool generations without stratifying, and never mix archived pre-cutover/legacy tables into a current cohort. Run `backfill_sentinels.sh` on legacy samples before analysis |

> **Invalid read counts (corrected 2026-12):** missing, blank, `NA`, non-numeric,
> negative or non-finite `read_count` values are treated as 0 reads (never
> coerced to 1). Zero-count rows are excluded from richness, diversity, chain
> fractions and read-weighted CDR3 length; `*_clonotypes_raw` still reports the
> raw row count.

### Structural facts about the raw tables (verified 2026-11-22)

- **Read-weighted and clone-weighted chain fractions differ:** by read share,
  **IGK is the top chain in 20/20 samples**; by clone (row) count, IGH is top
  in 13/20. Chain read totals mix expression with assembly efficiency and are
  not cell counts. Cross-sample composition comparisons must fix one
  normalisation and include `total_reads` as a covariate; do not interpret
  `frac_*` directly as cell proportions.
- **Out-of-frame tail:** typically 0.2-5% of rows in the merged MiXCR table
  (usually <1.2% by read weight) have `_`/`*` in `aaSeqCDR3` or a `cdr3_nt`
  length not divisible by 3 (partial assembly or frameshift). A wider check of
  38 samples found 2.11% overall, range 0.37-**9.14%** (outlier sample
  `6efd0395`, IGK-only chain 13.24%). Strict analyses should filter on
  `len(cdr3_nt) % 3 == 0`; the effect is negligible by read weight but can be
  amplified in row-count richness metrics.
- **Non-productive rows remain in the unified table** (checked in three TRUST4
  samples): TRUST4 rows with `productive=F` (`junction_aa` empty, `junction`
  non-empty) are still written to the unified table with an empty `cdr3_aa`
  string (HU-A4GJ 4,852/120,923 rows; BR-A4J5 405/8,935; 24-1422 62/4,308).
  This is intentional so nucleotide analyses remain possible.
  `sample_metrics.py`'s `is_productive()` (non-empty, no `*`/`_`, starts with C,
  ends with F/W, and `cdr3_nt` length divisible by 3) counts only productive
  rows and keeps `*_raw` counts; **downstream amino-acid analyses must apply
  the same filter** instead of counting raw rows. A 2026-11-23 fix made the
  filter stricter than excluding `*` alone (which had counted frameshifted
  clones such as `CALPAL_SKLTF`); regression coverage is in
  `test/sample_metrics_selftest.py`.
  **Definition note (2026-11-27):** `is_productive()` is stricter than
  TRUST4's `productive=T`; rows with `productive=T` whose amino-acid sequence
  does not satisfy C...F/W (TCGA-10-0936 6.0%, TCGA-VQ-AA6F 7.4%) are
  excluded, so TRUST4 richness is systematically lower — state this when
  aligning with AIRR conventions.
- **TRUST4 in-frame criterion:** `junction` is nucleotide sequence with
  complete codons (including IMGT anchors), so use `len(junction) % 3 == 0`
  directly. **Do not literally strip the first C / last W**: most rows start
  with a TGT/TGC Cys codon (3,842/3,940 in BR-8369; only 8 rows begin with the
  letter `C`), so literal stripping creates spurious out-of-frame calls.
- **MiXCR `readCount` is a floating-point string** (e.g. `1356.0`), not an
  integer: parse raw tables with `float()`/`int(float())`
  (`standardize_clonotypes.py::safe_int` does this); plain `int()` raises.
- **Chain assignment for chimeric clones:** MiXCR's `clonalChainUsage` assigns
  a cross-chain clone to one chain (three cohort samples: two LUSC, one STAD,
  all TRBV/IGHV mixtures), whereas the merge rule labels an empty chain suffix
  `ambiguous` without guessing. Unified-table chain counts can therefore
  differ from the MiXCR report by these rows while totals are conserved;
  **use the unified table for chain composition**.
- **Note on `readFraction`:** it is normalised **within each chain** (each
  chain sums to 1); summing across chains gives 2-8. `standardize_clonotypes.py`
  recomputes `clone_fraction` per `(sample, tool, chain)`, but scripts
  consuming raw tables must stratify by chain. `clone_fraction` is formatted
  with `%.6g`, so formatted chain sums deviate from 1 by at most **2.2e-6**
  (a 60-row TRB chain), while recomputing from exact fractions gives exactly
  1. Strict checks should recompute `read_count / chain_total` from
  `read_count`; if summing formatted strings, use tolerance **5e-6**.
  `verify_batch.py` uses 0.999-1.001 (1e-3) and is unaffected by this rounding.

## 2a. Authoritative thresholds (single source of truth, 2026-11-17)

> **This table is the only definition of "has repertoire" in the project.**
> `docs/METHODS.md` and any downstream script must reference this table rather
> than restating numbers — earlier documents disagreed (1e-5 vs 0.1 %, which
> differ by 100x). `cdr3_frac` is **pooled across chains**, so it can pass on
> Ig reads while the sample has only a handful of TRB reads; T-cell statements
> need the chain-specific row.

| Purpose | Metric | Provisional threshold | Basis |
|---|---|---|---|
| "has BCR repertoire" | `mixcr_IGH_cdr3_reads` | ≥ 50 reads | **provisional** — calibrate against this cohort's detection-saturation curve |
| "has TCR repertoire" | `mixcr_TRB_cdr3_reads` | ≥ 20 reads | **provisional** — same |
| Effective depth for diversity | `mixcr_cdr3_reads` | ≥ 1,000 (rarefaction depth) | VDJtools requires equal depth before comparing diversity |
| Any cross-sample diversity comparison | `mixcr_clonality_rare` / `mixcr_gini_rare` | use the rarefied columns | raw richness/clonality track sequencing depth (4 orders of magnitude here) |
| Lineage-specific statements | `mixcr_tcr_*` / `mixcr_bcr_*` | never the pooled `mixcr_clonality` | Ig dominates the pool (>95 % of reads in most samples) |
| Covariates in every model | `total_reads`, `cdr3_frac`, `chimeric_analyzed`, `read_layout`, `read_length`, `sample_type` | always include | Bolotin 2017 (read length), Thorsson 2018 (layout) |

> **2026-11-27**: `mixcr_<chain>_cdr3_reads` / `trust4_<chain>_cdr3_reads`
> (e.g. `mixcr_IGH_cdr3_reads`, `mixcr_TRB_cdr3_reads`) are now emitted by
> `sample_metrics.py` and computed on productive rows. Before this fix the
> columns referenced by this table did not exist, so the thresholds could not
> be applied. Rows whose chain is `ambiguous` (empty chain suffix) are
> excluded from every per-chain column, so on a few samples the seven chain
> columns sum to slightly less than the pooled `mixcr_cdr3_reads` (2–6 reads;
> correct by design, since the chain is not guessed).

No literature defines a universal per-sample read floor for unselected bulk
RNA-seq; the rows marked *provisional* must be replaced by values derived from
this cohort's own saturation analysis before any publication claim.

## 3. Downstream usage guide

- **Filter "has repertoire"**: use §2a (chain-specific reads + rarefaction depth). The old pooled rule `mixcr_cdr3_frac > 1e-5 AND mixcr_clonotypes >= 50` is superseded: it passes samples whose TRB reads are in the single digits.
- **Regression covariates**: `total_reads` + `cdr3_frac` together (depth vs
  content are orthogonal — 221M reads with 2e-6 content is still "cold").
- **Do NOT** use raw `total_reads` alone as a size factor: repertoire yield
  is driven by infiltration, not depth.
- **Sensitivity flag**: analyses mixing generations must use
  `chimeric_analyzed` (not `has_chimeric`) as the covariate; all current
  samples are `no`, and mixing archived pre-cutover tables is not valid
  without stratification.
- **Comparing clonality across tools**: MiXCR and TRUST4 clonality agree
  directionally but differ in granularity (de novo assembly splits clones);
  use one tool consistently for cross-sample comparisons.

### 3a. TCR and BCR are not the same measurement (2026-11-19)

Measured across the first 10 end-to-end samples, `mixcr_TRB` read totals are
**22–322** (the full cohort reaches ~2,192 in high-infiltrated samples; these
are calibration ranges, not ceilings) while `mixcr_IGH` totals are
**13–62,753** — TCRβ is 200–1000× rarer
because it is a signalling receptor at ~1–2 mRNA copies per T cell, whereas
Ig is the secreted effector of plasma cells, and tumour B cells are often
clonally expanded. Consequences, to be respected in any downstream design:

| Analysis | TCR (TRA/TRB/TRG/TRD) | BCR (IGH/IGK/IGL) |
|---|---|---|
| Per-sample diversity (clonality, Gini, top_clone_frac) | **No** — 17–227 distinct CDR3 with 1–2 reads each is not a repertoire estimate, and rarefaction cannot repair it | Yes, when the §2a floor is met |
| Presence / absence of repertoire | Yes | Yes |
| V–J usage frequencies | Yes, only **aggregated across samples** | Yes, per sample and aggregated |
| CDR3 length distribution | Yes, aggregated | Yes |
| Cross-tool Jaccard as agreement | **No** — the TRB universe (3–227) is so small that two random sets already reach J≈0.65; see `verify_batch`'s `chance_*` and `*_degenerate` columns | Yes, Ig J is 10–90× the chance baseline |
| Isotype / class-switch (`c_gene`) | n/a | Yes |

Calibration against the literature: Li, Li, Liu et al. (Nat Genet 2016,
doi:10.1038/ng.3581 — `sources.tsv:li2016ng`) recovered >600,000 CDR3 from
9,142 TCGA samples, i.e. **~66 per sample on average**. Our 3–227 per sample,
median in the low hundreds, sits in the same order of magnitude — the sparsity
is a property of the assay, not a defect of this pipeline.

**Rule of thumb**: report TCR results as population-level summaries with
per-sample depth shown; report BCR results per sample. Never put a per-sample
TCR clonality into a clinical regression.

## 4. Provenance & regeneration

```bash
cd path/to/repo
# --rerun is MANDATORY: the existing output makes the rule skip otherwise, and
# sample_metrics.py is not part of the rule fingerprint (editing it does not
# invalidate the completed QC rule).
oxo-flow run qc_metrics.oxoflow -j 1 --rerun
# → qc/sample_metrics.tsv (one row per completed sample)
```

**Layout selection.** With the default empty `results_roots` / `manifests`
config keys, `qc_metrics.oxoflow` auto-discovers the production four-shard
layout (`shards/shard*/results` + matching
`shards/shard*/manifests/metadata.tsv`) first, and otherwise the
main-workflow layout (`results/` plus the fixture/manifests metadata tables
present in the checkout). For a custom tree, set both keys to space- or
comma-separated paths:

```bash
oxo-flow run qc_metrics.oxoflow --rerun \
  results_roots=/path/to/shardA/results,/path/to/shardB/results \
  manifests=/path/to/shardA/metadata.tsv,/path/to/shardB/metadata.tsv
```

**Atomic/fail-closed publication.** The rule removes stale
`qc/sample_metrics.tsv`/`.tmp` first and runs under `set -euo pipefail`;
`scripts/sample_metrics.py` writes through a same-directory temp file and
`os.replace` (cleaning the temp on failure), so a partial write can never be
published or left behind as a plausible completed table.
