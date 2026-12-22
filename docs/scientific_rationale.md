# Scientific rationale: evidence behind each workflow choice

> Purpose: map every choice that can affect scientific conclusions to official
> documentation or peer-reviewed literature, and state what was verified
> locally and which earlier assumptions local tests overturned.
>
> Legend: **Literature** = explicit documentation/paper support;
> **Local check** = verified in this project on real or fixture data;
> **Engineering choice** = no community standard; downstream analyses must
> treat it as a covariate or sensitivity analysis.
>
> Maintainer rule: update this table whenever a methodological choice changes.

## 1. Tools and versions

| Component | Version | Basis |
|---|---|---|
| MiXCR | 4.7.0 | [MiXCR documentation](https://mixcr.com/mixcr/); Bolotin 2015 (Nat Methods 12:380-381); RNA-seq method Bolotin 2017 (Nat Biotechnol 35:908-911) |
| TRUST4 | 1.1.5 | Song 2021 (Nat Methods 18:627-630); [liulab-dfci/TRUST4 README](https://github.com/liulab-dfci/TRUST4) |
| Reference FASTAs | `hg38_bcrtcr.fa` (md5 `236a217dd8ac72d6861ab940a16e7d56`), `human_IMGT+C.fa` (md5 `5511c50f1ac3bbeecd6fd607865a3b14`) | Required by the TRUST4 README. Use these md5 values so results remain reproducible if upstream changes. The README gives pinned public download URLs. |
| oxo-flow | v0.36.1 (CI-pinned) | Workflow engine; requires `>= 0.36.1` (`min_version` in the workflow files) |

## 2. Input and preprocessing

| Choice | Basis | Local check | Status |
|---|---|---|---|
| Read GDC harmonized BAM directly (no FASTQ conversion) | GDC BAMs do not carry READ1/READ2 SAM flags (0x40/0x80); `samtools fastq -1/-2` sends every read to the single/other stream | FASTQ conversion left R1/R2 empty | Literature + local check |
| Use a **single BAM: genomic** | GDC retains chimeric alignments in the genomic BAM too (the chimeric BAM is a subset); passing both to MiXCR double-counts reads | Sample-level check: 4,839 unique read names from the first 5,000 chimeric records matched 9,741 genomic records (about two mates per name), and MiXCR `totalReadsProcessed` equalled `(genomic primary + chimeric primary)/2` for a merged sample. Merging double-counted reads in 94.2% of the cohort, and samples lacking a chimeric BAM were concentrated in UCEC/COAD/READ | **Local check (overturned the earlier "chimeric adds V-J reads" assumption)** |
| `samtools view -F 0x900` (drop secondary/supplementary) | SAM/BAM spec: 0x100=secondary, 0x800=supplementary are extra alignments of the same physical read; keeping them can inflate clonotype counts. Bolotin 2017 uses primary alignments only | MiXCR's internal filtering was not verified, so the workflow filters explicitly | Literature + conservative practice |

## 3. MiXCR branch

| Choice | Basis | Local check | Status |
|---|---|---|---|
| `mixcr analyze rna-seq --species hsa` | MiXCR presets: `rna-seq` is designed for "Non-enriched fragmented (shotgun) RNA-Seq data", matching bulk TCGA RNA-seq | validate/lint + real run | Literature |
| `--assemble-longest-contigs` | MiXCR documentation states the `rna-seq` preset requires `--species` plus either `--assemble-contigs-by <feature>` or `--assemble-longest-contigs`; it is not optional | A/B assembly on an existing `.clna`: per-chain `exportClones` md5 values were identical with and without the flag; the generated `assembleContigs` command also omits it | Documentation requirement + local check (**no effect on exported clones; not a "maximum contig information" switch**) |
| `-Xmx40g` as an **argument**, not `JAVA_TOOL_OPTIONS` | The MiXCR launcher appends `min(12g, free-memory cap)` when no `-Xmx` argument is present, and the command-line option overrides the environment variable | Verified with source inspection and an experiment (`JAVA_TOOL_OPTIONS=-Xmx16m` + argument `-Xmx2g`) | Local check |
| Export per chain, then merge with a `chain` column | The `rna-seq` preset writes `<prefix>.clones_<CHAIN>.tsv`; the set of chains varies by sample and cannot be declared as static outputs | Real runs across 39 samples | Tool behaviour |
| Empty chain suffix → `ambiguous` | A filename ending in `.clones_.tsv` means the clone could not be assigned to one locus (chimeric/ambiguous V-J) | A real sample with V=TRAV22, J=TRBJ2-6 was previously mislabelled TRA | Local check |

## 4. TRUST4 branch

| Choice | Basis | Local check | Status |
|---|---|---|---|
| Do not use `--repseq` | README: `--repseq` is only for "bulk, **non-UMI-based TCR-seq or BCR-seq**", i.e. targeted repertoire data; TCGA is unselected bulk RNA-seq | — | Literature (an earlier draft stated the opposite; corrected) |
| Pass one `-b` only | README defines `-b STRING` as a single value; `run-trust4` uses only `$bamFiles[0]` | With two `-b` arguments, the `bam-extractor` command contained only the first | Documentation + local check (**a second `-b` was silently ignored**) |
| `--abnormalUnmapFlag` | README: handles "the flag in the BAM for the unmapped read-pair is nonconcordant"; GDC BAM flag conventions are non-standard | Without it, large samples failed with "Two reads from the unaligned fragment are not showing up together" | Documentation + local check |
| `--clean 1` | README: clean intermediate files | — | Documentation |
| Parse `*_airr.tsv` rather than `trust_cdr3.out` | AIRR Community schema defines `locus`/`junction`/`junction_aa`/`consensus_count`; `trust_cdr3.out` columns vary by version | In v1.1.5, `cdr3.out` has 13 columns with a leading contig id, so positional parsing is fragile | Standard + local check |

## 5. Unified table and metrics

| Definition | Basis | Status |
|---|---|---|
| `chain` inferred from the V-gene prefix (`TRAV/TRBV/TRDV/IGHV/IGKV/IGLV`), preferring the tool's own locus | IMGT gene naming; TRUST4 `locus` follows AIRR | Standard |
| `clone_fraction` normalised per **(tool, chain)**, never pooled across chains | BCR and TCR come from different cell populations; a cross-chain denominator mixes two receptor systems. MiXCR's own `readFraction` is also within-chain | Engineering choice with biological basis |
| Both tools' CDR3 amino-acid sequences include the IMGT Cys / Phe-Trp anchors | MiXCR `CATRGGRSSEGHANW` corresponds to `TGTGCCACT...AACTGG` (starts Cys, ends Trp); TRUST4 `junction` includes the anchors too. A nucleotide→amino-acid translation check of productive rows (current snapshot: 4,564,170 productive rows) was 100% consistent; 341,407 non-productive rows contain `_`/`*`, of which ~92% are still translatable (expected; excluded from productive analyses) | Standard (**raw amino-acid sequences can be compared directly**; that is what `verify_batch` cross-tool Jaccard does). If stripping anchors downstream, strip both sides, never one; an earlier draft incorrectly claimed MiXCR lacked anchors |
| Clonality = `1 - Shannon/ln S`, Gini, top-clone fraction | Standard immuno-oncology metrics; Thorsson 2018 uses similar diversity measures for TCGA; VDJtools provides reference implementations | Literature (**requires depth correction; see below**) |
| Rarefaction/downsampling before comparing diversity or richness | VDJtools documentation: downsample to a common depth before comparing richness/Shannon/clonality; Jaccard is presence/absence and dominated by shallow samples | Literature (**implemented**: `mixcr_clonality_rare`, `mixcr_gini_rare`; default rarefaction depth 1,000 reads, `--rarefy-depth`) |
| Compute TCR and BCR metrics separately | Thorsson 2018 computes TCR (MiTCR) and BCR (VDJer) diversity separately; pooling TCR with Ig lets B cells dilute T-cell signals | Literature (**implemented**: `mixcr_tcr_*` and `mixcr_bcr_*` columns) |
| Record read length/layout as covariates | Bolotin 2017 shows RNA-seq repertoire extraction depends strongly on read length and single/paired-end layout; Thorsson 2018 methodology prefers 76 bp, otherwise 50 bp | Literature (**implemented**: `read_length`, `read_layout` columns from the MiXCR rule's readinfo output) |

## 6. QC thresholds (no community standard exists)

| Threshold | Current status | Basis | Conclusion |
|---|---|---|---|
| `mixcr_cdr3_frac > 1e-5` | legacy pooled rule | No literature source; Bolotin 2017 reports RNA-seq repertoire read fractions around TCR ~1e-5-1e-7 and Ig ~1e-4-1e-7, showing that low values are normal | **Engineering choice**: calibrate against this cohort's distribution; do not call it a "TCGA standard" |
| `clonotypes >= 50` | legacy pooled rule | No literature | Engineering choice |
| `cdr3 reads > 0.1%` | conflicting legacy guidance | Comes from targeted-sequencing intuition and does not apply to unselected bulk RNA-seq | **Do not use** |
| Chain-specific floors (`mixcr_IGH_cdr3_reads >= 50`, `mixcr_TRB_cdr3_reads >= 20`) | current provisional guide in `docs/metrics_reference.md` §2a | TCGA-ACC TRUST4 re-analysis (Cancer Med 2025) used "detectable or not" rather than universal thresholds | Provisional: refine with this cohort's saturation curve and replicate samples before publication claims |

All threshold definitions live in one place: `docs/metrics_reference.md` §2a.

## 7. Assumptions corrected or overturned by local checks

1. **"The chimeric BAM contains V-J reads absent from the genomic BAM; both must be merged"** → wrong. It is a subset; merging double-counts reads.
2. **"Multiple TRUST4 `-b` arguments merge inputs"** → wrong. Only the first is used; the second is silently ignored.
3. **"`--assemble-longest-contigs` maximises contig information"** → no observable effect on exported clone tables (identical md5); it is a required preset argument, not a gain switch.
4. **"`JAVA_TOOL_OPTIONS=-Xmx40g` works"** → wrong. The launcher overrides it; `-Xmx` must be a command-line argument.

## 7a. Direct methodological reference: X. Shirley Liu lab work

TRUST4 is software from the **X. Shirley Liu lab** (Song L, Cohen D, Ouyang Z,
Cao Y, Hu X, **X. Shirley Liu**, Nat Methods 2021), so this workflow's TRUST4
branch directly uses that lab's tool and follows its README parameter
semantics (single `-b`, `--abnormalUnmapFlag`, no `--repseq` for bulk RNA-seq).

Earlier TCGA repertoire work from the same lab provides methodological and
comparability baselines:

| Work | Relation to this workflow |
|---|---|
| **Li B, Li T, Liu JS, Liu XS. Landscape of tumor-infiltrating T cell repertoire of human cancers. *Nat Genet* 2016;48:725-732** | First large-scale TCGA RNA-seq TCR repertoire landscape (9,142 samples / 29 cancers / >600,000 CDR3s). Reports CDR3 detection rates, length distributions, V-gene usage versus healthy peripheral blood, and diversity-mutation-load associations. They used a custom CDR3 inference method, not TRUST4/MiXCR, so comparisons are at the trend/aggregate level only, never sample-level numeric equality. |
| **TRUST4 (Song 2021)** | Implementation of this workflow's TRUST4 branch; its README defines the `-b`/`--repseq` semantics used here. |
| **Zenodo record 14251977 (TRUST4 pan-TCGA de-identified report, 1.2 GB)** | Public aggregate comparison resource: chain-proportion Pearson **r = 0.898** (30 cancers x 7 chains), and nearly identical CDR3 amino-acid length distributions (11 aa 36.8% vs 32.3%, 12 aa 15.8% vs 16.5%). IDs are de-identified (`ACC_0`), so only aggregate distribution tests are valid, not sample matching. |

Lessons taken directly from the Liu lab work:

1. **Detection rate and depth are primary confounders.** Li 2016 reported the
   proportion of samples with detectable CDR3s and length/gene distributions,
   not absolute per-sample clone counts; this agrees with recording read
   length/layout as covariates and using rarefaction for diversity.
2. **Brain and kidney tumour repertoires differ from other cancers** (Li 2016);
   when comparing cancer types, treat LGG/GBM/KIRC/KIRP separately rather than
   only as a pan-cancer pool.
3. **"TCR diversity versus mutation load"** was a core finding; any similar
   downstream analysis here must depth-correct first, or diversity differences
   may only reflect sequencing depth.

**Explicitly out of scope:** Li 2016 neoantigen predictions (SPAG5/TSSK6,
PRAMEF4 mutations) and HLA-binding prediction.

## 7b. Parameter-level provenance

The expanded parameter sets are committed, not just described:

- `docs/parameters/mixcr_rna-seq_v4.7.0.yaml` — complete expansion of
  `mixcr exportPreset --preset-name rna-seq --species hsa
  --assemble-longest-contigs`: pipeline `align -> assemblePartial -> extend ->
  assemble -> assembleContigs -> exportClones`, with every scoring/threshold
  parameter. Verified byte-identical to MiXCR 4.7.0 by
  `scripts/verify_parameters.sh`.
- `docs/parameters/trust4_v1.1.5_usage.txt` — original `run-trust4` usage
  text (v1.1.5-r573) with option meanings and defaults.

| Parameter passed | Documentation basis | Key parameters **not** passed (defaults used) |
|---|---|---|
| `mixcr analyze rna-seq` | MiXCR presets: `rna-seq` targets non-enriched fragmented RNA-seq | All internal preset scoring/thresholds (see YAML) |
| `--species hsa` | Required by the preset | — |
| `--assemble-longest-contigs` | Required by the preset (alternative: `--assemble-contigs-by`) | — |
| `--force-overwrite` | MiXCR 4.x refuses to overwrite existing outputs by default | — |
| `-t 4` | Standard `mixcr analyze` option | — |
| `-Xmx40g` (as argument) | MiXCR launcher behaviour (source + local test) | — |
| `run-trust4 -b` | README/usage: single-value `-b STRING` | — |
| `-f hg38_bcrtcr.fa` / `--ref human_IMGT+C.fa` | usage: `-f` coordinates+sequence; `--ref` IMGT annotation (recommended) | — |
| `-o` / `-t 4` | usage | — |
| `--clean 1` | usage: 0 keep, 1 clean intermediates, 2 keep AIRR only | — |
| `--abnormalUnmapFlag` | usage text; GDC BAM flag conventions are non-standard | — |
| **not passing** `--repseq` | usage: only for "bulk, non-UMI-based TCR-seq or BCR-seq" (targeted); this is unselected RNA-seq | Disabled by default (correct) |
| **not passing** `-k` | — | k-mer = 9 (default) |
| **not passing** `--contigMinCov` / `--minHitLen` / `--skipMateExtension` | — | All defaults (see usage text) |

**Conclusion:** every explicitly passed parameter is documented in official
docs or tool usage; no internal algorithm parameters were customised. If an
internal parameter is changed later, record the change and justification in
this table.

## 8. References

- Bolotin DA, et al. **Antigen receptor repertoire profiling from RNA-seq data.** *Nat Biotechnol.* 2017;35(10):908-911. doi:[10.1038/nbt.3979](https://doi.org/10.1038/nbt.3979)
- Li B, Li T, Liu JS, **Liu XS**. **Landscape of tumor-infiltrating T cell repertoire of human cancers.** *Nat Genet.* 2016;48(7):725-732. doi:[10.1038/ng.3581](https://doi.org/10.1038/ng.3581)
- Bolotin DA, et al. **MiXCR: software for comprehensive adaptive immunity profiling.** *Nat Methods.* 2015;12(5):380-381. doi:[10.1038/nmeth.3364](https://doi.org/10.1038/nmeth.3364)
- Song L, et al. **TRUST4: immune repertoire reconstruction from bulk and single-cell RNA-seq data.** *Nat Methods.* 2021;18(6):627-630. doi:[10.1038/s41592-021-01142-2](https://doi.org/10.1038/s41592-021-01142-2)
- Thorsson V, et al. **The Immune Landscape of Cancer.** *Immunity.* 2018;48(4):812-830.e14. doi:[10.1016/j.immuni.2018.03.023](https://doi.org/10.1016/j.immuni.2018.03.023)
- Shugay M, et al. **VDJtools: Unifying Post-analysis of T Cell Receptor Repertoires.** *PLoS Comput Biol.* 2015;11(11):e1004503. doi:[10.1371/journal.pcbi.1004503](https://doi.org/10.1371/journal.pcbi.1004503)
- MiXCR built-in presets documentation: <https://mixcr.com/mixcr/reference/overview-built-in-presets/>
- TRUST4 README: <https://github.com/liulab-dfci/TRUST4>
- AIRR Community schema: <https://docs.airr.io/>
- GDC reference files and BAM processing: <https://gdc.cancer.gov/about-data/gdc-data-processing/gdc-reference-files>
- Zenodo TRUST4 TCGA aggregate comparison: <https://zenodo.org/records/14251977>

## 9. Items still needing literature support (honest list)

1. **Minimum reads per chain:** no accepted universal value; derive from this
   cohort's detection-saturation curve and replicates.
2. **Rarefaction target depth:** depends on the downstream question; state it
   in the analysis plan.
3. **Tumour purity / leukocyte-fraction correction:** TCGA provides leukocyte
   fraction, but there is no standard integration with repertoire data yet.
4. **Absolute MiXCR vs TRUST4 quantitative agreement:** the tools differ in
   resolution (de novo assembly vs alignment-based assembly), so use relative
   or rank comparisons, not absolute equality.
