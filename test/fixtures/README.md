# Test fixtures

`example.bam` is a tiny public human RNA-seq BAM subset (70,422 bytes; 908
records, 396 primary alignments after `-F 0x900`) from the TRUST4 example
data:

- Source: <https://github.com/liulab-dfci/TRUST4/blob/master/example/example.bam>
  (repo commit `master`, downloaded 2026-12-16), MIT License,
  Copyright (C) 2018- Li Song, X. Shirley Liu.
- SHA-256: `73695c14b2e4f9ca63e55208db8e5664cb27798b50c026476da6f12fda28217c`
- Content: hg38-aligned paired reads concentrated on chr14 IGHV/IGHJ
  (plus alt/random chr14 contigs, chr16 and unmapped mates), with 355/403/419
  flag patterns typical of RNA-seq pairs. It is small enough to exercise the
  full MiXCR (`analyze rna-seq`) and TRUST4 chain end-to-end in seconds.

`metadata.tsv` binds the synthetic sample `00000000-0000-0000-0000-000000000001`
to this BAM so `main.oxoflow` can run out of the box (MiXCR licence and the
TRUST4 reference FASTAs still required — see the repository README). The
production example manifests in `manifests/` remain unchanged.

`groups.tsv` is the matching one-sample sample-group sheet used by the
fixture-oriented helper scripts.
