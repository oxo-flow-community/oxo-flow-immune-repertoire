# Test fixtures

`example.bam` is a tiny public human RNA-seq BAM subset (70,422 bytes; 908
records, 396 primary alignments after `-F 0x900`) from the TRUST4 example
data:

- Source: <https://github.com/liulab-dfci/TRUST4/blob/7083058bbf9ecbe61b57cf029df657389909185e/example/example.bam>
  (upstream commit `7083058bbf9ecbe61b57cf029df657389909185e`, downloaded
  2026-12-16), MIT License.
- SHA-256: `73695c14b2e4f9ca63e55208db8e5664cb27798b50c026476da6f12fda28217c`
- Content: hg38-aligned paired reads concentrated on chr14 IGHV/IGHJ
  (plus alt/random chr14 contigs, chr16 and unmapped mates), with 355/403/419
  flag patterns typical of RNA-seq pairs. It is small enough to exercise the
  full MiXCR (`analyze rna-seq`) and TRUST4 chain end-to-end in seconds.

MIT License

Copyright (c) 2018 Li Song, X. Shirley Liu

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

`metadata.tsv` binds the synthetic sample `00000000-0000-0000-0000-000000000001`
to this BAM so `main.oxoflow` can run out of the box (MiXCR licence and the
TRUST4 reference FASTAs still required — see the repository README). The
barcode fields use a TCGA-shaped 7-field synthetic barcode
(`FIXTURE-AA-0001-01A-01R-0000-01`) so `standardize_clonotypes.py` derives the
same `barcode_15` / `barcode_12` values recorded in `metadata.tsv`. The
production example manifests in `manifests/` remain unchanged.

`groups.tsv` mirrors that one-sample group; `main.oxoflow` declares the same
sample inline, and helper scripts can consume the sheet form.
