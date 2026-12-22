#!/usr/bin/env python3
"""Consistency guard for TCGA sample-type code labels (GDC authoritative).

The 2026-12-23 review (r2) found that docs/metrics_reference.md and
manifests/sample_type_distribution.txt labelled barcode sample-type code 03
as "blood-derived normal", while the GDC sample type code table defines
03 = Primary Blood Derived Cancer - Peripheral Blood (a TUMOR code) and
10 = Blood Derived Normal; several other codes also disagreed. This test
pins every shipped label to the GDC table:

  1. docs/tcga_sample_type_codes.tsv == the GDC table (fetched live from
     https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes
     on 2026-12-23; embedded below as the reference copy);
  2. the `sample_type` row of docs/metrics_reference.md labels each code it
     mentions with the GDC definition and points at the canonical file;
  3. manifests/sample_type_distribution.txt carries every GDC code with its
     exact definition, labels the cohort composition lines correctly, and no
     longer contains the legacy wrong labels;
  4. mutation sensitivity: re-introducing any legacy wrong label makes the
     checks fail.

Run: python3 -I test/sample_type_codes_selftest.py
"""
import csv
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

# GDC sample type code table, verbatim from
# https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes
# (fetched 2026-12-23). code -> (definition, short letter code).
GDC_SAMPLE_TYPES = {
    "01": ("Primary Solid Tumor", "TP"),
    "02": ("Recurrent Solid Tumor", "TR"),
    "03": ("Primary Blood Derived Cancer - Peripheral Blood", "TB"),
    "04": ("Recurrent Blood Derived Cancer - Bone Marrow", "TRBM"),
    "05": ("Additional - New Primary", "TAP"),
    "06": ("Metastatic", "TM"),
    "07": ("Additional Metastatic", "TAM"),
    "08": ("Human Tumor Original Cells", "THOC"),
    "09": ("Primary Blood Derived Cancer - Bone Marrow", "TBM"),
    "10": ("Blood Derived Normal", "NB"),
    "11": ("Solid Tissue Normal", "NT"),
    "12": ("Buccal Cell Normal", "NBC"),
    "13": ("EBV Immortalized Normal", "NEBV"),
    "14": ("Bone Marrow Normal", "NBM"),
    "15": ("sample type 15", "15SH"),
    "16": ("sample type 16", "16SH"),
    "20": ("Control Analyte", "CELLC"),
    "40": ("Recurrent Blood Derived Cancer - Peripheral Blood", "TRB"),
    "50": ("Cell Lines", "CELL"),
    "60": ("Primary Xenograft Tissue", "XP"),
    "61": ("Cell Line Derived Xenograft Tissue", "XCL"),
    "99": ("sample type 99", "99SH"),
}

# Short labels the docs prose must use when calling a code out (lowercase).
DOC_LABELS = {
    "01": "primary solid tumor",
    "02": "recurrent solid tumor",
    "03": "primary blood-derived cancer",
    "05": "additional new primary",
    "06": "metastatic",
    "10": "blood-derived normal",
    "11": "solid tissue normal",
}

# Legacy wrong labels that must never come back (lowercase, normalized).
FORBIDDEN = (
    "`03` blood-derived normal",          # old metrics_reference.md row
    "03x blood-derived normal",           # old distribution composition line
    "03 blood-derived normal",            # old distribution code table
    "05x additional metastatic",          # 05 mislabel
    "07 additional primary",              # 05/07 swap
    "09 bone marrow normal",              # 09 is a TUMOR code
    "10 cell line",                       # 10 is Blood Derived Normal
)

PASSES = 0
FAILURES = 0


def check(name, got, want):
    global PASSES, FAILURES
    if got == want:
        PASSES += 1
        print(f"PASS  {name}")
    else:
        FAILURES += 1
        print(f"FAIL  {name}: got {got!r}, want {want!r}")


def norm(text):
    """Lowercase, strip markdown emphasis and collapse whitespace, so wrapped
    prose lines still match canonical definitions."""
    text = text.replace("**", "").lower()
    return re.sub(r"\s+", " ", text)


def verify_canonical_file(path):
    failures = []
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    got = {r["code"]: (r["gdc_definition"], r["short_letter_code"]) for r in rows}
    if got != GDC_SAMPLE_TYPES:
        for code in sorted(set(got) | set(GDC_SAMPLE_TYPES)):
            if got.get(code) != GDC_SAMPLE_TYPES.get(code):
                failures.append(
                    f"canonical file mismatch for code {code}: "
                    f"{got.get(code)!r} != {GDC_SAMPLE_TYPES.get(code)!r}")
    return failures


def verify_metrics_row(row_text):
    failures = []
    text = norm(row_text)
    # Every backtick-quoted two-digit code in the row must exist in the GDC
    # table (no invented codes).
    for code in re.findall(r"`(\d{2})`", row_text):
        if code not in GDC_SAMPLE_TYPES:
            failures.append(f"metrics_reference sample_type row invents code {code}")
    # Called-out codes must carry the GDC label.
    for code, label in DOC_LABELS.items():
        if f"`{code}` {label}" not in text:
            failures.append(
                f"metrics_reference sample_type row does not label `{code}` "
                f"with the GDC definition ({label!r})")
    # The row must point at the canonical file.
    if "docs/tcga_sample_type_codes.tsv" not in row_text:
        failures.append("metrics_reference sample_type row does not cite "
                        "docs/tcga_sample_type_codes.tsv")
    # Legacy wrong labels must not reappear.
    for phrase in FORBIDDEN:
        if phrase in text:
            failures.append(f"metrics_reference sample_type row contains "
                            f"legacy wrong label {phrase!r}")
    return failures


def verify_distribution(text):
    failures = []
    flat = norm(text)
    # The code table must list every GDC code with the exact definition.
    for code, (definition, _letter) in GDC_SAMPLE_TYPES.items():
        if f"{code} {definition.lower()}" not in flat:
            failures.append(
                f"sample_type_distribution.txt misses GDC entry "
                f"{code} {definition!r}")
    # Cohort composition lines must use corrected labels.
    for required in ("03x primary blood-derived cancer - peripheral blood",
                     "05x additional - new primary",
                     "docs/tcga_sample_type_codes.tsv"):
        if required not in flat:
            failures.append(f"sample_type_distribution.txt misses {required!r}")
    # Legacy wrong labels must not reappear.
    for phrase in FORBIDDEN:
        if phrase in flat:
            failures.append(f"sample_type_distribution.txt contains legacy "
                            f"wrong label {phrase!r}")
    return failures


def mutation_checks():
    """Re-introducing a legacy label must be caught by the verifiers above."""
    mr_row = (ROOT / "docs/metrics_reference.md").read_text().splitlines()
    row = next(l for l in mr_row if l.startswith("| `sample_type` |"))
    dist = (ROOT / "manifests/sample_type_distribution.txt").read_text()

    mutated_row = row.replace("primary blood-derived cancer", "blood-derived normal")
    check("mutation caught: metrics row 03 relabelled normal",
          len(verify_metrics_row(mutated_row)) > 0, True)
    check("mutation: clean metrics row verifies with no failures",
          verify_metrics_row(row), [])

    mutated_dist = dist.replace(
        "03 Primary Blood\nDerived Cancer - Peripheral Blood", "03 Blood Derived Normal")
    check("mutation caught: distribution table 03 relabelled normal",
          len(verify_distribution(mutated_dist)) > 0, True)
    mutated_dist2 = dist.replace(
        "primary blood-derived cancer - peripheral blood (TUMOR, not normal)",
        "blood-derived normal")
    check("mutation caught: distribution 03x composition relabelled normal",
          len(verify_distribution(mutated_dist2)) > 0, True)
    check("mutation: clean distribution verifies with no failures",
          verify_distribution(dist), [])


def main():
    check("canonical TSV matches embedded GDC table",
          verify_canonical_file(ROOT / "docs/tcga_sample_type_codes.tsv"), [])

    mr_lines = (ROOT / "docs/metrics_reference.md").read_text().splitlines()
    row = next((l for l in mr_lines if l.startswith("| `sample_type` |")), "")
    check("metrics_reference sample_type row consistent with GDC table",
          verify_metrics_row(row), [])

    check("sample_type_distribution.txt consistent with GDC table",
          verify_distribution(
              (ROOT / "manifests/sample_type_distribution.txt").read_text()), [])

    mutation_checks()

    total = PASSES + FAILURES
    print(f"{PASSES}/{total} cases pass")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
