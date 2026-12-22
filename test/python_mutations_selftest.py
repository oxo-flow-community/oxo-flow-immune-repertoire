#!/usr/bin/env python3
"""Mutation sensitivity checks for the Python audit fixes.

Each check builds a temporary copy of a fixed module with the fix reverted to
the vulnerable behavior and confirms the regression test/invariant would fail:

  1. sample_metrics: restoring `max(1, int(safe_float(...)))` inflates zero /
     blank / NA / non-numeric counts and the weighted CDR3 length;
  2. merge_all_samples: restoring row-only duplicate tracking misses a
     zero-row duplicate sample across roots;
  3. verify_batch: restoring first-100-rows-then-set shrinks top-100 unique
     CDR3aa and biases Jaccard;
  4. verify_batch: restoring the old sentinel rule labels legacy as current;
  5. sample_metrics: restoring direct table writes lets a partial failure
     replace the target;
  6. sample_metrics: restoring the narrow read_info except tuple lets an
     invalid-UTF-8 readinfo abort the whole cohort QC.

Run: python3 -I test/python_mutations_selftest.py
"""
import importlib.util
import pathlib
import re
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent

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


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def mutation_sample_metrics():
    src = (ROOT / "scripts/sample_metrics.py").read_text()
    old_fn = "def read_count_value(raw):\n    return max(1, int(safe_float(raw, 0)))\n"
    mutated, n = re.subn(
        r"def read_count_value\(raw\):.*?(?=\n\ndef )", old_fn.rstrip("\n"),
        src, count=1, flags=re.S)
    check("mutation: sample_metrics source mutated", n, 1)
    with tempfile.TemporaryDirectory() as td:
        path = pathlib.Path(td) / "sample_metrics_mutated.py"
        path.write_text(mutated)
        mod = load_module(path, "sample_metrics_mutated")
        rows = [
            {"chain": "TRB", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": "A" * 36, "read_count": "0"},
            {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": ""},
            {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "NA"},
            {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "abc"},
            {"chain": "TRB", "cdr3_aa": "CARDW", "cdr3_nt": "A" * 60, "read_count": "-5"},
            {"chain": "TRB", "cdr3_aa": "CASSLGQAYEQYF", "cdr3_nt": "A" * 36, "read_count": "10"},
        ]
        block = mod.tool_block(rows, 1000)
        check("mutation caught: old max(1) inflates chain reads",
              block["TRB_cdr3_reads"] != 10, True)
        check("mutation caught: old max(1) inflates mean length",
              block["mean_cdr3_nt"] != 36.0, True)


def mutation_merge_zero_row():
    src = (ROOT / "scripts/merge_all_samples.py").read_text()
    old_fn = ('def iter_sample_identities(sample_dir, path, rows, columns):\n'
              '    for row in rows:\n'
              '        yield "barcode", row[columns.index("barcode_28")]')
    mutated, n = re.subn(
        r"def iter_sample_identities\(sample_dir, path, rows, columns\):.*?(?=\n\ndef main\(\))",
        lambda _m: old_fn, src, count=1, flags=re.S)
    check("mutation: merge source mutated", n, 1)
    sc = load_module(ROOT / "scripts/standardize_clonotypes.py", "sc_for_mutation")
    barcode = "TCGA-AA-0001-01A-01R-1022-07"
    uuid = "11111111-1111-1111-1111-111111111111"
    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        mdir = base / "models"
        (mdir / "scripts").mkdir(parents=True)
        mutated_path = mdir / "scripts" / "merge_all_samples.py"
        mutated_path.write_text(mutated)
        (mdir / "scripts" / "standardize_clonotypes.py").symlink_to(
            ROOT / "scripts" / "standardize_clonotypes.py")
        for root in ("r1", "r2"):
            d = base / root / "COAD" / "TCGA-AA-0001" / uuid
            d.mkdir(parents=True)
            (d / f"{barcode}.unified.tsv").write_text(
                "\t".join(sc.COLUMNS) + "\n")
        args = ["--results-root", str(base / "r1"), "--results-root", str(base / "r2"),
                "--output", str(base / "out.tsv")]
        fixed = subprocess.run([sys.executable, "-I", str(ROOT / "scripts/merge_all_samples.py")] + args,
                               capture_output=True, text=True)
        mut = subprocess.run([sys.executable, "-I", str(mutated_path)] + args,
                             capture_output=True, text=True)
        check("mutation: fixed merge rejects zero-row duplicate", fixed.returncode != 0, True)
        check("mutation caught: reverted merge accepts zero-row duplicate",
              mut.returncode, 0)


def _load_verify_mutated(src, td, name):
    model = pathlib.Path(td) / "model"
    (model / "scripts").mkdir(parents=True)
    for dep in ("standardize_clonotypes.py", "repertoire_sets.py", "sample_metrics.py"):
        (model / "scripts" / dep).symlink_to(ROOT / "scripts" / dep)
    path = model / "scripts" / "verify_batch.py"
    path.write_text(src)
    return load_module(path, name)


def _topn_rows():
    def aa(i):
        letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
        return "C" + letters[(i // 26) % 26] + letters[i % 26] + "F"

    def row(tool, i, count):
        return {"tool": tool, "chain": "TRB", "cdr3_aa": aa(i), "cdr3_nt": "",
                "v_gene": "TRBV28", "j_gene": "TRBJ2-7", "c_gene": "TRBC2",
                "read_count": str(count), "clone_fraction": "0.01",
                "clone_count": str(count), "count_unit": "read"}

    mx = [row("mixcr", 0, 10000) for _ in range(50)]
    mx += [row("mixcr", i, 1000 - i) for i in range(1, 100)]
    tr = [row("trust4", i, 1000 - i) for i in range(0, 100)]
    return mx + tr


def mutation_verify_top100():
    src = (ROOT / "scripts/verify_batch.py").read_text()
    old_block = ("        a = rs.top_cdr3aa(rows_m, 100)\n"
                 "        b = rs.top_cdr3aa(rows_t, 100)\n")
    new_block = ("        rows_m.sort(key=lambda r: -float(r[\"read_count\"] or 0))\n"
                 "        rows_t.sort(key=lambda r: -float(r[\"read_count\"] or 0))\n"
                 "        a = {r[\"cdr3_aa\"] for r in rows_m[:100]}\n"
                 "        b = {r[\"cdr3_aa\"] for r in rows_t[:100]}\n")
    check("mutation: verify_batch top100 block present", src.count(old_block), 1)
    mutated = src.replace(old_block, new_block)
    fixed = load_module(ROOT / "scripts/verify_batch.py", "verify_fixed_top")
    rows = _topn_rows()
    fixed_j = fixed.cross_tool(rows)["jaccard_TRB"]
    with tempfile.TemporaryDirectory() as td:
        mod = _load_verify_mutated(mutated, td, "verify_mut_top")
        mut_j = mod.cross_tool(rows)["jaccard_TRB"]
    check("mutation: fixed dedupe-first Jaccard is 1.0", round(fixed_j, 6), 1.0)
    check("mutation caught: reverted first-100 Jaccard drops to 0.51",
          round(mut_j, 2), 0.51)


def mutation_verify_provenance():
    src = (ROOT / "scripts/verify_batch.py").read_text()
    old = ("    stripped = text.strip()\n"
           "    kind = sm.classify_generation(stripped)\n")
    new = ("    stripped = text.strip()\n"
           "    kind = \"backfilled\" if text.lower().startswith(\"backfilled\") else \"current\"\n")
    check("mutation: verify_batch provenance block present", src.count(old), 1)
    mutated = src.replace(old, new)
    fixed = load_module(ROOT / "scripts/verify_batch.py", "verify_fixed_prov")
    with tempfile.TemporaryDirectory() as td:
        sample = pathlib.Path(td) / "COAD" / "TCGA-AA-0001" / "uuid"
        sample.mkdir(parents=True)
        barcode = "TCGA-AA-0001-01A-01R-1022-07"
        legacy = sample / f"{barcode}.mixcr.done"
        legacy.write_text("2026-11-16T00:00:00+00:00 ok\n")
        pre = sample / f"{barcode}.mixcr.done"
        mod = _load_verify_mutated(mutated, td, "verify_mut_prov")
        fixed_legacy, _ = fixed.provenance(str(sample), barcode)
        mut_legacy, _ = mod.provenance(str(sample), barcode)
        pre.write_text("backfilled mixcr 2026-11-17T00:00:00+00:00\n")
        fixed_pre, _ = fixed.provenance(str(sample), barcode)
        mut_pre, _ = mod.provenance(str(sample), barcode)
    check("mutation: fixed provenance legacy", fixed_legacy, "legacy")
    check("mutation caught: reverted provenance labels legacy current",
          mut_legacy, "current")
    check("mutation: fixed provenance pre-cutover", fixed_pre, "pre-cutover")
    check("mutation caught: reverted provenance labels pre-cutover backfilled",
          mut_pre, "backfilled")


def mutation_atomic_write():
    src = (ROOT / "scripts/sample_metrics.py").read_text()
    old_fn = r"""def write_table_atomic(path, rows):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)"""
    mutated, n = re.subn(
        r"def write_table_atomic\(path, rows\):.*?(?=\n\ndef read_info\()",
        lambda _m: old_fn, src, count=1, flags=re.S)
    check("mutation: sample_metrics atomic writer mutated", n, 1)
    fixed = load_module(ROOT / "scripts/sample_metrics.py", "sm_fixed_atomic")

    def partial_write(mod, out):
        orig = mod.csv.DictWriter

        class PartialWriter(orig):
            def writerows(self, rows):
                self.writerow(rows[0])
                raise OSError("simulated partial write")

        mod.csv.DictWriter = PartialWriter
        try:
            try:
                mod.write_table_atomic(out, [{"a": "1", "b": "2"}])
                raised = False
            except OSError:
                raised = True
        finally:
            mod.csv.DictWriter = orig
        return raised, pathlib.Path(out).read_text()

    with tempfile.TemporaryDirectory() as td:
        fixed_out = pathlib.Path(td) / "fixed.tsv"
        fixed_out.write_text("OLD\n")
        f_raised, f_text = partial_write(fixed, str(fixed_out))
        mut_path = pathlib.Path(td) / "sample_metrics_mutated.py"
        mut_path.write_text(mutated)
        mod = load_module(mut_path, "sm_mut_atomic")
        mut_out = pathlib.Path(td) / "mutated.tsv"
        mut_out.write_text("OLD\n")
        m_raised, m_text = partial_write(mod, str(mut_out))
    check("mutation: fixed atomic write raises on partial", f_raised, True)
    check("mutation: fixed atomic write preserves OLD target", f_text, "OLD\n")
    check("mutation caught: reverted direct write raises", m_raised, True)
    check("mutation caught: reverted direct write exposes partial target",
          m_text != "OLD\n" and m_text.startswith("a\tb\n"), True)


def mutation_read_info():
    """Reverting the fail-safe readinfo handling must be caught: an invalid
    UTF-8 readinfo would abort the whole cohort QC with UnicodeDecodeError
    instead of yielding empty read_length/read_layout (review r2, 2026-12-23)."""
    src = (ROOT / "scripts/sample_metrics.py").read_text()
    new = "except (OSError, StopIteration, IndexError, UnicodeDecodeError, csv.Error):"
    old = "except (OSError, StopIteration, IndexError):"
    check("mutation: read_info fail-safe tuple present", src.count(new), 1)
    mutated = src.replace(new, old)
    fixed = load_module(ROOT / "scripts/sample_metrics.py", "sm_fixed_readinfo")
    with tempfile.TemporaryDirectory() as td:
        bad = pathlib.Path(td) / "x.mixcr.readinfo.tsv"
        bad.write_bytes(b"\xff\xfe not utf-8 \x80\x81\n")
        try:
            fixed.read_info(td, "x")
            fixed_raises = False
        except UnicodeDecodeError:
            fixed_raises = True
        path = pathlib.Path(td) / "sample_metrics_mutated.py"
        path.write_text(mutated)
        mod = load_module(path, "sm_mut_readinfo")
        try:
            mod.read_info(td, "x")
            mut_raises = False
        except UnicodeDecodeError:
            mut_raises = True
    check("mutation: fixed read_info survives invalid UTF-8", fixed_raises, False)
    check("mutation caught: reverted read_info raises on invalid UTF-8",
          mut_raises, True)


def main():
    mutation_sample_metrics()
    mutation_merge_zero_row()
    mutation_verify_top100()
    mutation_verify_provenance()
    mutation_atomic_write()
    mutation_read_info()
    total = PASSES + FAILURES
    print(f"{PASSES}/{total} cases pass")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
