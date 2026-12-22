#!/usr/bin/env python3
"""Executable tests for the bash rule shells in main.oxoflow / shard.oxoflow
and the verification shells in setup.oxoflow (plus qc_metrics shell checks).

Covers the 2026-12 live-audit fixes:
  * stale per-chain MiXCR exports / QC / reports cannot leak across reruns;
  * zero-clone reruns emit fresh header-only tables and `[]` QC;
  * empty chain suffix maps to `ambiguous`;
  * readinfo records single-end/paired-end/NA and standardize derives the
    matching count_unit end-to-end;
  * stale TRUST4 outputs cannot survive a zero-clone/partial/failed rerun;
  * cleanup refuses traversing sample names and clears a stale marker;
  * main.oxoflow and shard.oxoflow keep the same rule outputs and key shell
    logic (behavioral parity);
  * setup.oxoflow fails closed when a tool is missing/broken and accepts the
    present-tool probes; its validation prelude rejects missing/empty/undeclared
    licence env files (with isolated dummy env files; no real licence is read);
  * mutation sensitivity: reverting each critical fix is caught.

External tools are deterministic stubs (test/shell_harness.py); the scientific
workflows' licence shell_prelude is not executed. Run:
python3 -I test/rule_shells_selftest.py
"""
import csv
import json
import os
import pathlib
import re
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import shell_harness as H  # noqa: E402

MIXCR_COLUMNS = (H.ROOT / "scripts/templates/mixcr_clones_header.tsv").read_text().splitlines()[0].split("\t")
TRUST4_COLUMNS = (H.ROOT / "scripts/templates/trust4_airr_header.tsv").read_text().splitlines()[0].split("\t")
MIXCR_EXPORT_HEADER = "\t".join(MIXCR_COLUMNS[:-1])
MIXCR_TEMPLATE = (H.ROOT / "scripts/templates/mixcr_clones_header.tsv").read_text()
TRUST4_TEMPLATE = (H.ROOT / "scripts/templates/trust4_airr_header.tsv").read_text()
WORKFLOWS = ("main.oxoflow", "shard.oxoflow")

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


def mixcr_table(rows):
    lines = [MIXCR_EXPORT_HEADER]
    for i, r in enumerate(rows, 1):
        vals = {c: "" for c in MIXCR_COLUMNS[:-1]}
        vals.update({
            "cloneId": str(i),
            "readCount": str(r.get("count", 1)),
            "readFraction": "1.0",
            "allVHitsWithScore": r.get("v", "TRBV28(100)"),
            "allJHitsWithScore": r.get("j", "TRBJ2-7(100)"),
            "allCHitsWithScore": r.get("c", "TRBC2(100)"),
            "nSeqCDR3": r.get("nt", "TGTGCCAGCAGCTTAGGACAGGCCTATGAACAGTACTTC"),
            "aaSeqCDR3": r.get("aa", "CASSLGQAYEQYF"),
            "refPoints": r.get("ref", "0"),
        })
        lines.append("\t".join(vals[c] for c in MIXCR_COLUMNS[:-1]))
    return "\n".join(lines) + "\n"


def airr_table(rows):
    lines = ["\t".join(TRUST4_COLUMNS)]
    for i, r in enumerate(rows):
        vals = {c: "" for c in TRUST4_COLUMNS}
        vals.update({
            "sequence_id": f"assemble{i}", "productive": "T",
            "locus": r.get("chain", "TRB"),
            "junction": r.get("nt", "TGTGCCAGCAGCTTAGGACAGGCCTATGAACAGTACTTC"),
            "junction_aa": r.get("aa", "CASSLGQAYEQYF"),
            "v_call": r.get("v", "TRBV28*01"),
            "j_call": r.get("j", "TRBJ2-7*01"),
            "c_call": r.get("c", "TRBC2*01"),
            "consensus_count": str(r.get("count", 5)),
        })
        lines.append("\t".join(vals[c] for c in TRUST4_COLUMNS))
    return "\n".join(lines) + "\n"


def mixcr_prefix(rendered):
    clones = rendered.outputs[0]
    assert clones.endswith(".mixcr.clones.tsv")
    return clones[:-len(".clones.tsv")]


def trust4_prefix(rendered):
    cdr3 = rendered.outputs[0]
    assert cdr3.endswith(".trust4_cdr3.out")
    return cdr3[:-len("_cdr3.out")]


def write(workdir, rel, content):
    p = pathlib.Path(os.path.normpath(pathlib.Path(workdir) / rel))
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(content)
    return p


def seed_mixcr_stale(wd, rendered):
    prefix = mixcr_prefix(rendered)
    write(wd, prefix + ".done", "old done\n")
    write(wd, prefix + ".clones_IGH.tsv", mixcr_table([{"aa": "COLDIGH", "nt": "TGT" + "GCG" + "AGC", "count": 99}]))
    write(wd, prefix + ".clones_TRA.tsv", mixcr_table([{"aa": "COLDTRA", "count": 98}]))
    write(wd, prefix + ".clones_.tsv", mixcr_table([{"aa": "COLDAMB", "count": 97}]))
    write(wd, prefix + ".clones.tsv", "OLD MERGED CLONES\n")
    write(wd, prefix + ".qc.json", '{"stale": true}\n')
    write(wd, prefix + ".align.report.json", '{"stale": true}\n')
    write(wd, prefix + ".align.report.txt", "stale report\n")
    for suffix in (".alignments.vdjca", ".partial_assemblies.clna", ".contigs.clns"):
        write(wd, prefix + suffix, "stale binary\n")
    write(wd, prefix + ".readinfo.tsv", "old\t1\tpaired-end\t1\n")


def seed_trust4_stale(wd, rendered):
    prefix = trust4_prefix(rendered)
    write(wd, prefix + ".done", "old done\n")
    write(wd, prefix + "_cdr3.out", "STALE CDR3\n")
    write(wd, prefix + "_report.tsv", "STALE REPORT\n")
    write(wd, prefix + "_airr.tsv", airr_table([{"aa": "COLDAIRR", "count": 77}]))
    for suffix in ("_annot.fa", "_toassemble.fq", "_assembly.fa", "_assembled_reads.fa",
                   "_final.out", "_raw.out", "_airr_align.tsv", "_bam-report.tsv"):
        write(wd, prefix + suffix, "STALE SCRATCH\n")


def sample_record(flag, seq_len):
    return "\t".join(["read1", str(flag), "*", "0", "0", "*", "*", "0", "0",
                      "A" * seq_len, "I" * seq_len])


def sam_env(wd, cfg, log_name="samtools.log"):
    log = str(pathlib.Path(wd) / log_name)
    return {"STUB_SAMTOOLS_CONFIG": H.write_config(wd, log_name + ".json", cfg),
            "STUB_SAMTOOLS_LOG": log}, log


def mix_env(wd, cfg, log_name="mixcr.log"):
    log = str(pathlib.Path(wd) / log_name)
    return {"STUB_MIXCR_CONFIG": H.write_config(wd, log_name + ".json", cfg),
            "STUB_MIXCR_LOG": log}, log


def tr_env(wd, cfg, log_name="trust4.log"):
    log = str(pathlib.Path(wd) / log_name)
    return {"STUB_TRUST4_CONFIG": H.write_config(wd, log_name + ".json", cfg),
            "STUB_TRUST4_LOG": log}, log


def check_mixcr_normal(workflow):
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "mixcr")
        sample = rendered.row["sample"]
        prefix = mixcr_prefix(rendered)
        seed_mixcr_stale(wd, rendered)
        senv, slog = sam_env(wd, {"first_record": sample_record(163, 48)})
        menv, mlog = mix_env(wd, {
            "clone_files": {
                "IGH": mixcr_table([{"aa": "CARDRGYSYGYFDY", "nt": "TGT" + "GCG" * 4, "count": 12}]),
                "TRB": mixcr_table([{"aa": "CASSLGQAYEQYF", "count": 7}]),
                "": mixcr_table([{"aa": "CARDAMBIG", "count": 2}]),
            },
            "qc": '{"inputFiles":{"x":1}}\n',
            "exit": 0,
        })
        r = H.run_shell(wd, rendered.shell, {**senv, **menv})
        check(f"{workflow} mixcr normal exit", r.returncode, 0)
        check(f"{workflow} mixcr normal sentinel",
              pathlib.Path(wd, prefix + ".done").read_text().startswith(
                  "mixcr-v2 genomic-only threads=4 xmx=40g"),
              True)
        check(f"{workflow} mixcr normal readinfo",
              pathlib.Path(wd, prefix + ".readinfo.tsv").read_text(),
              f"{sample}\t48\tpaired-end\t163\n")
        rows = list(csv.DictReader(open(wd / (prefix + ".clones.tsv")), delimiter="\t"))
        check(f"{workflow} mixcr normal chains", sorted(r["chain"] for r in rows),
              ["IGH", "TRB", "ambiguous"])
        check(f"{workflow} mixcr normal fresh rows",
              sorted(r["aaSeqCDR3"] for r in rows),
              ["CARDAMBIG", "CARDRGYSYGYFDY", "CASSLGQAYEQYF"])
        check(f"{workflow} mixcr normal stale chain file removed",
              (pathlib.Path(wd) / (prefix + ".clones_TRA.tsv")).exists(), False)
        check(f"{workflow} mixcr normal stale reports removed",
              any((pathlib.Path(wd) / (prefix + s)).exists()
                  for s in (".align.report.json", ".align.report.txt", ".alignments.vdjca",
                            ".partial_assemblies.clna", ".contigs.clns")), False)
        check(f"{workflow} mixcr normal fresh qc",
              pathlib.Path(wd, prefix + ".qc.json").read_text(), '{"inputFiles":{"x":1}}\n')
        check(f"{workflow} mixcr normal scratch removed",
              (pathlib.Path(wd) / "tmp" / sample / "mixcr").exists(), False)
        calls = H.read_jsonl(mlog)
        check(f"{workflow} mixcr called once", len(calls), 1)
        argv = calls[0]["argv"]
        check(f"{workflow} mixcr args",
              all(x in argv for x in ("-Xmx40g", "analyze", "rna-seq", "--species", "hsa",
                                      "--assemble-longest-contigs", "--force-overwrite")), True)
        check(f"{workflow} mixcr input is filtered primary bam",
              argv[-2].replace("\\", "/").endswith(f"/tmp/{sample}/mixcr/primary.bam"), True)
        check(f"{workflow} mixcr tmpdir under project",
              calls[0]["tmpdir"].replace("\\", "/").endswith(f"/tmp/{sample}/mixcr"), True)
        check(f"{workflow} mixcr java tmpdir set",
              "java.io.tmpdir=" + calls[0]["tmpdir"] in calls[0]["java"], True)
        scalls = H.read_jsonl(slog)
        check(f"{workflow} samtools filters 0x900 and 0x904",
              sorted(a["argv"][a["argv"].index("-F") + 1] for a in scalls if "-F" in a["argv"]),
              ["0x900", "0x904"])
        check(f"{workflow} samtools never merges", any("merge" in a["argv"] for a in scalls), False)


def check_mixcr_zero_clone(workflow):
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "mixcr")
        sample = rendered.row["sample"]
        prefix = mixcr_prefix(rendered)
        seed_mixcr_stale(wd, rendered)
        senv, _ = sam_env(wd, {"first_record": sample_record(163, 48)})
        menv, _ = mix_env(wd, {"clone_files": {}, "qc": None, "exit": 0})
        r = H.run_shell(wd, rendered.shell, {**senv, **menv})
        check(f"{workflow} mixcr zero-clone exit", r.returncode, 0)
        check(f"{workflow} mixcr zero-clone header-only table",
              pathlib.Path(wd, prefix + ".clones.tsv").read_text(), MIXCR_TEMPLATE)
        check(f"{workflow} mixcr zero-clone fresh [] qc",
              pathlib.Path(wd, prefix + ".qc.json").read_text(), "[]\n")
        check(f"{workflow} mixcr zero-clone stale chain files removed",
              [p.name for p in (pathlib.Path(wd) / pathlib.Path(prefix).parent).glob(
                  pathlib.Path(prefix).name + ".clones_*.tsv")],
              [])
        check(f"{workflow} mixcr zero-clone readinfo",
              pathlib.Path(wd, prefix + ".readinfo.tsv").read_text(),
              f"{sample}\t48\tpaired-end\t163\n")
        check(f"{workflow} mixcr zero-clone sentinel exists",
              pathlib.Path(wd, prefix + ".done").exists(), True)
        check(f"{workflow} mixcr zero-clone warning",
              "WARN: mixcr produced no per-chain clones exports" in r.stdout, True)
    # Real MiXCR can write a qc.json even when no clones were assembled: the
    # branch must keep that report rather than replacing it with [].
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "mixcr")
        prefix = mixcr_prefix(rendered)
        seed_mixcr_stale(wd, rendered)
        senv, _ = sam_env(wd, {"first_record": sample_record(163, 48)})
        menv, _ = mix_env(wd, {"clone_files": {}, "qc": '{"zero":true}\n', "exit": 0})
        r = H.run_shell(wd, rendered.shell, {**senv, **menv})
        check(f"{workflow} mixcr zero-clone keeps real qc", r.returncode, 0)
        check(f"{workflow} mixcr zero-clone qc content",
              pathlib.Path(wd, prefix + ".qc.json").read_text(), '{"zero":true}\n')


def check_mixcr_layout_and_standardize(workflow):
    cases = (("single-end", 16, 76, "read"), ("paired-end", 163, 48, "read_pair"))
    for layout, flag, seq_len, unit in cases:
        with tempfile.TemporaryDirectory() as td:
            wd, _ = H.make_case(td)
            rendered = H.render_rule(workflow, "mixcr")
            sample = rendered.row["sample"]
            prefix = mixcr_prefix(rendered)
            senv, _ = sam_env(wd, {"first_record": sample_record(flag, seq_len)})
            menv, _ = mix_env(wd, {
                "clone_files": {"IGH": mixcr_table([
                    {"aa": "CARDW", "nt": "TGTGCGAGAGACTGG", "count": 3, "v": "IGHV1-2(100)",
                     "j": "IGHJ4(100)", "c": "IGHM(100)"}])},
                "qc": '{"inputFiles":{"x":1}}\n', "exit": 0})
            r = H.run_shell(wd, rendered.shell, {**senv, **menv})
            check(f"{workflow} {layout} mixcr exit", r.returncode, 0)
            check(f"{workflow} {layout} readinfo",
                  pathlib.Path(wd, prefix + ".readinfo.tsv").read_text(),
                  f"{sample}\t{seq_len}\t{layout}\t{flag}\n")
            std = H.render_rule(workflow, "standardize")
            write(wd, std.inputs[1], TRUST4_TEMPLATE)
            write(wd, std.outputs[1], "stale done\n")
            r = H.run_shell(wd, std.shell, {})
            check(f"{workflow} {layout} standardize exit", r.returncode, 0)
            rows = list(csv.DictReader(open(wd / std.outputs[0]), delimiter="\t"))
            check(f"{workflow} {layout} unified count_unit",
                  [(x["tool"], x["count_unit"]) for x in rows],
                  [("mixcr", unit)])
            check(f"{workflow} {layout} unified done refreshed",
                  pathlib.Path(wd, std.outputs[1]).read_text() != "stale done\n", True)


def check_mixcr_empty_readinfo():
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule("main.oxoflow", "mixcr")
        sample = rendered.row["sample"]
        prefix = mixcr_prefix(rendered)
        senv, _ = sam_env(wd, {"first_record": ""})
        menv, _ = mix_env(wd, {"clone_files": {}, "qc": None, "exit": 0})
        r = H.run_shell(wd, rendered.shell, {**senv, **menv})
        check("main empty-BAM branch exit", r.returncode, 0)
        check("main empty-BAM readinfo NA",
              pathlib.Path(wd, prefix + ".readinfo.tsv").read_text(),
              f"{sample}\tNA\tNA\tNA\n")


def check_mixcr_failure_injection(workflow):
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "mixcr")
        prefix = mixcr_prefix(rendered)
        seed_mixcr_stale(wd, rendered)
        senv, _ = sam_env(wd, {"first_record": sample_record(163, 48)})
        menv, _ = mix_env(wd, {
            "clone_files": {"IGH": mixcr_table([{"aa": "CARDPARTIAL", "count": 1}])},
            "qc": None, "exit": 2})
        r = H.run_shell(wd, rendered.shell, {**senv, **menv})
        check(f"{workflow} mixcr failure aborts", r.returncode != 0, True)
        check(f"{workflow} mixcr failure removes old sentinel",
              pathlib.Path(wd, prefix + ".done").exists(), False)
        check(f"{workflow} mixcr failure removes stale outputs",
              any(pathlib.Path(wd, prefix + s).exists()
                  for s in (".clones.tsv", ".qc.json", ".clones_TRA.tsv")), False)
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "mixcr")
        prefix = mixcr_prefix(rendered)
        seed_mixcr_stale(wd, rendered)
        senv, _ = sam_env(wd, {"first_record": sample_record(163, 48), "view_rc": 1})
        menv, _ = mix_env(wd, {"clone_files": {}, "qc": None, "exit": 0})
        r = H.run_shell(wd, rendered.shell, {**senv, **menv})
        check(f"{workflow} samtools failure aborts", r.returncode != 0, True)
        check(f"{workflow} samtools failure removes old sentinel",
              pathlib.Path(wd, prefix + ".done").exists(), False)
        check(f"{workflow} samtools failure removes stale clones",
              pathlib.Path(wd, prefix + ".clones.tsv").exists(), False)


def check_standardize_failure_keeps_old_table():
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule("main.oxoflow", "standardize")
        write(wd, rendered.outputs[0], "old table text\n")
        write(wd, rendered.outputs[1], "old done\n")
        # inputs deliberately absent: python fails after sentinel removal
        r = H.run_shell(wd, rendered.shell, {})
        check("standardize failure aborts", r.returncode != 0, True)
        check("standardize failure clears old sentinel",
              pathlib.Path(wd, rendered.outputs[1]).exists(), False)
        check("standardize failure leaves old table intact",
              pathlib.Path(wd, rendered.outputs[0]).read_text(), "old table text\n")


def check_trust4_normal(workflow):
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "trust4")
        sample = rendered.row["sample"]
        prefix = trust4_prefix(rendered)
        seed_trust4_stale(wd, rendered)
        new_airr = airr_table([{"aa": "CASSLGQAYEQYF", "count": 9}])
        tenv, tlog = tr_env(wd, {
            "files": {
                "_cdr3.out": "NEW CDR3\n",
                "_report.tsv": "NEW REPORT\n",
                "_airr.tsv": new_airr,
                "_toassemble.fq": "new fq\n",
                "_assembly.fa": "new assembly\n",
            },
            "exit": 0,
        })
        r = H.run_shell(wd, rendered.shell, tenv)
        check(f"{workflow} trust4 normal exit", r.returncode, 0)
        check(f"{workflow} trust4 normal outputs fresh",
              [pathlib.Path(wd, prefix + s).read_text()
               for s in ("_cdr3.out", "_report.tsv", "_airr.tsv")],
              ["NEW CDR3\n", "NEW REPORT\n", new_airr])
        check(f"{workflow} trust4 normal sentinel",
              pathlib.Path(wd, prefix + ".done").exists(), True)
        check(f"{workflow} trust4 normal stale scratch removed",
              [s for s in ("_annot.fa", "_toassemble.fq", "_assembly.fa",
                           "_assembled_reads.fa", "_final.out", "_raw.out",
                           "_airr_align.tsv", "_bam-report.tsv")
               if pathlib.Path(wd, prefix + s).exists()], [])
        check(f"{workflow} trust4 normal scratch dir removed",
              (pathlib.Path(wd) / "tmp" / sample / "trust4").exists(), False)
        calls = H.read_jsonl(tlog)
        check(f"{workflow} trust4 called once", len(calls), 1)
        argv = calls[0]["argv"]
        check(f"{workflow} trust4 single -b", argv.count("-b"), 1)
        check(f"{workflow} trust4 genomic bam only",
              argv[argv.index("-b") + 1].replace("\\", "/").endswith(
                  rendered.row["bam_genomic"].replace("\\", "/")), True)
        check(f"{workflow} trust4 required flags",
              all(x in argv for x in ("-f", "--ref", "-o", "-t", "--clean",
                                      "--abnormalUnmapFlag")) and "--repseq" not in argv,
              True)
        check(f"{workflow} trust4 clean=1", argv[argv.index("--clean") + 1], "1")
        check(f"{workflow} trust4 tmpdir under project",
              calls[0]["tmpdir"].replace("\\", "/").endswith(f"/tmp/{sample}/trust4"), True)


def check_trust4_zero_clone(workflow):
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "trust4")
        prefix = trust4_prefix(rendered)
        seed_trust4_stale(wd, rendered)
        tenv, _ = tr_env(wd, {"files": {}, "exit": 0})
        r = H.run_shell(wd, rendered.shell, tenv)
        check(f"{workflow} trust4 zero-clone exit", r.returncode, 0)
        check(f"{workflow} trust4 zero-clone fresh stubs",
              [pathlib.Path(wd, prefix + s).read_text()
               for s in ("_cdr3.out", "_report.tsv", "_airr.tsv")],
              ["", "", TRUST4_TEMPLATE])
        check(f"{workflow} trust4 zero-clone stale scratch removed",
              [s for s in ("_annot.fa", "_toassemble.fq", "_assembly.fa",
                           "_final.out", "_assembled_reads.fa")
               if pathlib.Path(wd, prefix + s).exists()], [])
        check(f"{workflow} trust4 zero-clone sentinel",
              pathlib.Path(wd, prefix + ".done").exists(), True)
        check(f"{workflow} trust4 zero-clone warning",
              "WARN: trust4 produced no/empty" in r.stdout, True)


def check_trust4_partial_and_failure(workflow):
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "trust4")
        prefix = trust4_prefix(rendered)
        seed_trust4_stale(wd, rendered)
        tenv, _ = tr_env(wd, {"files": {"_cdr3.out": "NEW PARTIAL CDR3\n"}, "exit": 0})
        r = H.run_shell(wd, rendered.shell, tenv)
        check(f"{workflow} trust4 partial exit", r.returncode, 0)
        check(f"{workflow} trust4 partial keeps new cdr3",
              pathlib.Path(wd, prefix + "_cdr3.out").read_text(), "NEW PARTIAL CDR3\n")
        check(f"{workflow} trust4 partial stubs missing tables",
              [pathlib.Path(wd, prefix + s).read_text()
               for s in ("_report.tsv", "_airr.tsv")],
              ["", TRUST4_TEMPLATE])
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(workflow, "trust4")
        prefix = trust4_prefix(rendered)
        seed_trust4_stale(wd, rendered)
        tenv, _ = tr_env(wd, {"files": {"_cdr3.out": "PARTIAL FAIL\n"}, "exit": 7})
        r = H.run_shell(wd, rendered.shell, tenv)
        check(f"{workflow} trust4 failure aborts", r.returncode != 0, True)
        check(f"{workflow} trust4 failure removes old sentinel",
              pathlib.Path(wd, prefix + ".done").exists(), False)
        check(f"{workflow} trust4 failure removes stale airr",
              pathlib.Path(wd, prefix + "_airr.tsv").exists(), False)
        check(f"{workflow} trust4 failure old scratch removed",
              pathlib.Path(wd, prefix + "_annot.fa").exists(), False)


def cleanup_workdir(td, rendered, header="barcode_28\tbarcode_15\tbarcode_12\n"):
    wd, _ = H.make_case(td)
    write(wd, rendered.inputs[0], header)
    write(wd, rendered.outputs[0], "stale marker\n")
    return wd


def setup_unsafe_cleanup(wd, rendered):
    write(wd, rendered.inputs[0], "barcode_28\n")
    rel = rendered.inputs[0]
    if "/../" in rel:
        # The kernel needs the pre-`..` component to exist for path traversal;
        # this lets a mutation without validation reach the rm (the fix exits
        # before touching any path).
        (pathlib.Path(wd) / rel.split("/../")[0]).mkdir(parents=True, exist_ok=True)
        (pathlib.Path(wd) / "tmp").mkdir(exist_ok=True)
    write(wd, "victim/keep.txt", "do not delete\n")


def check_cleanup(workflow):
    with tempfile.TemporaryDirectory() as td:
        rendered = H.render_rule(workflow, "cleanup")
        wd = cleanup_workdir(td, rendered)
        sample = rendered.row["sample"]
        write(wd, f"tmp/{sample}/mixcr/primary.bam", "scratch\n")
        write(wd, f"tmp/{sample}/trust4/toassemble.fq", "scratch\n")
        write(wd, "tmp/other-sample/keep.txt", "unrelated\n")
        r = H.run_shell(wd, rendered.shell, {})
        check(f"{workflow} cleanup safe exit", r.returncode, 0)
        check(f"{workflow} cleanup removes sample scratch",
              (pathlib.Path(wd) / "tmp" / sample).exists(), False)
        check(f"{workflow} cleanup preserves unrelated scratch",
              (pathlib.Path(wd) / "tmp/other-sample/keep.txt").exists(), True)
        check(f"{workflow} cleanup marker",
              pathlib.Path(wd, rendered.outputs[0]).read_text().startswith(f"2026-12-19"),
              True)
    with tempfile.TemporaryDirectory() as td:
        rendered = H.render_rule(workflow, "cleanup")
        wd = cleanup_workdir(td, rendered, header="wrong_header\n")
        sample = rendered.row["sample"]
        write(wd, f"tmp/{sample}/mixcr/primary.bam", "scratch\n")
        r = H.run_shell(wd, rendered.shell, {})
        check(f"{workflow} cleanup bad header refuses", r.returncode != 0, True)
        check(f"{workflow} cleanup bad header keeps scratch",
              (pathlib.Path(wd) / "tmp" / sample).exists(), True)
        check(f"{workflow} cleanup bad header clears stale marker",
              pathlib.Path(wd, rendered.outputs[0]).exists(), False)
    for bad in ("../victim", "a/b", ".hidden", "-rf"):
        with tempfile.TemporaryDirectory() as td:
            rendered = H.render_rule(workflow, "cleanup", sample_override=bad)
            wd, _ = H.make_case(td)
            setup_unsafe_cleanup(wd, rendered)
            r = H.run_shell(wd, rendered.shell, {})
            check(f"{workflow} cleanup rejects sample {bad!r}", r.returncode != 0, True)
            check(f"{workflow} cleanup {bad!r} preserves victim",
                  (pathlib.Path(wd) / "victim/keep.txt").exists(), True)
            check(f"{workflow} cleanup {bad!r} refusal message",
                  "refusing unsafe sample name" in r.stderr, True)
            check(f"{workflow} cleanup {bad!r} no marker written",
                  pathlib.Path(wd, rendered.outputs[0]).exists(), False)


def check_qc_metrics_shell():
    wf = H.load_workflow("qc_metrics.oxoflow")
    shell = H.subst(wf["rules"][0]["shell"], H.config_mapping(wf))
    barcode = "TCGA-AA-0001-01A-01R-1022-07"
    uuid = "11111111-2222-3333-4444-555555555555"
    header = ("barcode_28\tbarcode_15\tbarcode_12\tcancer_type\ttool\tchain\t"
              "cdr3_nt\tcdr3_aa\tv_gene\tj_gene\tc_gene\tread_count\t"
              "clone_fraction\tclone_count\tcount_unit\n")

    def fixture(wd, with_sample):
        for n in range(1, 5):
            mdir = pathlib.Path(wd) / f"shards/shard{n}/manifests"
            mdir.mkdir(parents=True, exist_ok=True)
            body = f"{uuid}\t{barcode}\tCOAD\t0\n" if (with_sample and n == 1) else ""
            (mdir / "metadata.tsv").write_text(
                "sample\tbarcode_28\tcancer_type\thas_chimeric\n" + body)
        if with_sample:
            d = pathlib.Path(wd) / f"shards/shard1/results/COAD/TCGA-AA-0001/{uuid}"
            d.mkdir(parents=True, exist_ok=True)
            (d / f"{barcode}.unified.tsv").write_text(header)

    check("qc_metrics shell_prelude is strict",
          "set -euo pipefail" in wf["defaults"].get("shell_prelude", ""), True)
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        fixture(wd, True)
        write(wd, "qc/sample_metrics.tsv", "STALE TABLE\n")
        write(wd, "qc/sample_metrics.tsv.tmp", "STALE TMP\n")
        r = H.run_shell(wd, shell, {})
        check("qc_metrics shard-layout success exit", r.returncode, 0)
        out = pathlib.Path(wd) / "qc/sample_metrics.tsv"
        check("qc_metrics replaces stale table",
              out.exists() and "STALE TABLE" not in out.read_text(), True)
        check("qc_metrics removes temp", (pathlib.Path(wd) / "qc/sample_metrics.tsv.tmp").exists(), False)
        rows = list(csv.DictReader(open(out), delimiter="\t"))
        check("qc_metrics row count/sample", (len(rows), rows[0]["barcode_28"] if rows else None),
              (1, barcode))
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        fixture(wd, False)
        write(wd, "qc/sample_metrics.tsv", "STALE TABLE\n")
        write(wd, "qc/sample_metrics.tsv.tmp", "STALE TMP\n")
        r = H.run_shell(wd, shell, {})
        check("qc_metrics failure aborts", r.returncode != 0, True)
        check("qc_metrics failure clears stale table",
              (pathlib.Path(wd) / "qc/sample_metrics.tsv").exists(), False)
        check("qc_metrics failure clears stale temp",
              (pathlib.Path(wd) / "qc/sample_metrics.tsv.tmp").exists(), False)
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        fixture(wd, True)
        write(wd, "qc/sample_metrics.tsv", "STALE TABLE\n")
        fake = pathlib.Path(wd) / "bin/python"
        fake.write_text(
            "#!/bin/sh\n"
            "out=\"\"\n"
            "while [ $# -gt 0 ]; do\n"
            "  case \"$1\" in --output) out=\"$2\"; shift 2 ;; *) shift ;; esac\n"
            "done\n"
            "mkdir -p \"$(dirname \"$out\")\"\n"
            "printf 'partial\\trow\\n' > \"$out\"\n"
            "exit 1\n")
        fake.chmod(0o755)
        r = H.run_shell(wd, shell, {})
        check("qc_metrics partial temp failure aborts", r.returncode != 0, True)
        check("qc_metrics partial temp not published",
              (pathlib.Path(wd) / "qc/sample_metrics.tsv").exists(), False)
        check("qc_metrics partial temp cleaned",
              (pathlib.Path(wd) / "qc/sample_metrics.tsv.tmp").exists(), False)
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        d = pathlib.Path(wd) / f"results/COAD/TCGA-AA-0001/{uuid}"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{barcode}.unified.tsv").write_text(header)
        mdir = pathlib.Path(wd) / "test/fixtures"
        mdir.mkdir(parents=True, exist_ok=True)
        (mdir / "metadata.tsv").write_text(
            "sample\tbarcode_28\tcancer_type\thas_chimeric\n"
            f"{uuid}\t{barcode}\tCOAD\t0\n")
        r = H.run_shell(wd, shell, {})
        check("qc_metrics main-layout auto-discovery exit", r.returncode, 0)
        out = pathlib.Path(wd) / "qc/sample_metrics.tsv"
        rows = list(csv.DictReader(open(out), delimiter="\t")) if out.exists() else []
        check("qc_metrics main-layout sample row",
              (len(rows), rows[0]["barcode_28"] if rows else None), (1, barcode))
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        d = pathlib.Path(wd) / f"custom/results/COAD/TCGA-AA-0001/{uuid}"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{barcode}.unified.tsv").write_text(header)
        pathlib.Path(wd, "custom").mkdir(exist_ok=True)
        (pathlib.Path(wd) / "custom/meta.tsv").write_text(
            "sample\tbarcode_28\tcancer_type\thas_chimeric\n"
            f"{uuid}\t{barcode}\tCOAD\t0\n")
        custom = H.subst(wf["rules"][0]["shell"], H.config_mapping(
            wf, {"results_roots": "custom/results", "manifests": "custom/meta.tsv"}))
        r = H.run_shell(wd, custom, {})
        check("qc_metrics config override exit", r.returncode, 0)
        out = pathlib.Path(wd) / "qc/sample_metrics.tsv"
        rows = list(csv.DictReader(open(out), delimiter="\t")) if out.exists() else []
        check("qc_metrics config override sample row",
              (len(rows), rows[0]["barcode_28"] if rows else None), (1, barcode))

SETUP_STUB = r'''#!/bin/sh
case "${0##*/}" in
  mixcr)
    case "${1:-}" in
      -v) echo "MiXCR 4.7.0 (stub)" ;;
      --help) echo "MiXCR help (stub)"; echo "licence accepted (stub)" ;;
      *) echo "unexpected mixcr arguments: $*" >&2; exit 2 ;;
    esac ;;
  samtools)
    case "${1:-}" in
      --version) echo "samtools 1.25 (stub)"; echo "Using htslib 1.21" ;;
      *) echo "unexpected samtools arguments: $*" >&2; exit 2 ;;
    esac ;;
  run-trust4)
    echo "TRUST4 v1.1.5-r573 usage: ./run-trust4 [OPTIONS]:"
    echo "  -b STRING: path to bam file"
    exit "${STUB_TRUST4_RC:-0}" ;;
esac
'''


def setup_case(tmp, installed=("mixcr", "samtools", "run-trust4")):
    """Isolated workdir with deterministic setup tool stubs (or missing tools)."""
    wd, bindir = H.make_case(tmp)
    for name in ("mixcr", "samtools", "run-trust4"):
        p = bindir / name
        if name in installed:
            p.write_text(SETUP_STUB)
            p.chmod(0o755)
        else:
            p.unlink()
    return wd, bindir


def setup_env(bindir, extra=None):
    env = {"PATH": f"{bindir}:/usr/bin:/bin"}
    if extra:
        env.update(extra)
    return env


def run_setup_rule(wd, bindir, rule, extra=None):
    rendered = H.render_rule("setup.oxoflow", rule, row={"sample": "setup"})
    return H.run_shell(wd, rendered.shell, setup_env(bindir, extra)), rendered


def check_setup_shells():
    wf = H.load_workflow("setup.oxoflow")
    shells = {r["name"]: r["shell"] for r in wf["rules"]}
    for rule in ("verify_mixcr", "verify_samtools", "verify_trust4", "verify_summary"):
        check(f"setup {rule} has strict mode", "set -euo pipefail" in shells[rule], True)
    check("setup verify_mixcr checks command", "command -v mixcr" in shells["verify_mixcr"], True)
    check("setup verify_samtools checks command", "command -v samtools" in shells["verify_samtools"], True)
    check("setup verify_trust4 checks command", "command -v run-trust4" in shells["verify_trust4"], True)

    # The licence prelude must reject missing/empty/undeclared env files without
    # ever echoing their contents.
    prelude = wf["defaults"]["shell_prelude"]
    check("setup prelude requires non-empty env", "[ -s " in prelude, True)
    check("setup prelude requires licence declaration", "MI_LICENSE" in prelude, True)
    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)
        h0 = base / "home-missing"; h0.mkdir()
        wd, bindir = setup_case(base / "case-missing")
        r = H.run_shell(wd, prelude, setup_env(bindir, {"HOME": str(h0)}))
        check("setup prelude fails when env file missing", r.returncode != 0, True)

        for label, content in (
            ("empty", ""),
            ("no-declaration", "export MAX_MEMORY_OVERRIDE=12000\n"),
        ):
            home = base / f"home-{label}"
            envdir = home / ".config/tcga-mixcr"
            envdir.mkdir(parents=True)
            (envdir / "env").write_text(content)
            wd, bindir = setup_case(base / f"case-{label}")
            r = H.run_shell(wd, prelude, setup_env(bindir, {"HOME": str(home)}))
            check(f"setup prelude fails when env file {label}", r.returncode != 0, True)

        home = base / "home-ok"
        envdir = home / ".config/tcga-mixcr"
        envdir.mkdir(parents=True)
        secret_stub = "stub-not-a-real-license"
        (envdir / "env").write_text(
            f"export MI_LICENSE={secret_stub}\n"
            "export MAX_MEMORY_OVERRIDE=12000\n")
        wd, bindir = setup_case(base / "case-ok")
        r = H.run_shell(wd, prelude, setup_env(bindir, {"HOME": str(home)}))
        check("setup prelude accepts declared licence env", r.returncode, 0)
        check("setup prelude does not echo env contents",
              secret_stub in (r.stdout + r.stderr), False)

    with tempfile.TemporaryDirectory() as td:
        wd, bindir = setup_case(td)
        r, _ = run_setup_rule(wd, bindir, "verify_mixcr")
        check("setup verify_mixcr present exit", r.returncode, 0)
        out = pathlib.Path(wd) / "logs/verify_mixcr.txt"
        text = out.read_text() if out.exists() else ""
        check("setup verify_mixcr present output",
              ("MiXCR 4.7.0" in text and "--help" in text), True)

        r, _ = run_setup_rule(wd, bindir, "verify_samtools")
        check("setup verify_samtools present exit", r.returncode, 0)
        out = pathlib.Path(wd) / "logs/verify_samtools.txt"
        check("setup verify_samtools present output",
              "samtools 1.25" in (out.read_text() if out.exists() else ""), True)

        r, _ = run_setup_rule(wd, bindir, "verify_trust4")
        check("setup verify_trust4 present exit", r.returncode, 0)
        out = pathlib.Path(wd) / "logs/verify_trust4.txt"
        check("setup verify_trust4 present usage output",
              "TRUST4 v1.1.5" in (out.read_text() if out.exists() else ""), True)
        check("setup verify_trust4 removes probe temp",
              (pathlib.Path(wd) / "logs/verify_trust4.txt.probe").exists(), False)

        r, _ = run_setup_rule(wd, bindir, "verify_trust4", {"STUB_TRUST4_RC": "1"})
        check("setup verify_trust4 accepts usage with non-zero probe exit", r.returncode, 0)

        r, _ = run_setup_rule(wd, bindir, "verify_summary")
        check("setup verify_summary present exit", r.returncode, 0)
        out = pathlib.Path(wd) / "logs/verify_summary.txt"
        summary = out.read_text() if out.exists() else ""
        check("setup verify_summary present sections",
              all(x in summary for x in ("== mixcr ==", "== samtools ==", "== trust4 ==")), True)

        # A present-but-broken tool without usage text must also fail closed.
        broken_mixcr = bindir / "mixcr"
        broken_mixcr.write_text(
            "#!/bin/sh\n"
            "if [ \"$1\" = -v ]; then echo 'MiXCR 4.7.0 (stub)'; exit 0; fi\n"
            "echo 'licence rejected' >&2; exit 1\n")
        broken_mixcr.chmod(0o755)
        r, _ = run_setup_rule(wd, bindir, "verify_mixcr")
        check("setup verify_mixcr rejects failing help/licence probe", r.returncode != 0, True)

        broken = bindir / "run-trust4"
        broken.write_text("#!/bin/sh\necho 'internal failure' >&2\nexit 1\n")
        broken.chmod(0o755)
        r, _ = run_setup_rule(wd, bindir, "verify_trust4")
        check("setup verify_trust4 rejects non-usage failure", r.returncode != 0, True)

        # A present-but-failing samtools (prints a plausible version, then
        # exits non-zero) must also fail closed; a regression adding
        # `|| true` after `samtools --version` would otherwise mask it.
        broken_sam = bindir / "samtools"
        broken_sam.write_text(
            "#!/bin/sh\n"
            "echo 'samtools 1.25 (stub)'\n"
            "echo 'samtools: internal failure' >&2\n"
            "exit 1\n")
        broken_sam.chmod(0o755)
        r, _ = run_setup_rule(wd, bindir, "verify_samtools")
        check("setup verify_samtools rejects present-but-failing samtools",
              r.returncode != 0, True)

    for tool, rule in (("mixcr", "verify_mixcr"),
                       ("samtools", "verify_samtools"),
                       ("run-trust4", "verify_trust4")):
        with tempfile.TemporaryDirectory() as td:
            installed = tuple(t for t in ("mixcr", "samtools", "run-trust4") if t != tool)
            wd, bindir = setup_case(td, installed=installed)
            r, rendered = run_setup_rule(wd, bindir, rule)
            check(f"setup {rule} fails closed when {tool} absent", r.returncode != 0, True)
            check(f"setup {rule} absent diagnostic mentions {tool}", tool in r.stderr, True)
            out = pathlib.Path(wd) / rendered.outputs[0]
            check(f"setup {rule} absent leaves no output", out.exists(), False)

    with tempfile.TemporaryDirectory() as td:
        wd, bindir = setup_case(td)
        r, rendered = run_setup_rule(wd, bindir, "verify_summary")
        check("setup verify_summary fails on missing probes", r.returncode != 0, True)
        for name in ("verify_mixcr.txt", "verify_samtools.txt", "verify_trust4.txt"):
            (pathlib.Path(wd) / "logs" / name).write_text("")
        r, rendered = run_setup_rule(wd, bindir, "verify_summary")
        check("setup verify_summary fails on empty probes", r.returncode != 0, True)
        check("setup verify_summary failure leaves no output",
              (pathlib.Path(wd) / rendered.outputs[0]).exists(), False)


def check_setup_mutation():
    legacy = ("(run-trust4 --help 2>&1 || run-trust4 2>&1 | head -30 || true) "
              "> {output[0]} 2>&1; test -s {output[0]}")
    with tempfile.TemporaryDirectory() as td:
        wd, bindir = setup_case(td, installed=("mixcr", "samtools"))
        rendered = H.render_rule(
            "setup.oxoflow", "verify_trust4", row={"sample": "setup"},
            shell_transform=lambda _shell: legacy)
        r = H.run_shell(wd, rendered.shell, setup_env(bindir))
        check("mutation caught: legacy setup trust4 probe false-greens on missing tool",
              r.returncode, 0)

    # A `|| true` regression after `samtools --version` would let a
    # present-but-failing samtools false-green (the guard above fails it).
    legacy_samtools = "samtools --version > {output[0]} 2>&1 || true; test -s {output[0]}"
    with tempfile.TemporaryDirectory() as td:
        wd, bindir = setup_case(td)
        broken_sam = bindir / "samtools"
        broken_sam.write_text("#!/bin/sh\necho 'samtools 1.25 (stub)'\nexit 1\n")
        broken_sam.chmod(0o755)
        rendered = H.render_rule(
            "setup.oxoflow", "verify_samtools", row={"sample": "setup"},
            shell_transform=lambda _shell: legacy_samtools)
        r = H.run_shell(wd, rendered.shell, setup_env(bindir))
        check("mutation caught: `|| true` samtools probe false-greens on failing tool",
              r.returncode, 0)


def check_workflow_parity():
    docs = {w: H.load_workflow(w) for w in WORKFLOWS}
    main, shard = docs["main.oxoflow"], docs["shard.oxoflow"]
    main_rules = {r["name"]: r for r in main["rules"]}
    shard_rules = {r["name"]: r for r in shard["rules"]}
    check("parity rule names", [r["name"] for r in main["rules"]],
          [r["name"] for r in shard["rules"]])
    for name in main_rules:
        check(f"parity {name} outputs",
              main_rules[name].get("output"), shard_rules[name].get("output"))
        check(f"parity {name} inputs",
              main_rules[name].get("input"), shard_rules[name].get("input"))
        check(f"parity {name} threads/priority",
              (main_rules[name].get("resources", {}).get("threads"),
               main_rules[name].get("priority")),
              (shard_rules[name].get("resources", {}).get("threads"),
               shard_rules[name].get("priority")))
    check("parity shell_prelude", main["defaults"].get("shell_prelude"),
          shard["defaults"].get("shell_prelude"))
    check("parity dispatch_order", main.get("engine", {}).get("dispatch_order"),
          shard.get("engine", {}).get("dispatch_order"))
    check("parity environment", main["defaults"].get("environment"),
          shard["defaults"].get("environment"))
    for name in main_rules:
        for token in (
            'rm -f $PREFIX.done $PREFIX.clones.tsv' if name == "mixcr" else None,
            'ch="ambiguous"' if name == "mixcr" else None,
            'samtools view -F 0x904' if name == "mixcr" else None,
            'rm -f -- "$P.done" "$P"_*' if name == "trust4" else None,
            'refusing unsafe sample name' if name == "cleanup" else None,
            'rm -rf -- "$D"' if name == "cleanup" else None,
            'rm -f {output[1]}; python scripts/standardize_clonotypes.py'
            if name == "standardize" else None,
        ):
            if token is None:
                continue
            check(f"parity main/{name} has {token!r}", token in main_rules[name]["shell"], True)
            check(f"parity shard/{name} has {token!r}", token in shard_rules[name]["shell"], True)
    check("main mixcr declares readinfo",
          any(".mixcr.readinfo.tsv" in o for o in main_rules["mixcr"]["output"]), True)
    check("main mixcr description has no stale chimeric merge claim",
          "merges chimeric BAM" in main_rules["mixcr"]["description"], False)
    check("main mixcr comment has no stale 48G budget",
          "48G x 5" in main_rules["mixcr"]["shell"], False)


def check_mutations():
    # 1. reverting the MiXCR stale-output cleanup lets a stale TRA export leak
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(
            "main.oxoflow", "mixcr",
            shell_transform=lambda s: re.sub(
                r"rm -f \$PREFIX\.done \$PREFIX\.clones\.tsv.*?contigs\.clns\n",
                "rm -f $PREFIX.done\n", s, count=1, flags=re.S))
        prefix = mixcr_prefix(rendered)
        seed_mixcr_stale(wd, rendered)
        senv, _ = sam_env(wd, {"first_record": sample_record(163, 48)})
        menv, _ = mix_env(wd, {
            "clone_files": {"IGH": mixcr_table([{"aa": "NEWIGH", "count": 1}])},
            "qc": '{"new": true}\n', "exit": 0})
        H.run_shell(wd, rendered.shell, {**senv, **menv})
        leaked = "COLDTRA" in pathlib.Path(wd, prefix + ".clones.tsv").read_text()
        check("mutation caught: reverting mixcr stale cleanup leaks stale TRA", leaked, True)

    # 2. reverting the TRUST4 pre-launch cleanup lets stale AIRR survive zero-clone
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(
            "shard.oxoflow", "trust4",
            shell_transform=lambda s: s.replace(
                'rm -f -- "$P.done" "$P"_*', 'rm -f -- "$P.done"'))
        prefix = trust4_prefix(rendered)
        seed_trust4_stale(wd, rendered)
        tenv, _ = tr_env(wd, {"files": {}, "exit": 0})
        H.run_shell(wd, rendered.shell, tenv)
        leaked = "COLDAIRR" in pathlib.Path(wd, prefix + "_airr.tsv").read_text()
        check("mutation caught: reverting trust4 cleanup leaks stale AIRR", leaked, True)

    # 3. removing empty-chain -> ambiguous mapping files the clone under ""
    with tempfile.TemporaryDirectory() as td:
        wd, _ = H.make_case(td)
        rendered = H.render_rule(
            "main.oxoflow", "mixcr",
            shell_transform=lambda s: s.replace(
                'if [ -z "$ch" ]; then ch="ambiguous"; fi', ':'))
        prefix = mixcr_prefix(rendered)
        senv, _ = sam_env(wd, {"first_record": sample_record(163, 48)})
        menv, _ = mix_env(wd, {
            "clone_files": {"": mixcr_table([{"aa": "CARDAMBIG", "count": 1}])},
            "qc": "[]\n", "exit": 0})
        H.run_shell(wd, rendered.shell, {**senv, **menv})
        rows = list(csv.DictReader(open(wd / (prefix + ".clones.tsv")), delimiter="\t"))
        check("mutation caught: removing ambiguous mapping yields empty chain",
              [r["chain"] for r in rows], [""])

    # 4. removing sample-name validation lets the cleanup guard delete ../victim
    with tempfile.TemporaryDirectory() as td:
        rendered = H.render_rule(
            "main.oxoflow", "cleanup", sample_override="../victim",
            shell_transform=lambda s: re.sub(
                r'case "\$SAMPLE" in\n.*?\nesac\n', '', s, count=1, flags=re.S))
        wd, _ = H.make_case(td)
        setup_unsafe_cleanup(wd, rendered)
        H.run_shell(wd, rendered.shell, {})
        check("mutation caught: removing cleanup validation deletes ../victim",
              (pathlib.Path(wd) / "victim/keep.txt").exists(), False)


def main():
    for workflow in WORKFLOWS:
        check_mixcr_normal(workflow)
        check_mixcr_zero_clone(workflow)
        check_mixcr_layout_and_standardize(workflow)
        check_mixcr_failure_injection(workflow)
        check_trust4_normal(workflow)
        check_trust4_zero_clone(workflow)
        check_trust4_partial_and_failure(workflow)
        check_cleanup(workflow)
    check_mixcr_empty_readinfo()
    check_standardize_failure_keeps_old_table()
    check_qc_metrics_shell()
    check_setup_shells()
    check_setup_mutation()
    check_workflow_parity()
    check_mutations()
    total = PASSES + FAILURES
    print(f"{PASSES}/{total} cases pass")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
