#!/usr/bin/env python3
"""Static reproducibility checks for pins, metadata, README and CI.

Covers the 2026-12 audit finding on reproducibility:
  * pixi.toml uses exact `==` pins for every dependency;
  * pixi.lock is committed and resolves those exact linux-64 builds;
  * metadata.json / README / AGENTS advertise the versions actually pinned;
  * CI installs the bench engine release (v0.36.1) by pinned tag + SHA-256,
    not the mutable `latest` asset, and runs the audit self-tests.

Run: python3 -I test/pins_metadata_selftest.py
"""
import json
import pathlib
import sys
import tomllib

ROOT = pathlib.Path(__file__).resolve().parent.parent
PINS = {
    "mixcr": "==4.7.0",
    "python": "==3.12.16",
    "samtools": "==1.25",
    "trust4": "==1.1.5",
}
CI_SHA256 = "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f"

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


def pin_problems(deps):
    problems = []
    for name, want in PINS.items():
        got = deps.get(name)
        if got != want:
            problems.append(f"{name}: {got!r} != {want!r}")
        if isinstance(got, str) and not got.startswith("=="):
            problems.append(f"{name}: not an exact pin ({got})")
    return problems


def main():
    with open(ROOT / "pixi.toml", "rb") as f:
        pixi = tomllib.load(f)
    deps = pixi.get("dependencies", {})
    check("pixi exact pin problems", pin_problems(deps), [])
    check("pixi platforms", pixi.get("workspace", {}).get("platforms"), ["linux-64"])
    check("pixi mutation: loose range is caught",
          bool(pin_problems({**PINS, "samtools": ">=1.17"})), True)

    lock = (ROOT / "pixi.lock").read_text()
    for token in (
        "samtools-1.25-h9dcdb79_0.conda",
        "trust4-1.1.5-h5ca1c30_0.tar.bz2",
        "mixcr-4.7.0-0.tar.bz2",
        "python-3.12.16-h5f976f7_0_cpython.conda",
        "linux-64",
    ):
        check(f"pixi.lock contains {token}", token in lock, True)
    check("pixi.lock has no absolute host path", "/Users/" in lock or "/tmp/" in lock, False)

    meta = json.loads((ROOT / "metadata.json").read_text())
    toolchain = meta["installation"]["toolchain"]
    for token in ("mixcr 4.7.0", "trust4 1.1.5", "samtools 1.25",
                  "python 3.12.16", "pixi.lock"):
        check(f"metadata toolchain mentions {token}", token in toolchain, True)

    for wf_name, want_mem in (("main.oxoflow", {"mixcr": "64G", "trust4": "24G"}),
                              ("shard.oxoflow", {"mixcr": "64G", "trust4": "64G"})):
        with open(ROOT / wf_name, "rb") as f:
            wf = tomllib.load(f)
        actual = {r["name"]: r["resources"]["memory"]
                  for r in wf["rules"] if r["name"] in want_mem}
        check(f"{wf_name} memory matches metadata compute", actual, want_mem)
    check("metadata compute documents main memory",
          "main.oxoflow (example) uses 64 GB for mixcr and 24 GB for trust4"
          in meta["compute"], True)
    check("metadata compute documents shard memory",
          "shard.oxoflow (production) uses 64 GB for both" in meta["compute"], True)

    readme = (ROOT / "README.md").read_text()
    for token in ("mixcr 4.7.0", "trust4 1.1.5", "samtools 1.25",
                  "python 3.12.16", "pixi.lock", "mixcr.readinfo.tsv"):
        check(f"README mentions {token}", token in readme, True)
    agents = (ROOT / "AGENTS.md").read_text()
    check("AGENTS mentions samtools 1.25", "samtools 1.25" in agents, True)

    ci = (ROOT / ".github/workflows/ci.yml").read_text()
    check("CI pins engine tag v0.36.1", "OXO_FLOW_VERSION: v0.36.1" in ci, True)
    check("CI pins engine SHA-256", CI_SHA256 in ci, True)
    check("CI uses versioned asset path",
          "releases/download/${OXO_FLOW_VERSION}/oxo-flow-${OXO_FLOW_VERSION}" in ci, True)
    check("CI does not use mutable latest asset",
          ("releases/latest/download" in ci) or ("oxo-flow-latest-" in ci), False)
    for test_file in ("rule_shells_selftest.py", "pins_metadata_selftest.py",
                      "python_mutations_selftest.py",
                      "verify_batch_audit_selftest.py"):
        check(f"CI runs {test_file}", test_file in ci, True)

    # --- usability/documentation consistency guards (PR #12 review) ---
    run_sh = (ROOT / "test/run.sh").read_text()
    for wf in ("main.oxoflow", "shard.oxoflow", "setup.oxoflow", "qc_metrics.oxoflow"):
        check(f"test/run.sh lists workflow {wf}", wf in run_sh, True)
    check("test/run.sh validates every workflow", '"$OXO" validate "$wf"' in run_sh, True)
    check("test/run.sh lints every workflow", '"$OXO" lint "$wf"' in run_sh, True)
    check("test/run.sh dry-runs setup", '"$OXO" dry-run setup.oxoflow' in run_sh, True)
    check("README describes run.sh lint coverage",
          "validates and lints all four" in " ".join(readme.split()), True)

    selftests = sorted(p.name for p in (ROOT / "test").iterdir()
                       if p.is_file() and "_selftest." in p.name)
    check("found test selftests", bool(selftests), True)
    for name in selftests:
        check(f"CI runs {name}", name in ci, True)
        check(f"README documents {name}", name in readme, True)

    check("README documents MAX_MEMORY_OVERRIDE",
          "export MAX_MEMORY_OVERRIDE=12000" in readme, True)
    check("README documents override helper",
          "scripts/set_mixcr_mem_override.sh" in readme, True)
    check("metadata documents MAX_MEMORY_OVERRIDE",
          "MAX_MEMORY_OVERRIDE=12000" in json.dumps(meta), True)
    check("AGENTS documents MAX_MEMORY_OVERRIDE",
          "MAX_MEMORY_OVERRIDE=12000" in agents, True)

    cutover = (ROOT / "scripts/cutover_cluster_backend.sh").read_text()
    check("cutover script points to moved runbook",
          "docs/internal/cutover_runbook.md" in cutover, True)
    check("cutover script has no stale runbook path",
          "docs/cutover_runbook.md" in cutover, False)
    check("moved cutover runbook exists",
          (ROOT / "docs/internal/cutover_runbook.md").is_file(), True)
    shard = (ROOT / "shard.oxoflow").read_text()
    check("shard override example names shard workflow",
          "oxo-flow run shard.oxoflow trust4_bcrtcr_fa=" in shard, True)
    check("shard override example does not name main",
          "oxo-flow run main.oxoflow" in shard, False)
    check("README cutover block exports NODES",
          'NODES="<NODE_A> <NODE_B> <NODE_C> <NODE_D>"' in readme, True)
    runbook = (ROOT / "docs/internal/cutover_runbook.md").read_text()
    check("runbook cutover exports NODES", 'NODES="<NODE_A>' in runbook, True)
    check("cutover script declares NODES required",
          "NODES=${NODES:?set your node names" in cutover, True)

    readme_norm = " ".join(readme.split())
    check("README relative paths resolve at workflow file",
          "relative to the directory containing the workflow file" in readme, True)
    check("README has no cwd-relative path claim",
          "relative to the directory you run from" in readme, False)
    main = (ROOT / "main.oxoflow").read_text()
    check("main relative paths doc matches engine",
          "relative to the workflow file" in main
          and "relative to the working directory" not in main, True)
    check("shard relative paths doc matches engine",
          "relative to the workflow file" in shard
          and "relative to the working directory" not in shard, True)

    qc = (ROOT / "qc_metrics.oxoflow").read_text()
    check("qc_metrics has no licence prelude",
          'shell_prelude = "set -euo pipefail"' in qc, True)
    check("README states qc_metrics does not read licence",
          "does **not** read the licence" in readme_norm, True)
    check("README does not list qc_metrics as licence prelude to edit",
          "`main.oxoflow`, `shard.oxoflow`, `setup.oxoflow` and `qc_metrics.oxoflow`"
          in readme_norm, False)

    for rel in ("manifests/metadata.tsv", "manifests/test_samples_metadata.tsv",
                "test/fixtures/metadata.tsv"):
        header = (ROOT / rel).read_text().splitlines()[0].split("\t")
        check(f"{rel} has file_size_bytes", "file_size_bytes" in header, True)
    metrics = (ROOT / "docs/metrics_reference.md").read_text()
    check("metrics docs has no stale shard-size claim",
          "the shard metadata has no size column" in metrics, False)
    check("README has no stale shard-size claim",
          "`shard.oxoflow` manifests omit it" in readme, False)
    sample_metrics_py = (ROOT / "scripts/sample_metrics.py").read_text()
    check("sample_metrics docstring has no stale shard-size claim",
          "intentionally omits file_size_bytes" in sample_metrics_py, False)

    check("README does not promise every qc column documented",
          "every `qc/sample_metrics.tsv` column" in readme_norm, False)
    check("metrics reference does not promise every column",
          "define every column" in " ".join(metrics.split()).lower(), False)
    for col in ("sample_id", "barcode_28", "cancer_type",
                "mixcr_count_unit", "trust4_count_unit", "rarefy_depth"):
        check(f"metrics docs define {col}", f"`{col}`" in metrics, True)
    check("metrics docs typo fixed", "Uniform-table" not in metrics, True)
    check("metrics docs use Unified-table", "Unified-table" in metrics, True)
    rationale = (ROOT / "docs/scientific_rationale.md").read_text()
    check("rationale restores TCGA-ACC citation specificity",
          "TCGA-ACC TRUST4 re-analysis (Cancer Med 2025)" in rationale, True)
    check("main workflow has no stale 2026-11-15 comment",
          "2026-11-15" in main, False)
    check("shard workflow has no stale 2026-11-15 comment",
          "2026-11-15" in shard, False)
    check("README does not claim every rule clears all previous outputs",
          "each rule clears its own previous outputs and scratch" in readme_norm, False)

    with open(ROOT / "setup.oxoflow", "rb") as f:
        setup_wf = tomllib.load(f)
    for rule in setup_wf["rules"]:
        check(f"setup {rule['name']} shell has strict mode",
              "set -euo pipefail" in rule["shell"], True)
    setup_text = (ROOT / "setup.oxoflow").read_text()
    for marker in ("command -v mixcr", "command -v samtools", "command -v run-trust4"):
        check(f"setup shell has {marker}", marker in setup_text, True)
    check("setup prelude requires non-empty env", "[ -s " in setup_text, True)
    check("setup prelude requires licence declaration", "MI_LICENSE" in setup_text, True)
    rule_selftest = (ROOT / "test/rule_shells_selftest.py").read_text()
    check("rule shell selftest covers setup workflow",
          "def check_setup_shells" in rule_selftest
          and 'H.render_rule("setup.oxoflow"' in rule_selftest, True)

    total = PASSES + FAILURES
    print(f"{PASSES}/{total} cases pass")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
