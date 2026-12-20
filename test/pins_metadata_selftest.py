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

    total = PASSES + FAILURES
    print(f"{PASSES}/{total} cases pass")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
