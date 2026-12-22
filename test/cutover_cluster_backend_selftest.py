#!/usr/bin/env python3
"""Fail-closed guard for scripts/cutover_cluster_backend.sh NODES handling.

The 2026-12-23 review (r2) found that the script claimed NODES is required
with "no default", but still fell back to `node$n` when NODES had fewer
names than requested shards — silently writing slurm profiles that target
`--nodelist=node3`/`node4` nodes which may not exist. The fix fails closed;
this test pins that behavior:

  1. NODES shorter than the requested shards => exit non-zero, an explicit
     diagnostic on stderr, and NO profile for the unnamed shards;
  2. NODES covering --shards in apply mode writes each shard profile with
     the right `--nodelist` name (no `node$n` invention);
  3. dry-run with sufficient NODES still writes nothing.

The script runs in an isolated temp copy of the repo tree with a stub
`oxo-flow` and `md5sum`, so it never touches the real checkout.

Run: python3 -I test/cutover_cluster_backend_selftest.py
"""
import os
import pathlib
import shutil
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


OXO_STUB = "#!/bin/sh\necho \"stub $1 ok\"\nexit 0\n"
MD5_STUB = '#!/bin/sh\necho "deadbeef  $*"\n'
GROUPS_TSV = "group\tsamples\ng1\tsample1,sample2\n"


def make_tree(base):
    """Isolated copy of the files cutover_cluster_backend.sh operates on."""
    repo = base / "repo"
    (repo / "scripts").mkdir(parents=True)
    for name in ("cutover_cluster_backend.sh", "backfill_sentinels.sh"):
        shutil.copy(ROOT / "scripts" / name, repo / "scripts" / name)
    (repo / "scripts" / "check_tsv_integrity.py").write_text("# stub\n")
    shutil.copy(ROOT / "shard.oxoflow", repo / "shard.oxoflow")
    for n in (1, 2, 3, 4):
        shard = repo / "shards" / f"shard{n}"
        (shard / "manifests").mkdir(parents=True)
        (shard / "results").mkdir()
        (shard / "manifests" / "groups.tsv").write_text(GROUPS_TSV)
    bindir = base / "bin"
    bindir.mkdir()
    for name, source in (("oxo-flow", OXO_STUB), ("md5sum", MD5_STUB)):
        p = bindir / name
        p.write_text(source)
        p.chmod(0o755)
    return repo, bindir


def run_cutover(repo, bindir, args, nodes):
    env = {
        "PATH": f"{bindir}:/usr/bin:/bin",
        "OXO": str(bindir / "oxo-flow"),
    }
    if nodes is not None:
        env["NODES"] = nodes
    return subprocess.run(
        ["bash", str(repo / "scripts" / "cutover_cluster_backend.sh")] + args,
        capture_output=True, text=True, timeout=120, env=env)


def profile(repo, n):
    p = repo / "shards" / f"shard{n}" / "profiles" / "slurm.toml"
    return p.read_text() if p.exists() else None


def main():
    with tempfile.TemporaryDirectory() as td:
        base = pathlib.Path(td)

        # 1. NODES shorter than the shards: fail closed, write nothing for
        #    the unnamed shards (apply mode, so a silent fallback would
        #    actually have produced profiles).
        repo, bindir = make_tree(base / "case-fail")
        r = run_cutover(repo, bindir, ["--apply"], nodes="n1 n2")
        check("fewer NODES than shards exits non-zero", r.returncode != 0, True)
        check("fewer NODES diagnostic names the missing shard",
              "shard 3" in r.stderr and "NODES" in r.stderr, True)
        check("fewer NODES diagnostic rejects defaults",
              "No default node name" in r.stderr, True)
        check("shard1 profile still written before the failure",
              (profile(repo, 1) or "").count("--nodelist=n1"), 1)
        check("no invented profile for shard3", profile(repo, 3), None)
        check("no invented profile for shard4", profile(repo, 4), None)

        # 2. NODES covering --shards: apply mode writes the right nodelists.
        repo, bindir = make_tree(base / "case-ok")
        r = run_cutover(repo, bindir, ["--apply", "--shards", "1,2"], nodes="n1 n2")
        check("sufficient NODES apply exits 0", r.returncode, 0)
        check("shard1 nodelist n1", (profile(repo, 1) or "").count("--nodelist=n1"), 1)
        check("shard2 nodelist n2", (profile(repo, 2) or "").count("--nodelist=n2"), 1)
        check("no node3/node4 fallback names anywhere",
              any(f"--nodelist=node{c}" in (profile(repo, i) or "")
                  for i in (1, 2) for c in (3, 4)), False)
        check("apply deploys the shard workflow",
              (repo / "shards/shard1/shard.oxoflow").exists(), True)

        # 3. Dry-run with sufficient NODES writes nothing.
        repo, bindir = make_tree(base / "case-dry")
        r = run_cutover(repo, bindir, ["--shards", "1,2"], nodes="n1 n2")
        check("dry-run exits 0", r.returncode, 0)
        check("dry-run writes no profiles",
              [p for p in base.glob("case-dry/repo/shards/*/profiles/slurm.toml")],
              [])

    total = PASSES + FAILURES
    print(f"{PASSES}/{total} cases pass")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
