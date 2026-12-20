#!/usr/bin/env python3
"""Deterministic harness for executing the real oxo-flow rule shells.

Why this exists: the audit fixes live in bash blocks inside main.oxoflow and
shard.oxoflow. Static regex checks cannot prove that stale files are removed
before a rerun, that an empty chain becomes `ambiguous`, that readinfo is
written for single-end/paired-end inputs, or that the cleanup guard refuses a
traversing sample name. This harness renders the workflow shell templates with
a fixture sample and runs them under bash with `set -euo pipefail`, replacing
only the external tools (`samtools`, `mixcr`, `run-trust4`, `date`) with
deterministic boundary stubs.

Honest scope: the license `shell_prelude` is NOT executed (no license access,
and license contents are never read or echoed); only its strict-mode part
(`set -euo pipefail`) is applied. All other shell logic -- stale-output
cleanup, merge, readinfo, zero-clone stubs, sentinel ordering, tmp reclamation
and the cleanup safety guard -- is the exact workflow shell text.

Python stdlib only (tomllib requires 3.11+; CI uses Python 3.12).
"""
import csv
import json
import os
import pathlib
import shlex
import subprocess
import sys
import tomllib

ROOT = pathlib.Path(__file__).resolve().parent.parent

MIXCR_STUB = r'''#!{python}
import json, os, pathlib, sys
log = os.environ.get("STUB_MIXCR_LOG")
if log:
    with open(log, "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "tmpdir": os.environ.get("TMPDIR", ""),
                            "java": os.environ.get("JAVA_TOOL_OPTIONS", "")}) + "\n")
cfg = {}
p = os.environ.get("STUB_MIXCR_CONFIG")
if p:
    cfg = json.loads(pathlib.Path(p).read_text())
prefix = sys.argv[-1]
for suffix, content in (cfg.get("clone_files") or {}).items():
    pathlib.Path(prefix + ".clones_" + suffix + ".tsv").write_text(content)
if cfg.get("qc") is not None:
    pathlib.Path(prefix + ".qc.json").write_text(cfg["qc"])
for suffix, content in (cfg.get("extra_files") or {}).items():
    pathlib.Path(prefix + suffix).write_text(content)
sys.exit(int(cfg.get("exit", 0)))
'''

TRUST4_STUB = r'''#!{python}
import json, os, pathlib, sys
log = os.environ.get("STUB_TRUST4_LOG")
if log:
    with open(log, "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "tmpdir": os.environ.get("TMPDIR", "")}) + "\n")
cfg = {}
p = os.environ.get("STUB_TRUST4_CONFIG")
if p:
    cfg = json.loads(pathlib.Path(p).read_text())
prefix = sys.argv[sys.argv.index("-o") + 1]
for suffix, content in (cfg.get("files") or {}).items():
    pathlib.Path(prefix + suffix).write_text(content)
sys.exit(int(cfg.get("exit", 0)))
'''

SAMTOOLS_STUB = r'''#!{python}
import json, os, pathlib, sys
args = sys.argv[1:]
log = os.environ.get("STUB_SAMTOOLS_LOG")
if log:
    with open(log, "a") as f:
        f.write(json.dumps({"argv": args}) + "\n")
cfg = {}
p = os.environ.get("STUB_SAMTOOLS_CONFIG")
if p:
    cfg = json.loads(pathlib.Path(p).read_text())
if "-o" in args:
    out = args[args.index("-o") + 1]
    pathlib.Path(out).write_text("stub-primary-bam\n")
    sys.exit(int(cfg.get("view_rc", 0)))
if cfg.get("readinfo_rc", 0):
    sys.exit(int(cfg["readinfo_rc"]))
rec = cfg.get("first_record", "")
if rec:
    sys.stdout.write(rec + "\n")
sys.exit(0)
'''

PYTHON_WRAPPER = "#!/bin/sh\nexec " + shlex.quote(sys.executable) + ' "$@"\n'
DATE_STUB = "#!/bin/sh\nprintf '2026-12-19T00:00:00+00:00\\n'\n"


class Rendered:
    """A rendered workflow rule: exact shell text plus declared paths."""

    def __init__(self, workflow, rule_name, shell, outputs, inputs, row, workflow_doc):
        self.workflow = workflow
        self.rule_name = rule_name
        self.shell = shell
        self.outputs = outputs
        self.inputs = inputs
        self.row = row
        self.workflow_doc = workflow_doc


def load_workflow(workflow_name):
    with open(ROOT / workflow_name, "rb") as f:
        return tomllib.load(f)


def workflow_row(workflow_doc):
    path = ROOT / workflow_doc["workflow"]["metadata_file"]
    with open(path, newline="") as f:
        return next(csv.DictReader(f, delimiter="\t"))


def config_mapping(workflow_doc, overrides=None):
    """Render [config] defaults the way the engine substitutes {config.x}.

    TOML arrays are space-joined (engine behaviour); booleans are lowercase;
    ``overrides`` replaces/adds values (used to test CLI-style overrides).
    """
    mapping = {}
    values = dict(workflow_doc.get("config", {}))
    if overrides:
        values.update(overrides)
    for key, value in values.items():
        if isinstance(value, bool):
            text = "true" if value else "false"
        elif isinstance(value, list):
            text = " ".join(str(v) for v in value)
        else:
            text = str(value)
        mapping[f"config.{key}"] = text
    return mapping


def subst(text, mapping):
    # Longest keys first so {meta.barcode_28} is not touched by a shorter key.
    for key in sorted(mapping, key=len, reverse=True):
        text = text.replace("{" + key + "}", str(mapping[key]))
    return text


def render_rule(workflow_name, rule_name, row=None, sample_override=None,
                shell_transform=None):
    wf = load_workflow(workflow_name)
    if row is None:
        row = workflow_row(wf)
    rules = {r["name"]: r for r in wf["rules"]}
    if rule_name not in rules:
        raise KeyError(f"{workflow_name}: no rule {rule_name!r}")
    rule = rules[rule_name]
    sample = sample_override if sample_override is not None else row["sample"]
    base = {
        "sample": sample,
        "threads": rule.get("resources", {}).get("threads", 1),
        "cancer": row.get("cancer_type", ""),
        "barcode_12": row.get("barcode_12", ""),
    }
    for key, value in row.items():
        base[f"meta.{key}"] = value
    base.update(config_mapping(wf))
    outputs = [subst(p, base) for p in rule.get("output", [])]
    inputs = [subst(p, base) for p in rule.get("input", [])]
    for i, path in enumerate(outputs):
        base[f"output[{i}]"] = path
    for i, path in enumerate(inputs):
        base[f"input[{i}]"] = path
    shell = rule["shell"]
    if shell_transform is not None:
        shell = shell_transform(shell)
    shell = subst(shell, base)
    leftovers = []
    for token in ("{sample}", "{threads}", "{cancer}", "{barcode_12}",
                  "{input[0]}", "{input[1]}", "{output[0]}", "{output[1]}"):
        if token in shell:
            leftovers.append(token)
    if leftovers:
        raise AssertionError(f"unrendered placeholders in {workflow_name}/{rule_name}: {leftovers}")
    return Rendered(workflow_name, rule_name, shell, outputs, inputs, row, wf)


def make_case(tmp):
    """Create a scratch workdir with stub binaries on PATH."""
    tmp = pathlib.Path(tmp)
    (tmp / "logs").mkdir(parents=True, exist_ok=True)
    os.symlink(ROOT / "scripts", tmp / "scripts")
    bindir = tmp / "bin"
    bindir.mkdir()
    for name, source in (("mixcr", MIXCR_STUB), ("run-trust4", TRUST4_STUB),
                         ("samtools", SAMTOOLS_STUB)):
        p = bindir / name
        p.write_text(source.replace("{python}", sys.executable))
        p.chmod(0o755)
    for name, source in (("python", PYTHON_WRAPPER), ("date", DATE_STUB)):
        p = bindir / name
        p.write_text(source)
        p.chmod(0o755)
    return tmp, bindir


def env_for(bindir, extra=None):
    env = os.environ.copy()
    env["PATH"] = str(bindir) + os.pathsep + env.get("PATH", "")
    env["LC_ALL"] = "C"
    env.pop("MI_LICENSE", None)
    env.pop("MI_LICENSE_FILE", None)
    for key in list(env):
        if key.startswith("STUB_"):
            env.pop(key, None)
    if extra:
        env.update(extra)
    return env


def write_config(tmp, name, cfg):
    path = pathlib.Path(tmp) / name
    path.write_text(json.dumps(cfg))
    return str(path)


def run_shell(workdir, shell, extra_env=None):
    workdir = pathlib.Path(workdir)
    bindir = workdir / "bin"
    # Strict mode comes from the workflow shell_prelude; the license check is
    # intentionally not run (see module docstring).
    full = "set -euo pipefail\n" + shell
    return subprocess.run(["/bin/bash", "-c", full], cwd=workdir,
                          env=env_for(bindir, extra_env), capture_output=True,
                          text=True, timeout=120)


def read_jsonl(path):
    path = pathlib.Path(path)
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
