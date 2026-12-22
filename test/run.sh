#!/usr/bin/env bash
# Acceptance test: validate + lint for every shipped workflow, dry-run for
# main/shard/setup, and an isolated qc_metrics dry-run + engine smoke test.
# Exits 0 only when the engine accepts all of them.
#
#   ./test/run.sh              # uses $OXO or `oxo-flow` from PATH
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

WORKFLOWS=(main.oxoflow shard.oxoflow setup.oxoflow qc_metrics.oxoflow)
for wf in "${WORKFLOWS[@]}"; do
  echo "==> validate $wf"
  "$OXO" validate "$wf"
  echo "==> lint $wf (errors fail, warnings do not)"
  "$OXO" lint "$wf"
done

echo "==> dry-run main.oxoflow"
"$OXO" dry-run main.oxoflow > /tmp/oxo-dryrun-main-$$.txt 2>&1
grep -qE "Summary:|would (execute|run)" /tmp/oxo-dryrun-main-$$.txt

echo "==> dry-run shard.oxoflow (example 2-sample manifests)"
"$OXO" dry-run shard.oxoflow > /tmp/oxo-dryrun-shard-$$.txt 2>&1
grep -qE "Summary:|would (execute|run)" /tmp/oxo-dryrun-shard-$$.txt

echo "==> dry-run setup.oxoflow"
"$OXO" dry-run setup.oxoflow > /tmp/oxo-dryrun-setup-$$.txt 2>&1
grep -qE "Summary:|would (execute|run)" /tmp/oxo-dryrun-setup-$$.txt

echo "==> qc_metrics main-layout engine dry-run + run (temporary copy without pixi env)"
QC_TMP=$(mktemp -d)
trap 'rm -rf "${QC_TMP:?}"' EXIT
# Remove only the pixi environment wrapper so CI does not need a pixi install;
# the shell/config/discovery logic exercised is identical to qc_metrics.oxoflow.
grep -v '^environment = { pixi = "pixi.toml" }$' qc_metrics.oxoflow \
  > "$QC_TMP/qc_metrics.oxoflow"
ln -s "$PWD/scripts" "$QC_TMP/scripts"
mkdir -p "$QC_TMP/results/TEST/FIXTURE-AA-0001/00000000-0000-0000-0000-000000000001"
mkdir -p "$QC_TMP/test/fixtures"
cp test/fixtures/metadata.tsv "$QC_TMP/test/fixtures/metadata.tsv"
printf 'barcode_28\tbarcode_15\tbarcode_12\tcancer_type\ttool\tchain\tcdr3_nt\tcdr3_aa\tv_gene\tj_gene\tc_gene\tread_count\tclone_fraction\tclone_count\tcount_unit\n' \
  > "$QC_TMP/results/TEST/FIXTURE-AA-0001/00000000-0000-0000-0000-000000000001/FIXTURE-AA-0001-01A-01R-0000-01.unified.tsv"
(
  cd "$QC_TMP"
  "$OXO" dry-run qc_metrics.oxoflow > dry.log 2>&1
  grep -q "Plan:" dry.log
  "$OXO" run qc_metrics.oxoflow --skip-env-setup > run.log 2>&1
)
test -s "$QC_TMP/qc/sample_metrics.tsv"
grep -q "FIXTURE-AA-0001-01A-01R-0000-01" "$QC_TMP/qc/sample_metrics.tsv"
rm -rf "$QC_TMP"
trap - EXIT

echo "==> all workflows accepted"
