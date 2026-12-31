#!/usr/bin/env bash
# Acceptance test for oxo-flow-eager port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

# The suite asserts `[run` plan states, but oxo-flow's freshness gate skips a
# rule when its complete output set already exists on disk. results/ is
# gitignored, so leftovers from a previous live run silently flip those
# assertions on re-runs (CI-fresh clones are unaffected) — start every suite
# from a clean slate, preserving any pre-existing user outputs first.
source test/lib_preserve.sh
# Dry-run plan captures live in a private scratch directory created with
# mktemp under TMPDIR. Fixed /tmp/oxo-dryrun-<purpose>-$$.txt names collide
# when two suites run in parallel or a PID is recycled, and an abnormal exit
# would litter /tmp; a private directory with EXIT cleanup avoids both.
DRYRUN_DIR=""
cleanup_on_exit() {
    local rc=$?
    local restore_rc=0
    rm -f .indexinputbam-test-tmp.oxoflow .tmp.oxoflow 2>/dev/null || true
    if [ -n "${DRYRUN_DIR:-}" ] && [ -d "$DRYRUN_DIR" ]; then
        chmod -R u+rwX "$DRYRUN_DIR" 2>/dev/null || true
        if ! rm -rf -- "$DRYRUN_DIR"; then
            echo "ERROR: test/run.sh cleanup could not remove dry-run scratch directory: $DRYRUN_DIR" >&2
            if [ "$rc" -eq 0 ]; then
                rc=1
            fi
        fi
    fi
    restore_outputs || restore_rc=$?
    if [ "$restore_rc" -ne 0 ]; then
        echo "ERROR: test/run.sh cleanup could not restore all pre-existing outputs (restore rc=$restore_rc); backup retained" >&2
        if [ "$rc" -eq 0 ]; then
            rc=$restore_rc
        fi
    fi
    exit "$rc"
}
trap cleanup_on_exit EXIT
preserve_outputs results .oxo-flow logs
echo "==> Output preservation safety checks"
bash test/preserve_outputs_test.sh
rm -rf results .oxo-flow logs
if ! DRYRUN_DIR=$(mktemp -d "${TMPDIR:-/tmp}/oxo-eager-dryrun.XXXXXX"); then
    echo "ERROR: test/run.sh could not create the dry-run scratch directory under ${TMPDIR:-/tmp}" >&2
    exit 1
fi

echo "==> env spec name guard (oxo-flow derives the conda env name from name:)"
env_name=$(awk '/^name:/{sub(/^name:[[:space:]]*/, ""); print; exit}' envs/eager.yaml)
if [ -z "$env_name" ] || ! printf '%s\n' "$env_name" | grep -qE '^[A-Za-z0-9_-]+$'; then
  echo "envs/eager.yaml name '$env_name' is invalid for oxo-flow (allowed: A-Za-z0-9_-)" >&2
  exit 1
fi

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# Engine headline wording changed in oxo-flow 0.20.1 (Traitome/oxo-flow#432):
# the old "DAG: (dry-run) N rules would execute" became
# "Plan: would run: N | skip: M | completed: K". Accept either so CI passes
# with both the latest release and older pins.
"$OXO" dry-run main.oxoflow --samples first:1 > "$DRYRUN_DIR/dryrun.txt" 2>&1
grep -qE "would (execute|run)" "$DRYRUN_DIR/dryrun.txt"
grep -qE "^  [0-9]+\. indexinputbam[^ ]*  \[run" "$DRYRUN_DIR/dryrun.txt" \
  && { echo "indexinputbam must not run in default FASTQ mode"; exit 1; } || true

echo "==> dry-run with run_lanemerge=true (gated multi-lane mode)"
"$OXO" dry-run main.oxoflow --samples first:1 run_lanemerge=true > "$DRYRUN_DIR/dryrun-gated.txt" 2>&1
grep -q "lanemerge" "$DRYRUN_DIR/dryrun-gated.txt"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow | grep -q '{sample}' && { echo "unexpanded wildcards in debug output"; exit 1; } || true

echo "==> dry-run with bam_input=true (BAM pass-through: indexinputbam co-produces the mapped BAM)"
sed -e 's/^bam_input = false$/bam_input = true/' \
    -e 's|^input_bam = ""$|input_bam = "test/fixtures/bam/S1.bam"|' \
    main.oxoflow > .indexinputbam-test-tmp.oxoflow
grep -q '^bam_input = true$' .indexinputbam-test-tmp.oxoflow
grep -q '^input_bam = "test/fixtures/bam/S1.bam"$' .indexinputbam-test-tmp.oxoflow
"$OXO" dry-run .indexinputbam-test-tmp.oxoflow --samples first:1 > "$DRYRUN_DIR/dryrun-indexinputbam.txt" 2>&1
grep -qE "^  [0-9]+\. indexinputbam[^ ]*  \[run" "$DRYRUN_DIR/dryrun-indexinputbam.txt" \
  || { echo "indexinputbam not scheduled in bam-input mode"; exit 1; }
grep -qE "^  [0-9]+\. samtools_flagstat[^ ]*  \[run" "$DRYRUN_DIR/dryrun-indexinputbam.txt" \
  || { echo "BAM chain (samtools_flagstat) must consume the co-produced mapped BAM"; exit 1; }
if grep -qE "^  [0-9]+\. bwa_aln[^ ]*  \[run" "$DRYRUN_DIR/dryrun-indexinputbam.txt"; then
  echo "bwa_aln must not run in bam-input mode (the input BAM is already mapped)"
  exit 1
fi
if grep -qE "^  [0-9]+\. fastqc[^ ]*  \[run" "$DRYRUN_DIR/dryrun-indexinputbam.txt"; then
  echo "FASTQ preprocessing chain (fastqc) must not run in pure BAM-input mode"
  exit 1
fi
if grep -qE "^  [0-9]+\. convert_bam[^ ]*  \[run" "$DRYRUN_DIR/dryrun-indexinputbam.txt"; then
  echo "convert_bam must not run unless run_convertinputbam=true"
  exit 1
fi
rm -f .indexinputbam-test-tmp.oxoflow

echo "==> dry-run with bam_input=true + run_convertinputbam=true (BAM-to-FASTQ entry point)"
sed -e 's/^bam_input = false$/bam_input = true/' \
    -e 's/^run_convertinputbam = false$/run_convertinputbam = true/' \
    -e 's|^input_bam = ""$|input_bam = "test/fixtures/bam/S1.bam"|' \
    main.oxoflow > .tmp.oxoflow
grep -q '^bam_input = true$' .tmp.oxoflow
grep -q '^run_convertinputbam = true$' .tmp.oxoflow
"$OXO" dry-run .tmp.oxoflow --samples first:1 > "$DRYRUN_DIR/dryrun-bam.txt" 2>&1
grep -qE "^  [0-9]+\. convert_bam_cohort_S1  \[run" "$DRYRUN_DIR/dryrun-bam.txt" \
  || { echo "convert_bam not scheduled in convert mode"; exit 1; }
grep -qE "^  [0-9]+\. input_reads_convert_cohort_S1  \[run" "$DRYRUN_DIR/dryrun-bam.txt" \
  || { echo "input_reads_convert not scheduled in convert mode"; exit 1; }
grep -qE "^  [0-9]+\. fastqc_cohort_S1  \[run" "$DRYRUN_DIR/dryrun-bam.txt" \
  || { echo "fastqc not scheduled on the converted pair in convert mode"; exit 1; }
grep -qE "^  [0-9]+\. adapter_removal_cohort_S1  \[run" "$DRYRUN_DIR/dryrun-bam.txt" \
  || { echo "adapter_removal must consume the converted pair in convert mode"; exit 1; }
grep -q 'results/convert_bam/S1_R2.fastq.gz' "$DRYRUN_DIR/dryrun-bam.txt"
if grep -qE "^  [0-9]+\. indexinputbam[^ ]*  \[run" "$DRYRUN_DIR/dryrun-bam.txt"; then
  echo "indexinputbam must not run in convert mode (run_convertinputbam=true)"
  exit 1
fi
if grep -qE "^  [0-9]+\. input_reads_raw[^ ]*  \[run" "$DRYRUN_DIR/dryrun-bam.txt"; then
  echo "input_reads_raw must not run in convert mode (input_reads_convert replaces it)"
  exit 1
fi
rm -f .tmp.oxoflow

echo "==> stale intermediate precedence dry-run (stale files present, raw config still schedules raw mode)"
mkdir -p results/convert_bam results/lanemerging results/FastP
: > results/convert_bam/S1_R1.fastq.gz
: > results/lanemerging/S1_R1_lanemerged.fq.gz
: > results/FastP/S1_R1.fastq.pG.fq.gz
"$OXO" dry-run main.oxoflow --samples first:1 --rerun > "$DRYRUN_DIR/dryrun-stale.txt" 2>&1
grep -qE "^  [0-9]+\. input_reads_raw_cohort_S1  \[run" "$DRYRUN_DIR/dryrun-stale.txt" \
  || { echo "stale intermediates hijacked raw-mode input staging"; exit 1; }
rm -rf results .oxo-flow logs

echo "==> executed branch/contract tests (engine + deterministic boundary stubs)"
python3 test/test_branches.py --engine "$OXO"

echo "==> executed G3 audit regression tests (abspaths, scratch, fake-green branches)"
python3 test/test_audit_g3.py --engine "$OXO"

echo "==> executed 2026-12-21 audit tests (single-stranded genotyping twins, MultiQC staging/fail-closed)"
python3 test/test_audit_2026_12_21.py --engine "$OXO"

echo "==> executed 2026-12-30 audit tests (endorSpy unconditional, bundled helpers, trim/source routing)"
python3 test/test_audit_2026_12_30.py --engine "$OXO"

echo "==> executed 2026-12-31 audit tests (SexDet labels, base-derived naming, full-memory Java heaps)"
python3 test/test_audit_2026_12_31.py --engine "$OXO"

echo "==> executed 2026-12-31 P3 audit tests (manifest/README consistency, unported params, bundled helper)"
python3 test/test_audit_2026_12_31_p3.py --engine "$OXO"

echo "PASS"
