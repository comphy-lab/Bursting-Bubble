#!/bin/bash
#SBATCH --job-name=sbbDrill
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --time=72:00:00
#SBATCH --output=slurm-drill-c%x-%j.out
#SBATCH --error=slurm-drill-c%x-%j.err

# =============================================================================
# Job script of the runs of this folder, in its last version.
# Changed against the script that ran (sha256 b8a6cfc6a3192685ae353747035e61bd15d00880a4f0422a60e2b41e2a8e9d41):
# the names of the cluster, its queue and modules, mail addresses and account paths are taken out, comments are shortened.
# The commands that write the parameters, compile and run are the same.
#
# One job is one run, FROM t = 0.
#
# The drill solver is OpenMP-only (distance.h init is MPI-incompatible), so
# this is a single-node, single-task, multi-threaded job.
#
# Usage (one job per Oh value in the sweep):
#   sbatch --job-name=drill1000 \
#          --export=ALL,CASE_NO=1000,OH=0.025,MAXLEVEL=15 \
#          job.sbatch
#
# Required env (via --export): CASE_NO, OH
# Optional env (defaults shown): MAXLEVEL=13, BOND=1e-3, TMAX=1.5,
#   DRILL_MAXLEVEL_START=8, DRILL_MAXLEVEL_FOCUS=<MAXLEVEL-1>,
#   DRILL_RELAX_LEVEL=10, DRILL_REMOVE_GAS_SIZE=3, DRILL_REMOVE_GAS_BELOW_SIZE=0, KE_STOP_MAX=1e4,
#   TIP_METRICS_LOG=0, DRILL_HOLD_MAX_UNTIL_TIP_PINCH=0,
#   DRILL_STOP_AT_TIP_PINCH=0, DRILL_TSNAP_STAGES=1
# =============================================================================

set -euo pipefail

# Positional/KEY=VALUE arguments override the environment. Usage:
#   sbatch job.sbatch <CASE_NO> <OH> [KEY=VALUE ...]
if [[ $# -ge 1 && "$1" != *=* ]]; then CASE_NO="$1"; shift; fi
if [[ $# -ge 1 && "$1" != *=* ]]; then OH="$1"; shift; fi
for kv in "$@"; do
  [[ "$kv" =~ ^[A-Z][A-Z0-9_]*=.*$ ]] || { echo "bad argument: $kv (expect KEY=VALUE)" >&2; exit 2; }
  export "$kv"
done
: "${CASE_NO:?CASE_NO must be set (argument 1 or --export=ALL,CASE_NO=...)}"
: "${OH:?OH must be set (argument 2 or --export=ALL,OH=...)}"
MAXLEVEL="${MAXLEVEL:-13}"
BOND="${BOND:-1e-3}"
TMAX="${TMAX:-1.5}"
DRILL_MAXLEVEL_START="${DRILL_MAXLEVEL_START:-8}"
DRILL_MAXLEVEL_FOCUS="${DRILL_MAXLEVEL_FOCUS:-$((MAXLEVEL - 1))}"
DRILL_RELAX_LEVEL="${DRILL_RELAX_LEVEL:-10}"
DRILL_REMOVE_GAS_SIZE="${DRILL_REMOVE_GAS_SIZE:-3}"
DRILL_REMOVE_GAS_BELOW_SIZE="${DRILL_REMOVE_GAS_BELOW_SIZE:-0}"
DRILL_TSNAP_STAGES="${DRILL_TSNAP_STAGES:-1}"
TIP_METRICS_LOG="${TIP_METRICS_LOG:-0}"
DRILL_HOLD_MAX_UNTIL_TIP_PINCH="${DRILL_HOLD_MAX_UNTIL_TIP_PINCH:-0}"
DRILL_STOP_AT_TIP_PINCH="${DRILL_STOP_AT_TIP_PINCH:-0}"
KE_STOP_MAX="${KE_STOP_MAX:-1e4}"
KE_STOP_MIN="${KE_STOP_MIN:-1e-6}"
DRILL_NCELLS_K="${DRILL_NCELLS_K:-5}"
DRILL_MAXLEVEL_BELOW="${DRILL_MAXLEVEL_BELOW:--1}"
DRILL_BELOW_BUFFER_CELLS="${DRILL_BELOW_BUFFER_CELLS:-32}"
[[ "${CASE_NO}" =~ ^[0-9]{4}$ ]] || { echo "CASE_NO must be four digits" >&2; exit 2; }
[[ "${MAXLEVEL}" =~ ^[0-9]+$ ]] || { echo "MAXLEVEL must be a nonnegative integer" >&2; exit 2; }
[[ "${DRILL_MAXLEVEL_START}" =~ ^[0-9]+$ ]] || { echo "DRILL_MAXLEVEL_START must be a nonnegative integer" >&2; exit 2; }
[[ "${DRILL_MAXLEVEL_FOCUS}" =~ ^-?[0-9]+$ ]] || { echo "DRILL_MAXLEVEL_FOCUS must be an integer" >&2; exit 2; }
for flag in DRILL_TSNAP_STAGES TIP_METRICS_LOG DRILL_HOLD_MAX_UNTIL_TIP_PINCH DRILL_STOP_AT_TIP_PINCH; do
  [[ "${!flag}" == 0 || "${!flag}" == 1 ]] || { echo "${flag} must be 0 or 1" >&2; exit 2; }
done
# staged-tsnap floor: 2^(start-MAXlevel), so the fast jet window near
# inception is never under-sampled at the target resolution
if [[ "${PARSE_ONLY:-0}" == "1" ]]; then
  echo "PARSE_ONLY CASE_NO=${CASE_NO} OH=${OH} MAXLEVEL=${MAXLEVEL} TMAX=${TMAX} focus=${DRILL_MAXLEVEL_FOCUS} ncellsK=${DRILL_NCELLS_K} relax=${DRILL_RELAX_LEVEL} below=${DRILL_MAXLEVEL_BELOW} hold=${DRILL_HOLD_MAX_UNTIL_TIP_PINCH} gasBelow=${DRILL_REMOVE_GAS_BELOW_SIZE}"; exit 0
fi
DRILL_TSNAP_MIN_FACTOR=$(python3 -c "print(2**(${DRILL_MAXLEVEL_START}-${MAXLEVEL}))")

SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
THREADS="${SLURM_CPUS_PER_TASK:-24}"
cd "$SCRIPT_DIR"

echo "============================================="
echo "Bursting Bubble - drill - case ${CASE_NO}"
echo "============================================="
echo "Started:   $(date)"
echo "Node:      $(hostname)"
echo "Job ID:    ${SLURM_JOB_ID:-local}"
echo "Threads:   ${THREADS}"
echo "Oh=${OH} Bond=${BOND} MAXlevel=${MAXLEVEL} focus-cap=${DRILL_MAXLEVEL_FOCUS} tmax=${TMAX}"
echo ""

echo "Loading modules..."
# load a compiler here; the runs used GCC 13.3.0
echo ""

# Pin OpenMP threads to cores: shared nodes, keep threads from
# migrating across NUMA domains during a multi-hour run.
export OMP_PROC_BIND=close
export OMP_PLACES=cores

# The release of Basilisk: README.md
export BASILISK="${HOME}/basilisk/src"
if [[ ! -x "${BASILISK}/qcc" ]]; then
  echo "ERROR: qcc not found at ${BASILISK}/qcc — Basilisk not installed at \$HOME/basilisk." >&2
  exit 1
fi
export PATH="${BASILISK}:${PATH}"

# --- Case directory + params ---------------------------------------------
CASE_DIR="${SCRIPT_DIR}/simulationCases/${CASE_NO}"
if [[ -e "${CASE_DIR}" ]]; then
  [[ -d "${CASE_DIR}" ]] || {
    echo "ERROR: case path exists and is not a directory: ${CASE_DIR}" >&2
    exit 2
  }
  [[ -z "$(find "${CASE_DIR}" -mindepth 1 -maxdepth 1 -print -quit)" ]] || {
    echo "ERROR: case directory is not empty; refusing an implicit restart: ${CASE_DIR}" >&2
    exit 2
  }
else
  mkdir "${CASE_DIR}"
fi
cp "${SCRIPT_DIR}/simulationCases/burstingBubble-drillResolution.c" "${CASE_DIR}/"

cat > "${CASE_DIR}/case.params" <<PARAMS
CaseNo=${CASE_NO}
Oh=${OH}
Bond=${BOND}
OhRatio=2e-2
MAXlevel=${MAXLEVEL}
MINlevel=4
init_grid_level=5
fErr=1e-3
VelErr=1e-3
KErr=1e-6
CFL=0.1
dtmax=1e-2
TOLERANCE=1e-4
tsnap=1e-2
tmax=${TMAX}
zWall=4.0
drillAMR=1
drillMaxlevelStart=${DRILL_MAXLEVEL_START}
drillNcellsK=${DRILL_NCELLS_K}
drillNcellsJet=5
drillRelaxLevel=${DRILL_RELAX_LEVEL}
drillTsnapStages=${DRILL_TSNAP_STAGES}
drillTsnapMinFactor=${DRILL_TSNAP_MIN_FACTOR}
drillMaxlevelFocus=${DRILL_MAXLEVEL_FOCUS}
drillRemoveGasSize=${DRILL_REMOVE_GAS_SIZE}
drillRemoveGasBelowSize=${DRILL_REMOVE_GAS_BELOW_SIZE}
drillMaxlevelBelow=${DRILL_MAXLEVEL_BELOW}
drillBelowBufferCells=${DRILL_BELOW_BUFFER_CELLS}
tipMetricsLog=${TIP_METRICS_LOG}
drillHoldMaxUntilTipPinch=${DRILL_HOLD_MAX_UNTIL_TIP_PINCH}
drillStopAtTipPinch=${DRILL_STOP_AT_TIP_PINCH}
keStopMax=${KE_STOP_MAX}
keStopMin=${KE_STOP_MIN}
PARAMS
echo "Wrote ${CASE_DIR}/case.params:"
cat "${CASE_DIR}/case.params"
echo ""

# --- Compile ----------------------------------------------------------------
cd "${CASE_DIR}"
echo "Compiling burstingBubble-drillResolution.c ..."
qcc -O2 -Wall -disable-dimensions -fopenmp -I../../src-local \
    burstingBubble-drillResolution.c -o drill -lm

# --- Run (from scratch: distance.h init, so this must stay single-node) ----
echo "Launching case ${CASE_NO} (Oh=${OH}, OpenMP x${THREADS}) ..."
rc=0
OMP_NUM_THREADS="${THREADS}" ./drill case.params || rc=$?

echo ""
echo "============================================="
echo "Finished:  $(date)  rc=${rc}"
echo "Output:    ${CASE_DIR}/"
echo "Log:       ${CASE_DIR}/log"
echo "============================================="
exit "$rc"
