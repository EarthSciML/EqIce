#!/bin/bash
# Test F gate run of stage3/eqice.esm with EarthSciIntegrator (Rust planner and runtime), as a Slurm job.
# Everything lives on shared /scratch (/scratch.local is node-local). Submit from anywhere:
#   sbatch stage3/harness/testf.sbatch            (EQICE_TESTF_MODE=stages|chained|all, default all)
#SBATCH --job-name=eqice-testf
#SBATCH --partition=secondary
#SBATCH --qos=normal
#SBATCH --account=ctessum
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=/scratch/ctessum/eqice-testf/logs/%x-%j.out
set -euo pipefail
ROOT=/scratch/ctessum/eqice-testf
EQICE=${EQICE_DIR:-$ROOT/eqice}                       # clone of ctessum-claude/EqIce, branch stage3-rewrite
ESI=${ESI_DIR:-$ROOT/EarthSciIntegrator}              # EarthSciIntegrator at m4b-eqice-planner or later
export EQICE_ESI_TARGET=${EQICE_ESI_TARGET:-$ROOT/target/release/examples}
export EQICE_FULLMODEL_DUMPS=${EQICE_FULLMODEL_DUMPS:-/projects/illinois/eng/cee/ctessum/ctessum/code/eqice/stage1/dumps/fullmodel}
export EQICE_ESM_CLI=${EQICE_ESM_CLI:-$ROOT/esm-cli-0.17.0-linux-x64/esm}
MODE=${EQICE_TESTF_MODE:-all}
OUT=$ROOT/runs/$(date +%Y%m%d-%H%M%S)-${SLURM_JOB_ID:-local}
mkdir -p "$OUT" "$ROOT/logs"
echo "eqice $(git -C "$EQICE" rev-parse HEAD), EarthSciIntegrator $(git -C "$ESI" rev-parse HEAD), out $OUT"
# build the planner and runtime examples if they are missing (4 jobs)
if [ ! -x "$EQICE_ESI_TARGET/run_plan" ] || [ ! -x "$EQICE_ESI_TARGET/plan_one" ]; then
  (cd "$ESI/rust" && CARGO_TARGET_DIR=$ROOT/target cargo build --release -j "${SLURM_CPUS_PER_TASK:-4}" \
     -p earthsci-integrator-planner --example plan_one -p earthsci-integrator --example run_plan)
fi
python3 -B "$EQICE/stage3/data/make_testf_initial.py" "$EQICE/stage3/data/testf_initial.nc"
# EQICE_TESTF_INJECT=1 runs the chained case with the initial state written into the components, for a
# runtime that cannot yet build a plan that has both data and implicit equations.
python3 -B "$EQICE/stage3/harness/testf.py" "$MODE" "$OUT" 31
