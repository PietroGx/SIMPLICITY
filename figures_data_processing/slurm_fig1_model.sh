#!/bin/bash
#SBATCH --job-name=fig1_model
#SBATCH --time=06:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --partition=main
#SBATCH --qos=standard
#SBATCH --output=Data/logs/precompute/fig1_model_%j.log
#SBATCH --error=Data/logs/precompute/fig1_model_%j.err

# ============================================================================
# slurm_fig1_model.sh -- Figure 1's model frames, <root>/fig1_model/
# (figures_data_processing/fig1_model.py export): panel A, panel B, the global and the
# intra-host clock, from the simulation output. Reads no patient file, so it
# runs here; fig1.py build draws Figure 1 from it where the patient files are.
# run_precompute.sh starts it alongside the grid; the pack job waits for it.
#
#     STAMP=2 sbatch figures_data_processing/slurm_fig1_model.sh
# ============================================================================
set -eo pipefail

ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
cd "$ROOT"

STAMP="${STAMP:-1}"
EXP_NAME="${EXP_NAME:-}"
STORE="${STORE:-$ROOT/Data/figures}"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate simplicity

PATHS=$(python -I figures_data_processing/sweep.py --print-paths --store "$STORE" \
        --stamp "$STAMP" ${EXP_NAME:+--exp-name "$EXP_NAME"})
read -r EXP_NAME STAMP _REL _EXP_STORE _CACHE EXP_ROOT <<<"$PATHS"

echo "fig1_model: $EXP_NAME #$STAMP -> $EXP_ROOT/fig1_model"
python -I figures_data_processing/fig1_model.py export --stamp "$STAMP" --exp-name "$EXP_NAME" --store "$EXP_ROOT"
