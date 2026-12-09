#!/usr/bin/env bash
# tests/global_clock_floor.py on Curta. Submit from the repo root:
#
#   sbatch --qos=standard -c 1 --mem=2G -t 00:30:00 -J test_global_clock_floor \
#          -o Data/logs/tests/test_global_clock_floor_setup_%j.log tests/global_clock_floor.sh
#
# That job (setup) builds test_global_clock_floor_#1 with cal_2's builder, then
# submits one array task per simulation (task: -c 1, mem_cal2 4G, 6 h: cal_2's
# max_runtime is derived from the default 05:00:00 wall, so a simulation stops
# itself before this one) and the report job after it (afterany). Nothing runs
# on the login node.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
. tests/_suite.sh
resolve_python
resolve_slurm_qos
MODE="${1:-setup}"
LOG=Data/logs/tests
mkdir -p "$LOG"
case "$MODE" in
  setup)
    "$PY" -I tests/global_clock_floor.py setup
    N=$("$PY" -I tests/global_clock_floor.py count | tail -1)
    JID=$(sbatch --parsable "${QOS[@]}" --array=0-$((N - 1)) -c 1 --mem=4G -t 06:00:00 \
          -J test_global_clock_floor_sim -o "$LOG/test_global_clock_floor_sim_%A_%a.log" \
          tests/global_clock_floor.sh task)
    RID=$(sbatch --parsable "${QOS[@]}" --dependency=afterany:"$JID" -c 4 --mem=16G -t 04:00:00 \
          -J test_global_clock_floor_report -o "$LOG/test_global_clock_floor_report_%j.log" \
          tests/global_clock_floor.sh report)
    echo "simulations: array $JID ($N tasks); report: $RID" ;;
  task)   "$PY" -I -u tests/global_clock_floor.py task ;;
  report) "$PY" -I -u tests/global_clock_floor.py report ;;
  *) echo "mode: setup | task | report" >&2; exit 2 ;;
esac
