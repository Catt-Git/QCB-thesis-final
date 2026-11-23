#!/usr/bin/env bash
#
# 03_8 sensitivity: Route B and the naming with a different list depth (top N decoder genes
# instead of 200), to compare which directions get a name. Internal check, not in the default
# chain. Each N runs in its own OUT_ROOT under $DATA_DIR/03_tum/sensitivity/top_n/topN/, so the
# production tables and figures (top 200) are never touched:
#
#   1. copy the 03_4 .gmt, the 03_6 tables and the 03_8 SMI matches into OUT_ROOT/tables
#   2. factor_first_tum.py --n-top-genes N   on scie, emt, gavish
#   3. convergence_tum.py  --n-top-genes N   on scie, emt, gavish
#   4. dr_naming_tum.py
#   5. top_n_sensitivity_tum.py: one comparison table against top 200, in the repo
#
# The ORA tables factor_first_top<N>_* land in $DATA_DIR/03_tum/ beside the top-200 ones.
#
# Usage:
#   export DATA_DIR=<data root>
#   bash top_n_sensitivity.sh                 # N = 250 300 500
#   bash top_n_sensitivity.sh 100 250         # other depths

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PHASE_DIR="$(dirname "$SCRIPT_DIR")"
PYTHON="${PYTHON:-python3}"
: "${DATA_DIR:?set DATA_DIR to the directory holding the datasets (outside the repo)}"

NS=("$@")
[ ${#NS[@]} -gt 0 ] || NS=(250 300 500)
SENS_ROOT="$DATA_DIR/03_tum/sensitivity/top_n"

for N in "${NS[@]}"; do
  [ "$N" = 200 ] && { echo "200 is the production run, skipped"; continue; }
  OUT="$SENS_ROOT/top$N"
  echo "== top $N  -> $OUT"
  mkdir -p "$OUT/tables/03_4_signatures" "$OUT/tables/03_6_cell_first" "$OUT/tables/03_8_convergence"
  cp "$PHASE_DIR"/tables/03_4_signatures/*.gmt "$OUT/tables/03_4_signatures/"
  cp "$PHASE_DIR"/tables/03_6_cell_first/*.csv "$OUT/tables/03_6_cell_first/"
  cp "$PHASE_DIR"/tables/03_8_convergence/smi_matches_*.csv "$OUT/tables/03_8_convergence/"
  for coll in scie emt gavish; do
    (cd "$PHASE_DIR/03_7_factor_first" && OUT_ROOT="$OUT" "$PYTHON" factor_first_tum.py \
      --collection "$coll" --n-top-genes "$N")
    (cd "$SCRIPT_DIR" && OUT_ROOT="$OUT" "$PYTHON" convergence_tum.py \
      --collection "$coll" --n-top-genes "$N")
  done
  (cd "$SCRIPT_DIR" && OUT_ROOT="$OUT" "$PYTHON" dr_naming_tum.py)
done

(cd "$SCRIPT_DIR" && "$PYTHON" top_n_sensitivity_tum.py --root "$SENS_ROOT")
