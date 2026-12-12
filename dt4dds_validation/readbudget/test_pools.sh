#!/usr/bin/env bash
# held-out test for one setting as NP independent test pools (each its own DT4DDS synthesis/PCR/sequencing run and seed),
# FP files per pool; only after pred_NAME.json exists
set -e
cd "$(dirname "$0")/.."
NAME=$1; SCEN=$2; BETA=$3; NP=$4; FP=$5; REP=$6; shift 6
[ -f readbudget/pred_${NAME}.json ] || { echo "no frozen prediction for $NAME"; exit 1; }
export OMP_NUM_THREADS=1
GRID=$(python3 -c "
import json,numpy as np
p=json.load(open('readbudget/pred_${NAME}.json')); lo=p['M1_PI90'][0] or p['M1']; hi=p['M1_PI90'][1] or p['M1']
a=np.floor((lo-0.75)*4)/4; b=np.ceil((hi+1.0)*4)/4
print(','.join(str(round(x,2)) for x in np.arange(max(0.5,a),b+1e-9,0.25)))")
echo "grid $GRID"
for j in $(seq 0 $((NP-1))); do
  T=${NAME}_test$j; R=$((REP + 10*j))
  [ -f runs/$T/R1.fq.gz ] || python3 sim.py $SCEN test --tag $T --knob rep=$R --knob F=$FP "$@" > runs/sim_$T.log 2>&1
  [ -f runs/$T/clusters.json.gz ] || python3 prep.py $T --workers 2 > runs/prep_$T.log 2>&1
  cp predictions_${NAME}.json predictions_${NAME}_p$j.json 2>/dev/null || true
  python3 decode.py ${NAME} --tag $T --grid $GRID --trials $FP --workers 2 --methods turbo --beta $BETA --out results/rb_trials_${T}.jsonl
done
echo "test $NAME done $(date -u)"
