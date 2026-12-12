#!/usr/bin/env bash
# held-out test pool for one setting: only after pred_NAME.json exists
set -e
cd "$(dirname "$0")/.."
NAME=$1; SCEN=$2; BETA=$3; shift 3
[ -f readbudget/pred_${NAME}.json ] || { echo "no frozen prediction for $NAME"; exit 1; }
export OMP_NUM_THREADS=1
[ -f runs/${NAME}_test/R1.fq.gz ] || python3 sim.py $SCEN test --tag ${NAME}_test "$@" > runs/sim_${NAME}_test.log 2>&1
[ -f runs/${NAME}_test/clusters.json.gz ] || python3 prep.py ${NAME}_test --workers 2 > runs/prep_${NAME}_test.log 2>&1
GRID=$(python3 -c "
import json,numpy as np
p=json.load(open('readbudget/pred_${NAME}.json')); lo=p['M1_PI90'][0] or p['M1']; hi=p['M1_PI90'][1] or p['M1']
a=np.floor((lo-0.75)*4)/4; b=np.ceil((hi+1.0)*4)/4
print(','.join(str(round(x,2)) for x in np.arange(max(0.5,a),b+1e-9,0.25)))")
F=$(python3 -c "import json;print(json.load(open('runs/${NAME}_test/meta.json'))['F'])")
echo "grid $GRID files $F"
python3 decode.py $NAME --tag ${NAME}_test --grid $GRID --trials $F --workers 2 --methods turbo --beta $BETA --out results/rb_trials_${NAME}.jsonl
echo "test $NAME done $(date -u)"
