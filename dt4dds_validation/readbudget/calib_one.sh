#!/usr/bin/env bash
# calibration run for one held-out setting: simulate, cluster, fit, measure rates (no test data touched)
set -e
cd "$(dirname "$0")/.."
NAME=$1; SCEN=$2; shift 2
export OMP_NUM_THREADS=2
[ -f runs/${NAME}_cal/R1.fq.gz ] || python3 sim.py $SCEN cal --tag ${NAME}_cal "$@" > runs/sim_${NAME}_cal.log 2>&1
[ -f runs/${NAME}_cal/cal.pairs ] || python3 prep.py ${NAME}_cal --pairs --workers 2 > runs/prep_${NAME}_cal.log 2>&1
if [ ! -f calib/air_${NAME}.json ] || ! grep -q air_soft calib/air_${NAME}.json; then
  (cd calib && python3 ../core/air_dataset.py ${NAME} ../runs/${NAME}_cal/cal.pairs --ks 1,2,3,4,5,6,8,10,12 --nclust 1500 > airlog_${NAME}.log 2>&1 \
     && python3 ../core/air_soft.py ${NAME} ../runs/${NAME}_cal/cal.pairs 600 0 > softlog_${NAME}.log 2>&1)
fi
echo "calib $NAME done $(date -u)"
