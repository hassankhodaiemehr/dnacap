#!/usr/bin/env bash
# One design-knob setting, end to end: calibration run -> frozen prediction -> fresh test pool -> decoding.
# usage: bash run_sweep.sh NAME WORKERS --knob k=v [--knob k=v ...]      (chain A: Twist, HiFi PCR, iSeq; density 1.80)
# Every step is skipped if its output exists, so the script is resumable and never re-freezes a prediction.
set -e
cd "$(dirname "$0")"
NAME=$1; W=$2; shift 2
[ -f results/done_${NAME} ] && { echo "$NAME done"; exit 0; }
[ -f runs/${NAME}_cal/R1.fq.gz ]  || python sim.py A cal  --tag ${NAME}_cal  "$@" > runs/sim_${NAME}_cal.log 2>&1
[ -f runs/${NAME}_test/R1.fq.gz ] || python sim.py A test --tag ${NAME}_test "$@" > runs/sim_${NAME}_test.log 2>&1
[ -f runs/${NAME}_cal/cal.pairs ] || python prep.py ${NAME}_cal --pairs --workers $W > runs/prep_${NAME}_cal.log 2>&1
if [ ! -f calib/air_${NAME}.json ] || ! grep -q air_soft calib/air_${NAME}.json; then
  (cd calib && OMP_NUM_THREADS=$W python ../core/air_dataset.py ${NAME} ../runs/${NAME}_cal/cal.pairs --ks 1,2,3,4,5,6,8,10,12 --nclust 1500 > airlog_${NAME}.log 2>&1 \
            && python ../core/air_soft.py ${NAME} ../runs/${NAME}_cal/cal.pairs 600 0 > softlog_${NAME}.log 2>&1)
fi
[ -f calib/tbma_${NAME}.json ]    || python tbma_tune.py ${NAME} 3.0 > calib/tbmatune_${NAME}.log 2>&1
[ -f predictions_${NAME}.json ]   || python predict.py ${NAME} --class=low          # frozen before the test pool is decoded
[ -f runs/${NAME}_test/clusters.json.gz ] || python prep.py ${NAME}_test --workers $W > runs/prep_${NAME}_test.log 2>&1
python decode.py ${NAME} --grid auto --trials 40 --workers $W > results/dec_${NAME}.log 2>&1
echo ok > results/done_${NAME}
