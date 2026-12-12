#!/usr/bin/env bash
# DT4DDS validation, laptop share: decoding of scenarios B and C (pools and frozen predictions included), then nine
# design-knob settings on chain A, each with its own calibration run and frozen prediction. Resumable.
set -e
cd "$(dirname "$0")"
. .venv/bin/activate
W=${W:-$(python -c "import os; print(max(1, int(0.8 * os.cpu_count())))")}
export OMP_NUM_THREADS=1
mkdir -p results runs calib
[ -f runs/C_test/clusters.json.gz ] || python prep.py C_test --workers $W | tee -a results/run.log
python decode.py B --grid 3.5,4,4.5,5,5.5,6,6.5,7,7.5,8,8.5,9,10 --trials 40 --workers $W | tee -a results/run.log
python decode.py C --grid 2.5,3,3.5,4,4.5,5,5.5,6,6.5,7 --trials 40 --workers $W | tee -a results/run.log
bash run_sweep.sh Acyc5   $W --knob pcr=Taq --knob cycles=5     | tee -a results/run.log
bash run_sweep.sh Acyc15  $W --knob pcr=Taq --knob cycles=15    | tee -a results/run.log
bash run_sweep.sh Acyc25  $W --knob pcr=Taq --knob cycles=25    | tee -a results/run.log
bash run_sweep.sh Acyc35  $W --knob pcr=Taq --knob cycles=35    | tee -a results/run.log
bash run_sweep.sh Asig015 $W --knob sigma=0.15                  | tee -a results/run.log
bash run_sweep.sh Asig06  $W --knob sigma=0.6                   | tee -a results/run.log
bash run_sweep.sh Asig10  $W --knob sigma=1.0                   | tee -a results/run.log
bash run_sweep.sh Aage1   $W --knob aging=1                     | tee -a results/run.log
bash run_sweep.sh Aage3   $W --knob aging=3                     | tee -a results/run.log
python analyze.py B C Acyc5 Acyc15 Acyc25 Acyc35 Asig015 Asig06 Asig10 Aage1 Aage3 | tee results/analysis_laptop.txt
echo "Finished. Copy the results/, calib/ folders and predictions_*.json back."
