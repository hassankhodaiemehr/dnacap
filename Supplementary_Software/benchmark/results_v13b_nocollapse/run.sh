#!/usr/bin/env bash
# v13b: v13 protocol (99% intervals, >=60 trials, caps 300/150, quarter-read grid) WITHOUT read deduplication. Runs all trials with 80% of the CPU cores (and the GPU for DNAformer), then the analysis.
# Stops by itself after 19 hours at most (--hours). Resumable: run it again and it continues. Log: results/run.log
set -euo pipefail
cd "$(dirname "$0")"
. .venv/bin/activate
mkdir -p results
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export DF_THREADS=2                     # CPU threads for DNAformer if no GPU
LAPTOP_SETS=song_0d,dnaf_illu,organick,meiser_unaged,dnaf_nano,cnr,chandak0,antk_f1,lietard_capped   # all nine datasets (v13)
python run_stats.py --no-dedup --only $LAPTOP_SETS --dry
python run_stats.py --no-dedup --only $LAPTOP_SETS "$@" 2>&1 | tee -a results/run.log
python analyze.py | tee results/analysis.log
echo "Finished. Send back results/trials.jsonl and results/summary.json"
