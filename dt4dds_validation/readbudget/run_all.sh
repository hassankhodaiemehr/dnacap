#!/usr/bin/env bash
cd "$(dirname "$0")/.."
bash readbudget/calib_one.sh H2 A --knob sigma=0.8 --knob rep=7201
python3 readbudget/predict_rb.py H2
bash readbudget/calib_one.sh H3 A --knob sigma=0.45 --knob S=750 --knob rep=7301
python3 readbudget/predict_rb.py H3
bash readbudget/calib_one.sh H4 C --knob rate=0.65 --knob rep=7401
python3 readbudget/predict_rb.py H4
echo "all predictions frozen $(date -u)"
bash readbudget/test_one.sh H1 A 1.0 --knob sigma=0.1 --knob rate=0.85 --knob rep=7101 --knob F=20
bash readbudget/test_one.sh H2 A 1.0 --knob sigma=0.8 --knob rep=7201 --knob F=20
bash readbudget/test_one.sh H3 A 1.0 --knob sigma=0.45 --knob S=750 --knob rep=7301 --knob F=40
bash readbudget/test_one.sh H4 C 0.6 --knob rate=0.65 --knob rep=7401 --knob F=20
echo "ALL DONE $(date -u)"
