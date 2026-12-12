#!/usr/bin/env bash
cd "$(dirname "$0")/.."
bash readbudget/test_pools.sh H1 A 1.0 4 5 7101 --knob sigma=0.1 --knob rate=0.85
bash readbudget/test_pools.sh H2 A 1.0 4 5 7201 --knob sigma=0.8
bash readbudget/test_pools.sh H3 A 1.0 4 10 7301 --knob sigma=0.45 --knob S=750
bash readbudget/test_pools.sh H4 C 0.6 4 5 7401 --knob rate=0.65
echo "ALL DONE $(date -u)"
