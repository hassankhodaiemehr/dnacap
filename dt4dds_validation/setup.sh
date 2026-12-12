#!/usr/bin/env bash
# One-time setup (Linux / WSL2 Ubuntu). Creates .venv and compiles the C kernels.
set -e
cd "$(dirname "$0")"
command -v gcc >/dev/null || { sudo apt-get update && sudo apt-get install -y build-essential python3-venv python3-dev; }
python3 -m venv .venv
. .venv/bin/activate
pip install -q --upgrade pip
pip install -q numpy scipy edlib dt4dds==1.1.0
for f in fit detect tbma ids air; do gcc -O3 -march=native -shared -fPIC -fopenmp -o core/lib$f.so core/$f.c -lm; done
python -c "import os; print('CPU cores:', os.cpu_count(), '-> workers (80%):', max(1, int(0.8 * os.cpu_count())))"
echo "Setup complete. Next: ./run.sh"
