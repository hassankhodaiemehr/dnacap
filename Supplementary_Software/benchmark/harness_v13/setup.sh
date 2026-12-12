#!/usr/bin/env bash
# One-time setup (Linux or WSL2 Ubuntu). Creates .venv, compiles the C kernel, builds the published reconstruction
# code, and fetches DNAformer with its checkpoint (1.2 GB). Safe to re-run.
set -e
cd "$(dirname "$0")"
command -v gcc >/dev/null && command -v g++ >/dev/null || { echo "Installing compilers (sudo)"; sudo apt-get update && sudo apt-get install -y build-essential git python3-venv python3-dev; }

python3 -m venv .venv
. .venv/bin/activate
pip install -q --upgrade pip
pip install -q numpy scipy edlib pyabpoa einops gdown pandas
# PyTorch: CUDA build if an NVIDIA GPU is visible, else CPU build
if command -v nvidia-smi >/dev/null && nvidia-smi >/dev/null 2>&1; then
  pip install -q torch --index-url https://download.pytorch.org/whl/cu121
else
  pip install -q torch --index-url https://download.pytorch.org/whl/cpu
fi

gcc -O3 -march=native -shared -fPIC -fopenmp -o core/libdetect.so core/detect.c -lm
gcc -O3 -march=native -shared -fPIC -fopenmp -o core/libtbma.so core/tbma.c -lm

mkdir -p ext && cd ext
[ -d Reconstruction ] || git clone --depth 1 https://github.com/omersabary/Reconstruction.git
(cd Reconstruction/Iterative && g++ -std=c++11 -O3 -w -o DNA *.cpp)
(cd Reconstruction/BMALA && g++ -std=c++11 -O3 -w -o BMALA BMALookahead.cpp)
[ -d Deep-DNA-based-storage ] || git clone --depth 1 https://github.com/itaiorr/Deep-DNA-based-storage.git
if [ ! -f dnaformer_ckpt/checkpoints/DNAFormer_siamese.pth ]; then
  gdown --folder https://drive.google.com/drive/folders/1y3cJ3bJdRcrzmEpzlKIosl-b8N5NXEWJ -O dnaformer_ckpt
fi
cd ..
python - <<'EOF'
import torch, os
print('torch', torch.__version__, '| CUDA available:', torch.cuda.is_available(), '|', torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'CPU only')
print('CPU cores:', os.cpu_count(), '-> workers (80%):', max(1, int(0.8 * os.cpu_count())))
EOF
echo "Setup complete. Next: ./run.sh"
