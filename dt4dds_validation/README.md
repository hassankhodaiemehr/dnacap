# DT4DDS in-silico validation — laptop run

Pre-registered protocol: `PROTOCOL.md`. Predictions for scenarios A–D and Asig06 are already frozen
(`predictions_*.json`, each with a SHA-256 and UTC time); the scripts never overwrite an existing prediction.

The cloud session is decoding scenarios A and D. This laptop run decodes scenarios B (electrochemical synthesis) and
C (photolithographic synthesis) and runs nine design-knob settings on the Twist/Illumina chain (PCR cycles with Taq,
synthesis coverage bias, ageing), each with its own calibration run, frozen prediction and fresh test pool.

## Steps (WSL Ubuntu)

```bash
cp -r "/mnt/d/Deletion Capacity/DNA Storage/dt4dds_validation" ~/dt4dds_validation
cd ~/dt4dds_validation && chmod +x setup.sh run.sh run_sweep.sh
./setup.sh                 # ~2 min: venv with numpy, scipy, edlib, dt4dds 1.1.0; compiles the C kernels
./run.sh                   # resumable; uses 80% of the cores (set W=12 ./run.sh to choose)
```

When it prints `Finished`, copy back:

```bash
cp -r results calib predictions_*.json "/mnt/d/Deletion Capacity/DNA Storage/dt4dds_validation/"
```

Expected time on a 30-core laptop: about 1–2 hours. Nothing here needs a GPU.
