# Decoder statistics run, v13 (laptop)

v13 repeats the v12 benchmark with two changes:

1. **Read deduplication for every receiver.** After each read subsample is drawn, identical reads within a cluster
   are collapsed to one copy. This happens before any receiver sees them: ours, Trellis BMA, abPOA, Iterative
   reconstruction and DNAformer. It needs no design, and coverage still counts sequenced reads. It removes the failure
   on Lietard strand set 3, where 40 copies of one off-target molecule swamped the 3 genuine reads (see
   `../ncomms_v12/lietard_diagnosis/README.md`).
2. **Tighter statistics.** The run uses exact **99%** Clopper–Pearson intervals; v12 used 95%.
   - A coverage point counts as reliable (file error rate below 10%) only after at least **60** trials.
     0 failures in 60 trials gives a 99% upper limit of 0.085.
   - A failing point still stops after 20 trials.
   - Points near the threshold may run up to **300** trials, or 150 for Iterative reconstruction and DNAformer.
     At 300 trials the interval is about ±4%.
   - Quarter-read coverage steps are added just below and at each v12 threshold.

Everything else is as in v12: five independent strand sets, the same data and the same code. `--no-dedup` reproduces
the v12 protocol.

**Expected time:** roughly 1.5–2 times v12, about 10–13 h, within the 19 h budget. The run is resumable.

## Steps in WSL2 Ubuntu

Open a WSL2 Ubuntu terminal.

**1. Copy the folder into Linux.** Reuse the external tools and DNAformer checkpoint from v12 to skip the 1.2 GB
download.

```bash
cp -r "/mnt/d/Deletion Capacity/DNA Storage/dna_stats_run_v13" ~/dna_stats_run_v13
cd ~/dna_stats_run_v13 && chmod +x setup.sh run.sh
cp -r ~/dna_stats_run_v12/ext/. ext/
```

**2. Setup** takes about 5–10 minutes and may ask for your password once.

```bash
./setup.sh
```

At the end it reports the GPU and the number of workers.

**3. Quick check.** This takes about 1 minute and should print `read deduplication: ON` and a list of coverage points.

```bash
. .venv/bin/activate && python run_stats.py --dry && deactivate
```

**4. Start the run.** Keep the laptop plugged in and stop it from sleeping (Windows Settings → Power → Sleep: Never).

```bash
./run.sh
```

If it is interrupted or reaches the time budget, run `./run.sh` again and it continues.

**5. When it prints `Finished`, copy the results back.**

```bash
cp -r results "/mnt/d/Deletion Capacity/DNA Storage/dna_stats_run_v13/"
```

The table and figure scripts use
`results/summary.json` and `results/trials.jsonl`.
