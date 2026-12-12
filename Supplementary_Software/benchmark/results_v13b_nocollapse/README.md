# Decoder statistics run, v13b: the v13 protocol without read deduplication

**Why.** v13 collapsed identical reads for every receiver. That fixed our receiver on Lietard, but it hurts methods
that vote across reads: on Illumina data, identical reads are usually correct copies, so they are votes.
- abPOA needed 6 reads instead of 4 on Song and 5.5 instead of 4 on Organick.
- Iterative reconstruction needed 5.5 instead of 4 on Song.
- DNAformer on DNAformer Illumina failed at every coverage up to 6.5.

To compare fairly, every receiver is reported with whichever setting serves it better, both measured with the same
v13 statistics. This run supplies the "without deduplication" half. Results go to this folder's own
`results/`, kept separate from v13.

## Steps in WSL2 Ubuntu

```bash
cp -r "/mnt/d/Deletion Capacity/DNA Storage/dna_stats_run_v13b" ~/dna_stats_run_v13b
cd ~/dna_stats_run_v13b && chmod +x setup.sh run.sh
cp -r ~/dna_stats_run_v13/ext/. ext/
./setup.sh
. .venv/bin/activate && python run_stats.py --no-dedup --dry && deactivate   # must print "read deduplication: OFF"
./run.sh --workers 8          # or more workers if the laptop has more cores
```

When it prints `Finished`:

```bash
cp -r results "/mnt/d/Deletion Capacity/DNA Storage/dna_stats_run_v13b/"
```

**Trimmed run.** v13b re-runs only the baselines that could be the best published method without deduplication.
- Song and DNAformer Illumina: Trellis BMA, abPOA and Iterative.
- Organick and Meiser: Trellis BMA and abPOA.
- Nanopore and photolithographic datasets: Trellis BMA with pilots.

The grid is narrowed to quarter-read steps around the v12 thresholds: 118 coverage points instead of 297, and no
DNAformer.

**Expected time:** roughly 2–3 h with 8 workers. Methods that were a full read or more behind the best in v12 are
taken from v12/v13 unchanged; they cannot change the comparison. The run is resumable: if it stops, run
`./run.sh --workers 8` again.
