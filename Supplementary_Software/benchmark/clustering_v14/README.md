# v14 clustering check (design-free clustering inside every decoding trial)

Run in the cloud session on 2026-10-29 (2 cores, 3.5 h, 5,020 trials, 0 errors). Not needed on the laptop.

Same protocol as v13 (5 strand sets, 99% Clopper-Pearson, >= 60 trials to pass, >= 20 to fail; cap 150 instead of 300),
except that after the read subsample is drawn the reads of all 1,500 designs are pooled, shuffled and clustered without
labels (`core/clusterer.py`: MinHash LSH + edit-distance verification + union-find, singletons attached by k-mer
voting). Each design receives the largest cluster whose majority read is its own; labels are used only for this
placement and for scoring. Receivers: ours (always collapses identical reads) and Trellis BMA, the best published
method on all seven pools, at its better read-collapsing setting from v13/v13b. The two DNAformer pools already use
their authors' clustering and are not rerun.

Clustering parameters (k, threshold/N, LSH bands) were tuned per dataset by `tune.py` on strand set 0 with a
subsample seed (5) never used in the benchmark: highest recall with purity >= 0.995 (`tune.log`).

To reproduce: copy `data/` from `../dna_stats_run_v13/`, compile `core/*.c` as in v13 `setup.sh`, then
`python run_clus.py --workers N` and `python analyze_clus.py`.

Files: `run_clus.py`, `core/clusterer.py`, `tune.py`, `tune.log`, `analyze_clus.py`, `results/trials.jsonl`,
`results/summary_clus.json`, `run.log`.
