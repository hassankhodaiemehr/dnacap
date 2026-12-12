# Supplementary Software — "Where DNA data storage loses its bits" (version 13, 30 October 2026)

Everything needed to regenerate the numbers, tables and figures of the manuscript and Supplementary Information.
Python >= 3.10 with numpy, scipy, matplotlib, edlib (pyabpoa and torch only for the abPOA/DNAformer baselines); gcc.

| Folder | Contents |
|---|---|
| `dnacap/` | Package: channel fitting, Theorem 1 bounds, orbit-reduced Blahut-Arimoto (dual certificates), certified and measured rates, pool and cost planning, decoding. |
| `figures_v9/dna_limits_code_v9.zip` | Fitted channels, measured rates (`results_all.json`), pool grid (`audit.json`), theory (`theory_ds.json`), design and cost curves, decoder screening (`dec_*.json`), benchmark of kernels (`bench.json`). |
| `analysis/v12/` | Scripts and results of the v12 revision (gaps, abundance model B, audit of published systems, tail corrections `trunc_corr.json`, orbit checks). |
| `analysis/v13/code_v13/` | Scripts of this version (see commands below). |
| `analysis/v13/results/` | Merged benchmark (`decoder_merged.json`), exploratory summaries (`v13/`, `v13b/`, `v12_summary.json`), confirmation run (`confirm_v15/trials.jsonl`, 5,200 records), crossings, model bracket, clustering stress test, loss accounting (`headroom.json`). |
| `benchmark/harness_v13/` | Decoding harness: five design sets per dataset (`data/`), receivers (`core/`), exploratory runner `run_stats.py`, confirmation runner `run_confirm.py`, `setup.sh`. |
| `benchmark/results_v13_collapse/`, `results_v13b_nocollapse/` | Exploratory trial records (15,660 + 7,000). |
| `benchmark/clustering_v14/` | Design-free clustering check (5,020 records), tuning log and code. |
| `figures/` | Figure scripts of this version (Fig. 5, Supplementary Figs 2-4) and their small inputs. |

## Commands

```
# environment
cd benchmark/harness_v13 && bash setup.sh            # compiles core/*.c; DNAformer/abPOA optional

# exploratory runs (adaptive; descriptive)
python run_stats.py --workers 25                     # read collapsing on  -> results/trials.jsonl (v13)
python run_stats.py --workers 25 --no-dedup          # read collapsing off (v13b)
python analyze.py

# prespecified confirmation run (fixed n = 200 per point, fresh files, paired)
python run_confirm.py 25                             # -> results/trials.jsonl (5,200 records)

# clustering check
cd ../clustering_v14 && cp -r ../harness_v13/data . && python run_clus.py --workers 25 && python analyze_clus.py

# tables and figures of the decoding section
cd ../../analysis/v13/code_v13
python merge_decoder.py ../results                    # best collapse setting per receiver
python crossing.py ../results                         # logistic crossings (descriptive)
python decoder_v13.py ../results ../results/confirm_v15/trials.jsonl OUT   # Table 3, Fig. 6, SI confirmation table
python perset_table.py ../results OUT                 # SI per-set table
python model_bracket.py song_0d 0.009                 # SI fitted-model bracket (run in benchmark/harness_v13 for data/)
python model_bracket.py dnaf_illu 0.002
python scale_test.py                                  # clustering pool-size stress test (needs data/ and core/clusterer.py)
python headroom.py && python fig_head.py OUT/fig_headroom   # loss accounting (needs ../v9 and ../pool inputs)
```

`MANIFEST.md` of the v12 analysis (`analysis/v12/`) lists the remaining scripts with their outputs.
Random seeds: exploratory trials 101+, confirmation trials 500000-500199 with code seeds 4000000 + 7 x (trial - 500000),
clustering tuning seed 5 (never used in the benchmark).
