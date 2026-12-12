# Reproducing the paper

Scripts in this folder produced every number, table and figure. Paths at the top of the scripts point to a data
directory (`data/proc/`) and must be adapted. Compile the C kernels first:

```bash
gcc -O3 -shared -fPIC -fopenmp -o libfit.so fit.c -lm
gcc -O3 -shared -fPIC -o libids.so ids.c -lm
gcc -O3 -shared -fPIC -o libdetect.so detect.c -lm
```

| step | script(s) | output |
|---|---|---|
| 1. download raw reads and designs (accessions in Supplementary Table 1) | – | `data/raw/` |
| 2. trim, merge, assign reads to designs, extract payloads | `prep_map.py` (see `run_all.sh`, `run_new*.sh`) | `data/proc/<name>.pp`, `.ref.fa` |
| 3. fit channels, model-based bounds, single-read and consensus AIRs | `air_dataset.py` (`run_air*.sh`) | `air_<name>.json` |
| 4. joint (soft) AIRs for k ≤ 3 | `air_soft.py` (`run_soft*.sh`) | `softgain.json` |
| 5. constant-rate theory: block cap, certified rates, uniqueness length | `theory_ds.py` (`run_theory.sh`), `ba_small.py`, `certify.py` | `theory_ds.json`, `uniq_pos.json` |
| 6. pool-level limits and audit of published systems | `audit.py`, `pool.py` | `audit.json`, `design.json` |
| 7. decoding experiments (iterative receiver and consensus) | `sweep_decode.py` (`run_dec*.sh`), `decode_demo.py`, `ira.py` | `dec_*.json` |
| 8. published baselines (BMA-lookahead, Iterative reconstruction, abPOA, DNAformer) | `bench_decoders.py` (`run_bench.sh`), `recon_ext.py`, `dnaformer_wrap.py` | `bench_*.json` |
| 9. shared errors, clustering, homopolymer context | `shared_errors.py`, `cluster_reads.py`, `sweep_clus.py`, `context.py` | `shared_*.json`, `clus_*.json`, `context.json` |
| 10. cost frontier | `cost.py` | `cost.json` |
| 11. computational benchmarks | `bench.py` | `bench.json` |
| 12. tables, numbers and figures | `summarize.py`, `make_tables.py`, `make_bench_tex.py`, `figs_ncs.py`, `fig_concept.py` | LaTeX tables, `figures/` |

External code: Sabary et al. reconstruction algorithms (github.com/omersabary/Reconstruction), DNAformer
(github.com/itaiorr/Deep-DNA-based-storage and its published checkpoint), abPOA (`pip install pyabpoa`), minimap2,
Edlib, BBDuk, NGmerge.
