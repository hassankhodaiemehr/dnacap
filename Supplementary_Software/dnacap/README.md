# dnacap

**Information limits of DNA data storage, computed from sequencing reads.**

`dnacap` turns a set of designed strands and their sequencing reads into numbers a storage-system designer can act on:

| step | what it computes | command |
|---|---|---|
| fit | position-dependent insertion/deletion/substitution channel, by EM on the alignment lattice | `dnacap fit` |
| bounds | proved lower and upper bounds on the capacity for *k* reads (Theorem 1), the strand length up to which the optimal input is provably uniform (Theorem 2), and an exact block cap (Proposition 1) | `dnacap bounds` |
| air | achievable information rate measured directly on the reads (mismatched decoding) | `dnacap air` |
| pool | pool-level rate for any coverage and strand-abundance distribution, including dropouts and the index cost | `dnacap pool` |
| cost | cost-optimal mean coverage and the resulting cost per stored bit, as a function of the read/write cost ratio | `dnacap cost` |
| decode | stores a random file in an outer code spread over the strands and decodes it from the reads with an iterative soft receiver (or consensus baselines) | `dnacap decode` |

All rates are in bits per nucleotide. The methods are described in Khodaiemehr, Aliasgari and Feng, *How close is DNA data storage to its information limits?* (2026).

## Install

```bash
pip install .                      # needs a C compiler; the C kernels are compiled on first import
pip install .[baselines]           # + abPOA consensus baseline
```

Published reconstruction baselines (BMA-lookahead, Iterative reconstruction; Sabary et al. 2024) are used through the
authors' C++ code: clone `https://github.com/omersabary/Reconstruction`, build it, and set `DNACAP_RECON_DIR`.
DNAformer (Bar-Lev et al. 2025) needs `pip install .[dnaformer]`, its repository and checkpoint (`DNACAP_DNAFORMER_DIR`).

## Input

* `--designs designs.fa` (equal-length designed strands, primers removed) and `--pairs reads.tsv` with lines
  `design_index<TAB>read` (reads already trimmed to the payload and assigned to designs, e.g. with minimap2), or
* `--clusters clusters.txt` in the common cluster format (design line, a `*****` line, reads, blank lines).

## Example

```bash
dnacap simulate --out sim --n 400 --N 80                    # or use your own data
dnacap fit    --pairs sim.tsv --designs sim.fa -o model.json
dnacap bounds model.json --ks 1,2,3 --block-cap
dnacap air    --pairs sim.tsv --designs sim.fa model.json
dnacap pool   --rates '{"1":1.79,"2":1.93,"3":1.97}' --coverage 2 5 10
dnacap cost   --rates '{"1":1.79,"2":1.93,"3":1.97}' --N 80 --rho 1e-4 1e-2
dnacap decode --pairs sim.tsv --designs sim.fa model.json --rate 0.85 --coverage 3 5
```

Python:

```python
import dnacap as dc
reads = dc.load_pairs('reads.tsv', 'designs.fa')
ch = dc.fit_channel(reads)
print(dc.bounds(ch, ks=[1, 2, 3]))
print(dc.air(reads, ch))
```

## Reproducing the paper

`paper/` contains the scripts that produced every number, table and figure of the paper from the public datasets
(see `paper/README.md` for the dataset accessions and the order in which to run them).

## Tests

```bash
python -m pytest tests
```

## License

MIT
