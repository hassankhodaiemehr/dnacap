# dnacap

Computational companion to *Quantifying information loss across the synthesis, amplification, storage and sequencing of DNA data* by Hassan Khodaiemehr, Malihe Aliasgari, and Chen Feng.

- [`Supplementary_Software/dnacap/`](Supplementary_Software/dnacap/) contains the Python package for channel fitting, information bounds, coverage analysis, and decoding.
- [`Supplementary_Software/analysis/`](Supplementary_Software/analysis/) and [`Supplementary_Software/benchmark/`](Supplementary_Software/benchmark/) contain analysis and benchmark code, along with saved results.
- [`dt4dds_validation/`](dt4dds_validation/) contains the digital-twin scripts, saved calibration outputs, predictions, and decoding trials. The [frozen read-budget protocol](dt4dds_validation/readbudget/PROTOCOL_READBUDGET.md) and its [SHA-256 manifest](dt4dds_validation/readbudget/FREEZE_HASHES.json) are included.

Install the package from the repository root with `python -m pip install ./Supplementary_Software/dnacap`. The [package README](Supplementary_Software/dnacap/README.md) lists its prerequisites.

To rescore the saved held-out decoding trials without running the simulator, run `python dt4dds_validation/readbudget/analyze_rb.py H1 H2 H3 H4` in a working copy with NumPy and SciPy installed. This writes `dt4dds_validation/readbudget/heldout_results.json` in that copy.

This repository contains the computational materials from Supplementary Software 1 and 4. The strand-set inputs and raw calibration pools in Supplementary Software 2–3 and 5–7 are not included here. Some historical scripts refer to inputs supplied separately and assume the working layout documented in their companion READMEs.

The authors' software is released under the [MIT License](LICENSE). Third-party software and datasets remain subject to their own terms.
