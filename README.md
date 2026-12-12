# dnacap

Computational companion to *Quantifying information loss across the synthesis, amplification, storage and sequencing of DNA data* by Hassan Khodaiemehr, Malihe Aliasgari, and Chen Feng.

## What the paper asks

When a file is stored in DNA, it is split across many short strands. Some strands never appear in the sequencing reads, some appear with errors, and part of each strand is used for an address rather than file data. The paper asks which of these losses matters most, and whether a small calibration run can predict how much sequencing a decoder will need.

The study analyzes sequencing reads from 17 public datasets across eight studies. It compares three things: the information limits of fitted models, the information estimated from actual reads, and the read depth at which decoders recover whole files. Keeping these separate shows both where information is lost and how much of the remaining information a decoder can recover.

## What the study found

- **The main loss depends on the workflow.** For array-synthesized DNA read with Illumina, sequence errors accounted for less than 1% of capacity. Uneven strand abundance left some strands unread, and strand addresses consumed space that could otherwise store data.
- **Decoder choice matters more when reads are error-prone.** In the tested photolithographic and nanopore datasets, the decoder needed 15–42% fewer reads than Trellis BMA. It combines confidence scores from retained reads instead of committing early to a single sequence estimate.
- **A calibration run predicted read depth in simulation.** A rule fixed before testing predicted the fitted read depth for 10% file error to within 4% in four new DT4DDS settings, using one calibration run per setting. Its nominal 90% prediction intervals covered only two of the four fitted values. The test did not establish a reliable sequencing margin or validate the predictor on physical pools.

An [earlier preprint](https://www.researchsquare.com/article/rs-11653509/v1) presents the loss analysis without the digital-twin validation.

## Code and reproducibility

- [`Supplementary_Software/dnacap/`](Supplementary_Software/dnacap/) contains the Python package for channel fitting, information bounds, coverage analysis, and decoding.
- [`Supplementary_Software/analysis/`](Supplementary_Software/analysis/) and [`Supplementary_Software/benchmark/`](Supplementary_Software/benchmark/) contain analysis and benchmark code, along with saved results.
- [`dt4dds_validation/`](dt4dds_validation/) contains the digital-twin scripts, saved calibration outputs, predictions, and decoding trials. The [frozen read-budget protocol](dt4dds_validation/readbudget/PROTOCOL_READBUDGET.md) and its [SHA-256 manifest](dt4dds_validation/readbudget/FREEZE_HASHES.json) are included.

Install the package from the repository root with `python -m pip install ./Supplementary_Software/dnacap`. The [package README](Supplementary_Software/dnacap/README.md) lists its prerequisites.

To rescore the saved held-out decoding trials without running the simulator, run `python dt4dds_validation/readbudget/analyze_rb.py H1 H2 H3 H4` in a working copy with NumPy and SciPy installed. This writes `dt4dds_validation/readbudget/heldout_results.json` in that copy.

This repository contains the computational materials from Supplementary Software 1 and 4. The strand-set inputs and raw calibration pools in Supplementary Software 2–3 and 5–7 are not included here. Some historical scripts refer to inputs supplied separately and assume the working layout documented in their companion READMEs.

The authors' software is released under the [MIT License](LICENSE). Third-party software and datasets remain subject to their own terms.
