# DT4DDS in-silico validation — pre-registered protocol (frozen before any test pool is decoded)

## Purpose
Test whether the framework, applied to a **calibration** sequencing run of a chemistry, predicts what happens when a
**new file** is stored with that chemistry: the decoding coverage of the iterative receiver, the floor no receiver
should beat, and the gain over Trellis BMA. The physical process is the DT4DDS digital twin (Gimpel et al., Nat
Commun 2023; Digital Discovery 2024), whose errors and biases are calibrated on wet-lab data and are **not** of the
form of our fitted model (homopolymer- and position-dependent rates, read-correlated deletions in electrochemical
synthesis, truncated photolithographic oligos, PCR efficiency bias, sequencing-position substitution profiles,
breakage on ageing). This makes it a test of misspecification as well as of prediction.

## What this removes from the public-data analysis
1. Retrospective coset replay → a prospective encoder with a message-independent scrambler (designs uniform).
2. Uniform-reference scores on constrained designs → designs are uniform, so uniform-input AIRs are operational.
3. Ordered-cluster genie → reads are trimmed and clustered by a sequenced index without design labels.
4. Fixed design sets → every test codeword has its own code, interleaver, scrambler, message and designs.

## Scenarios (fixed now)
Oligo = forward primer (20) + index (L_I) + payload (N = 110) + reverse primer (21); index + payload are synthesized,
primers attached error-free (DT4DDS convention); reads = R1 of iSeq100 2×150, trimmed at the reverse adapter.

| ID | DT4DDS chain | arm | density (bits/payload nt) |
|---|---|---|---|
| A | Twist synthesis → HiFi PCR 15 cycles → iSeq100 | L_I 10, no pilots, IRA rate 0.90 | 1.80 |
| B | Electrochemical (CustomArray) synthesis → Taq PCR 15 cycles → iSeq100 | L_I 16, pilot every 10th base, rate 0.80 | 1.44 |
| C | Photolithographic synthesis → HiFi PCR 15 cycles → iSeq100 | L_I 16, pilot every 5th base, rate 0.70 | 1.12 |
| D | Twist synthesis → ageing 2 half-lives → HiFi PCR 15 cycles → iSeq100 | L_I 10, no pilots, rate 0.85 | 1.70 |

Physical redundancy 50 molecules per design; sequencing 15 reads per design. Calibration pool: 1 codeword × 1,500
strands, DT4DDS seed 101. Test pool: 5 codewords × 1,500 strands, DT4DDS seed 202, codes/scramblers from other seeds.

## Predictions (computed from the calibration pool only, written to `predictions_<ID>.json` with SHA-256)
- **P1** fitted positional channel (mean insertion, deletion, substitution rates) vs the DT4DDS settings.
- **P2** coverage at which the pool-level ordered-cluster upper limit of the fitted model reaches the density, `c_UB`;
  same for the lower limit from measured rates (consensus k ≤ 20 and joint k ≤ 3, simultaneous 95% lower
  confidence bounds), `c_LB`. Coverage = trimmed, length-accepted, index-assigned reads per strand; coverage law =
  binomial thinning of the calibration per-design counts.
- **P3** 10%-file-error crossing of our receiver, `c10`, from the rule calibrated on the seven public datasets with
  uniform-like designs (Table 3): low-error chemistries (A, D) `c10 ∈ [c_LB − 0.05, c_LB + 0.20]`; error-prone
  chemistries (B, C) `c10 ∈ [1.34 c_LB, 2.10 c_LB]`.
- **P4** no receiver crosses 10% below `c_UB` (consistency of the fitted-model limit with the physical channel).
- **P5** our receiver crosses below Trellis BMA (same pilots, same channel model, same clusters).

## Test (run only after the predictions file exists)
Coverage grid in 0.25-read steps; 40 trials per point (8 per codeword, independent binomial read subsamples, all
reads of a strand dropped together when its cluster is empty); our receiver (identical reads collapsed) and Trellis
BMA on the same subsamples. File success = all message bits recovered (CRC). Crossing = logistic fit in log c,
bootstrap 95% CI. A prediction passes if the crossing CI overlaps the predicted interval (P3), lies above `c_UB`
(P4), and ours < Trellis BMA (P5).

## Secondary (design knobs, after the core test)
PCR cycles (5–35, Taq), synthesis coverage bias (σ 0.15–1.3), ageing (0–3 half-lives) on chain A: framework
prediction of `c10` from a calibration run at each knob setting versus decoding of a fresh test pool.
