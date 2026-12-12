# DT4DDS validation — results (13 settings, 2026-12-11)

All predictions were frozen before decoding. All 13 prediction files have valid SHA-256 hashes, and each freeze
time precedes its trial records. Every point has 40 trials. Coverage is index-assigned reads per strand at a 10% file
error rate (logistic crossing, bootstrap 95% CI). Floor = c_UB, the fitted-model ordered-cluster limit.

| Setting | Density | Floor c_UB | Pre-registered band | Ours c10 | Trellis BMA c10 | Saving | Band | Floor held |
|---|---|---|---|---|---|---|---|---|
| A Twist/HiFi | 1.80 | 2.65 | 2.60–2.85 | 3.09 | 3.12 | 1% | miss | yes |
| B electrochemical | 1.44 | 4.05 | 5.76–9.03 | 8.73 | 8.90 | 2% | pass | yes |
| C photolithographic | 1.12 | 1.10 | 3.42–5.35 | 3.01 | 3.55 | 15% (p = 2e-9) | miss (better than predicted) | yes |
| D Twist + 2 half-lives ageing | 1.70 | 2.30 | 2.30–2.55 | 2.53 | 2.76 | 8% (p = 0.004) | pass | yes |
| Taq PCR, 5 cycles | 1.80 | 2.70 | 2.65–2.90 | 3.06 | 3.15 | 3% | miss | yes |
| Taq PCR, 15 cycles | 1.80 | 2.65 | 2.65–2.90 | 3.01 | 3.02 | 0% | miss | yes |
| Taq PCR, 25 cycles | 1.80 | 2.75 | 2.75–3.00 | 3.16 | 3.24 | 3% | miss | yes |
| Taq PCR, 35 cycles | 1.80 | 2.75 | 2.80–3.05 | 3.20 | 3.32 | 4% | pass | yes |
| Coverage spread σ = 0.15 | 1.80 | 2.45 | 2.45–2.70 | 2.81 | 2.76 | −2% | miss | yes |
| Coverage spread σ = 0.6 | 1.80 | 3.55 | 3.50–3.75 | 4.17 | 4.31 | 3% | miss | yes |
| Coverage spread σ = 1.0 | 1.80 | 6.75 | 6.75–7.00 | 8.58 | 8.66 | 1% | miss | yes |
| Ageing, 1 half-life | 1.80 | 2.75 | 2.70–2.95 | 3.13 | 3.24 | 4% | miss | yes |
| Ageing, 3 half-lives | 1.80 | 3.40 | 3.40–3.65 | 4.05 | 4.23 | 4% | miss | yes |

**Pre-registered checks**
- **P1:** fitted rates match the realised rates.
- **P4 (floor):** 26 of 26 crossings, both receivers, lie above the floor.
- **P5 (ours ahead of Trellis BMA):** 12 of 13; σ = 0.15 is a tie within the CIs.
- **P3 (bands):** only 3 of 13 pass. The low-error band (c_LB − 0.05 to c_LB + 0.20), calibrated on two public
  datasets, is too narrow: observed c10 is 1.08–1.26 times c_LB. In C the receiver did better than the
  error-prone band.

**Post hoc (not pre-registered)**
- The measured lower limit ranks all 13 settings (Spearman 0.98, p = 1e-8).
- At the observed crossing, the low-error settings carry density + 0.036–0.062 bits/nt.
- A single leave-one-out code gap (~0.048 bits/nt) predicts c10 to a median 2.3% (max 6.8%) over the 2.8–8.6
  reads range.
- Calibration pools regenerated in the cloud (for this post hoc step only) differ from the laptop runs by up to 0.2
  reads in c_UB and c_LB, because dt4dds is not bit-reproducible across machines. The frozen laptop values above are
  authoritative.

**Biology readout (chain A, density 1.80)**
- **Synthesis coverage spread dominates:** σ 0.15 → 0.3 → 0.6 → 1.0 needs 2.81 → 3.09 → 4.17 → 8.58 reads.
- **PCR cycles (5–35, Taq) barely matter:** 3.01–3.20 reads.
- **Ageing:** 1 half-life needs 3.13 reads, 3 half-lives 4.05.
- **Electrochemical synthesis (σ = 1.3)** is coverage-limited: 8.7 reads at 1.44 bits/nt, and soft decoding gains
  only 2%.
- **Photolithographic synthesis** is error-limited: soft decoding gains 15%.
