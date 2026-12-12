# Frozen read-budget prediction test (written before any held-out pool is generated)

Question: from one calibration sequencing run, can we predict how many reads per strand a new pool needs for our decoder
to reach a 10% file error rate, before any test file is decoded?

## Development data (outcomes known; used to fit, never to test)
The 13 DT4DDS settings of the first validation (summary.json). Calibration curves recomputed from the calibration pools
(runs/<setting>_cal) and the frozen calibration models (calib/air_<setting>.json). The public-read decoding results
were used earlier to set the first prediction bands; they are development data too and are not used as a test here.

## Predictors (frozen in frozen_predictors.json)
Coverage c = index-assigned reads per strand. Curves are computed from the calibration pool only.
- L(c): measured lower-limit information per nucleotide (rates measured on calibration reads, simultaneous 95% lower
  confidence bounds, averaged over the calibration coverage law thinned to c).
- D(c) = 2 (1 - pi_c(0)): dropout-only information (unread strands erased, read strands error-free).
- M1, corrected information predictor (primary): smallest c with L(c) >= density + g_L.
  g_L = 0.0457 bits/nt (mean finite-code gap of the 10 in-domain development settings, SD 0.0075).
  90% prediction interval: c where L(c) reaches density + 0.0313 and density + 0.0602
  (g_L +/- t(0.95, 9) * SD * sqrt(1 + 1/10)).
- B1, uncorrected information predictor: smallest c with L(c) >= density.
- B2, dropout-only predictor (simple): smallest c with D(c) >= density.
- B2c (secondary, sensitivity): smallest c with D(c) >= density + 0.0536 (same finite-code correction fitted to D).
Domain of the correction (from development data): fitted deletion + substitution probability <= 1% per base and
coefficient of variation of reads per design <= 1.3. Settings outside this domain are still predicted and reported, but
flagged out of domain.

## Held-out settings (new DT4DDS seeds, never generated before this file was frozen)
Independent units are files (each with its own code, scrambler, message and designs); one read subsample per file and
coverage.
- H1 clean reads, even coverage: Twist synthesis, HiFi PCR 15 cycles, synthesis spread sigma = 0.1, code rate 0.85
  (new rate), 1,500 strands per file, 20 files.
- H2 clean reads, uneven coverage: Twist, HiFi, sigma = 0.8, rate 0.90, 1,500 strands per file, 20 files.
- H3 different code length: Twist, HiFi, sigma = 0.45, rate 0.90, 750 strands per file (new length), 40 files.
- H4 high-error reads: photolithographic synthesis, HiFi, pilot every fifth base, rate 0.65 (new rate), 1,500 strands
  per file, 20 files. Out of the correction domain by construction.
These test repeatability within the simulator, not transfer to real sequencing data.

## Measurement
Coverage grid in 0.25-read steps from (M1 interval low - 0.75) to (M1 interval high + 1.0), extended upward in 0.25 steps
only if the 10% crossing is not bracketed. c10 = coverage where a logistic fit of file failure on log c reaches 10%;
95% interval by bootstrap over files (1,000 resamples). A crossing is resolved only if the grid contains a point with
observed file error above 10% below c10 and a point with observed file error at or below 10% above c10, and c10 lies
inside the grid; otherwise it is reported as unresolved and not used for validation.

## Success criteria (decided now)
Primary outcome: absolute error |c_pred - c10| in reads per strand; signed error also reported (negative =
underestimated budget). Practical tolerance: 10% of the measured c10.
- S1 accuracy: M1 median absolute relative error <= 10% over resolved in-domain held-out settings.
- S2 added value: M1 mean absolute error lower than both B1 and B2 over all resolved held-out settings.
- S3 uncertainty: M1 90% intervals cover the measured c10 in at least 3 of the 4 settings if all resolve
  (coverage and widths reported).
If S1 and S2 hold, the framework is presented as a read-budget predictor within its domain; otherwise as a diagnostic.
No band, correction or domain is changed after the held-out outcomes are seen.
