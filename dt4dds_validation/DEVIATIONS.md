# Deviations and notes logged after the predictions were frozen (2026-12-11 05:33 UTC)

1. theory_gen.sandwich returns +inf for the Theorem-1 lower bound at k >= 6 in scenario A (fitted insertion rate 1e-9,
   overflow). Used only for `model_LB_coverage` (informational); P2 uses the upper bound (finite) and the measured
   lower limit, so no frozen prediction is affected.
2. CustomArray synthesis length-bias profiles (calibrated on 117-nt oligos) were stretched by linear interpolation to
   the 126-nt synthesized length (index 16 + payload 110). Applied identically to calibration and test pools, before
   any prediction.
3. Scenario B was pre-assigned to the error-prone class in PROTOCOL.md; its fitted error rates (deletion 0.64%,
   substitution 0.17%) are in fact close to the low-error public array data, while its coverage spread (CV 1.9,
   8.9% dropouts) is extreme. The pre-registered rule is kept; both readings are reported.
