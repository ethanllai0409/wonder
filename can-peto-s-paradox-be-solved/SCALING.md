# Scaling is a different question from a zero correlation

The complementary-log-log link writes p=1-exp(-c*M^alpha). A mass-proportional cumulative hazard has alpha=1; a flat hazard has alpha=0.

| Endpoint/model | Species | Exponent | 95% species interval |
|---|---:|---:|---|
| mortality | 191 | -0.0606 | [-0.1322, 0.0109] |
| mammal malignancy | 90 | 0.0383 | [-0.0281, 0.1047] |
| mammal malignancy + gestation | 87 | 0.1512 | [0.0825, 0.2198] |
| endotherms | 169 | 0.0127 | [-0.0730, 0.0984] |
| endotherms published exclusions | 164 | 0.0671 | [0.0047, 0.1295] |

These are exploratory fits to zoo endpoints, not estimates of cell-level causal effects. Rejecting a naive size-only null does not identify enhanced DNA repair, immunity, target-cell scaling or any other specific mechanism.

## A competing-risk counterexample
An unfitted healthy-to-cancer-to-death model gives prevalence=lambda/(lambda+mu) and cancer mortality=prevalence*delta/(delta+mu). Here lambda rises with mass while progression slows enough for prevalence to rise and cancer mortality to fall. A seeded Monte Carlo check validates both formulas.

This shows endpoint sign reversals can occur without decreasing cancer initiation. It does not explain the measured species.

## Multistage compensation
Under H=c*M*(u*T)^k/S, with T~M^b, u~M^-a, S~M^s, flat H requires 1+k*(b-a)-s=0. Setting a=b alone leaves a mass exponent of one. Many combinations of mutation, progression, cell-target or suppression changes are observationally indistinguishable under a single cross-species slope.

## Limits
- The mass-proportional null assumes target cells proportional to mass and identical cell-level exposure, progression and detection.
- Necropsy prevalence and mortality are not a common lifetime initiation probability.
- Robust species intervals do not control phylogeny or age/ascertainment confounding.
- These counterexamples demonstrate non-identifiability; neither model has been validated as an account of the real data.
