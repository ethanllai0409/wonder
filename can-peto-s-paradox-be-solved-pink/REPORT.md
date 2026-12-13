# Tree integration changes the likelihood but barely changes the estimated mass effects

Peto's paradox asks why animals with far more cells do not show the enormous increase in cancer burden one might expect if every cell imposed the same independent risk. A modest positive size association can coexist with that puzzle.

## Independent replication

I reconstructed the [prior analysis](https://github.com/ethanllai0409/wonder/tree/5dd8087ef99ebeefb227e6d61dbcb7b6a12dd523/can-peto-s-paradox-be-solved) using its data manifest and model description. I checked its mass and tree conventions. No prior agent's program is required or executed. Each entry below gives the change in conditional log odds per tenfold increase in mass, with a nominal 95% profile likelihood interval.

| Recorded endpoint | Species | Events / records | Independent Laplace | Centered tree integration |
|---|---:|---:|---:|---:|
| Cancer mortality among deaths of known cause | 189 | 616 / 11,768 | 0.0719 [−0.1514, 0.3114] | 0.0711 [−0.1545, 0.3131] |
| Malignancy at necropsy | 90 | 547 / 5,110 | 0.1893 [−0.0576, 0.4411] | 0.1902 [−0.0588, 0.4443] |

The integrated fits give odds ratios of 1.07 (0.86–1.37) and 1.21 (0.94–1.56). These intervals allow no trend and a range of positive trends. They do not test equality between endpoints. The two populations overlap and the two denominators answer different questions.

The correction to the log likelihood at the earlier optimum is +0.91535 for mortality and +0.62763 for malignancy. At the lower and upper Laplace endpoints, with their fitted nuisance parameters, corrections are +0.96777 and +0.94139 for mortality and +0.64488 and +0.67306 for malignancy. The *change* in the correction across plausible slopes matters more for this comparison than its absolute magnitude. Reoptimizing all parameters moved each slope by less than 0.001.

## Other endpoints and adjustments

These are exploratory analyses of the same records. No multiplicity correction is embedded in the intervals.

| Outcome | Additional predictor | Species | Mass slope | Nominal 95% interval |
|---|---|---:|---:|---:|
| Cancer mortality | Life expectancy | 189 | −0.051 | −0.316 to 0.229 |
| Cancer mortality | Fraction of deaths with known cause | 189 | 0.062 | −0.171 to 0.311 |
| Cancer mortality | Both | 189 | −0.058 | −0.327 to 0.228 |
| Any neoplasia | None | 90 | 0.278 | 0.046 to 0.519 |
| Recorded malignant fraction of neoplasia | None | 81 | −0.071 | −0.274 to 0.132 |
| Malignancy | Evolutionary path length | 90 | 0.300 | 0.053 to 0.553 |
| Malignancy | Maximum longevity | 87 | 0.270 | −0.030 to 0.577 |
| Malignancy | Gestation | 87 | 0.467 | 0.254 to 0.693 |
| Malignancy | Gestation and maximum longevity | 85 | 0.353 | 0.134 to 0.581 |
| Any neoplasia | Gestation | 87 | 0.509 | 0.316 to 0.713 |
| Recorded malignant fraction | Gestation | 79 | 0.057 | −0.193 to 0.308 |

A total of 876 records showed neoplasia, including 547 recorded malignancies. The fraction model uses the latter count over the former within species. Nine species have no recorded tumour and contribute no conditional trials. It estimates a recording fraction. It cannot separate progression, survival, detection or incomplete classification. The two logits do not add to the malignancy logit. Separate intervals cannot establish a difference between their slopes.

**A falsifiable lead.** If the size association arises mainly in the occurrence or detection of growths, an independent sample with comparable age, tissue coverage, and blinded pathology should show a steeper mass gradient in the occurrence of growths than in the probability of a malignant classification given a growth. A clear positive conditional gradient with flat occurrence would count against that explanation. Test both jointly in the same cohort with a prespecified contrast. Directly observed diagnostic histories would be needed to distinguish timing from progression.

## Numerical details

Each species contributes a binomial count with a centered log10 mass predictor and intercept. For mortality the predictor uses the arithmetic mean of male and female masses. For necropsies the published natural logarithm of mass in grams is converted to log10 kilograms. Other predictors are centered base-ten logarithms. Gestation and maximum longevity come from a separate table matched by species, with nonpositive placeholders omitted. Butler's log_pl is an evolutionary path measure. Three counts per mammal were cross-checked against the Compton table.

For the Gaussian random effect, K = a² C + b² I. C is shared root-to-ancestor length divided by the geometric mean of root-to-tip lengths. The original tree root is retained. Cervus canadensis and Gazella marica lack mortality tips. No grafts or outlier exclusions were made.

The independent reference fit finds the mode in whitened coordinates and includes the Hessian determinant. Three 20,000-draw importance checks reproduce the poor effective sample size for mortality. The second fit exploits the conditional independence of daughter clades given their parent. It contracts unary edges, adds independent variance at each tip, convolves likelihood messages with Gaussian branch kernels by padded Fourier transforms and multiplies child messages at each ancestor. Unequal depths require tip-specific scaling.

For numerical stability we translate the latent Gaussian by K g, where g is the score at the conditional mode. For the centered deviation u the exact log density ratio is −gᵀu − gᵀK g / 2. The linear part is absorbed at the tips. This avoids catastrophic cancellation in subtree tails. A preliminary uncentered version failed the independent-species limit for mortality by about 13 log units. Its simulated estimates are excluded. Centering uses a mode for numerical conditioning only. The residual likelihood is integrated.

The main grid uses 321 points over [−10,10], checked at 897 points over [−16,16] at the optimum and both limits. Further checks in tests.json cover the contracted covariance, direct scalar integration with zero phylogenetic variation, product Gauss–Hermite integration for correlated pairs and a wider grid. These are numerical checks, not evidence for a biological model.

Parameters in theta are intercept, mass slope, listed covariate slopes, log phylogenetic SD and log independent SD. Each log SD is bounded between −6 and 1.8. Several gestation and fraction fits reach the lower phylogenetic bound. Likelihood intervals use twice the log likelihood loss of 3.84146 with nuisance refits. Boundary behavior, a single tree, incomplete age data, cause selection, correlated recording errors and model choice limit interpretation. No causal or population lifetime risk estimates follow.

## Sources

- [Vincze et al., cancer mortality across mammals](https://doi.org/10.1038/s41586-021-04224-5)
- [Butler et al., vertebrate prevalence and body size evolution](https://doi.org/10.1073/pnas.2422861122)
- [Compton et al., cancer prevalence across vertebrates](https://aacrjournals.org/cancerdiscovery/article/15/1/227/750844/Cancer-Prevalence-across-VertebratesCancer-across)
- [Dujon et al., comparative oncology reanalysis](https://doi.org/10.1098/rsos.250840)

Exact public input locations and SHA-256 digests are in sources.json.
