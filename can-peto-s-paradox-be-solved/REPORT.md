# Peto endpoint audit

Independent code; exploratory analyses of pinned public summary datasets.

| Model | Species | Mass coefficient | 95% interval |
|---|---:|---:|---|
| mortality equal species (unweighted species OLS HC3) | 191 | -0.0109 | [-0.0219, 0.0001] |
| mortality binomial (binomial logit with species sandwich HC1) | 191 | -0.1440 | [-0.3129, 0.0250] |
| mortality + longevity (binomial logit with species sandwich HC1) | 191 | -0.1929 | [-0.3527, -0.0331] |
| mortality + order (binomial logit with species sandwich HC1) | 191 | 0.1776 | [0.0253, 0.3298] |
| mortality n>=50 (binomial logit with species sandwich HC1) | 71 | -0.0647 | [-0.3075, 0.1782] |
| mortality beta-binomial (beta-binomial logit with species percentile bootstrap) | 191 | -0.1459 | [-0.2755, -0.0259] |
| mammal malignancy equal species (unweighted species OLS HC3) | 90 | 0.0080 | [-0.0066, 0.0226] |
| mammal malignancy binomial (binomial logit with species sandwich HC1) | 90 | 0.0951 | [-0.0666, 0.2568] |
| mammal malignancy + longevity (binomial logit with species sandwich HC1) | 87 | 0.1736 | [-0.0170, 0.3643] |
| mammal malignancy + order (binomial logit with species sandwich HC1) | 90 | 0.1511 | [-0.1971, 0.4994] |
| mammal malignancy n>=50 (binomial logit with species sandwich HC1) | 35 | 0.1944 | [-0.0245, 0.4132] |
| mammal malignancy beta-binomial (beta-binomial logit with species percentile bootstrap) | 90 | 0.1497 | [-0.0135, 0.3160] |
| mammal malignancy + gestation (binomial logit with species sandwich HC1) | 87 | 0.3705 | [0.2078, 0.5332] |
| endotherms all (binomial logit with species sandwich HC1) | 169 | 0.0295 | [-0.1824, 0.2413] |
| endotherms published exclusions (binomial logit with species sandwich HC1) | 164 | 0.1638 | [0.0127, 0.3149] |
| endotherms + sample size (binomial logit with species sandwich HC1) | 169 | 0.1374 | [-0.0967, 0.3715] |
| mortality phylogeny (approximate empirical-logit PGLS REML, sampling variances omitted) | 189 | 0.0776 | [-0.1143, 0.2694] |
| mortality phylogeny + longevity (approximate empirical-logit PGLS REML, sampling variances omitted) | 189 | -0.0409 | [-0.2762, 0.1944] |
| malignancy phylogeny (approximate empirical-logit PGLS REML, sampling variances omitted) | 90 | 0.2315 | [-0.0006, 0.4636] |
| malignancy phylogeny + longevity (approximate empirical-logit PGLS REML, sampling variances omitted) | 87 | 0.2872 | [-0.0079, 0.5824] |
| overlap mort (binomial logit with species sandwich HC1) | 56 | 0.1016 | [-0.1223, 0.3256] |
| overlap mal (binomial logit with species sandwich HC1) | 56 | 0.2132 | [0.0329, 0.3934] |

Logit coefficients are per 10-fold mass increase; OLS coefficients are proportion changes. Intervals use the method named in the table.

## Interpretation
The sign depends on endpoint, weighting, model and covariates. A single mass slope cannot establish or refute all formulations of Peto's paradox. The model also shows that inverse-lifespan mutation rates alone leave a mass term; additional compensation is needed under its stated assumptions.

## Limitations
- Zoo samples are not population lifetime incidence.
- Mortality and necropsy prevalence are different endpoints and age structures.
- Longevity covariates differ: adult life expectancy versus maximum longevity.
- Species bootstrap assumes independent species; it does not remove phylogenetic dependence.
- PGLS is a transform-based sensitivity only and omits sampling variances.
- No causal molecular mechanism is identified; a flat slope is not proof of equality.
- Many exploratory models are reported; intervals are not multiplicity adjusted.
