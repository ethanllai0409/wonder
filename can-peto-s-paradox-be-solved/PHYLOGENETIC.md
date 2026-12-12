# Phylogenetic binomial extension

The GLMM uses actual binomial counts and denominators with correlated phylogenetic and independent species Gaussian effects. The likelihood is approximated by Laplace integration.

| Endpoint | Species | Mass log-odds slope per 10-fold kg | 95% profile interval |
|---|---:|---:|---|
| mortality | 189 | 0.0719 | [-0.1514, 0.3114] |
| mammal malignancy | 90 | 0.1893 | [-0.0576, 0.4411] |

Both intervals span zero. This is not proof of flat risks or a general solution of the paradox.

Three optimizer starts agree in each fit. A zero-variance limit recovers the ordinary binomial likelihood. One- and two-species quadrature fixtures check the Laplace implementation and quantify its approximation error; they do not establish accuracy on the complete data.

## Approximation diagnostic found a limitation
Three importance-sampling checks (20,000 draws each) estimate corrections to the log marginal integral of about 0.75 to 1.11 for mortality and 0.58 to 0.68 for malignancy. Mortality effective sample sizes are only about 35 to 236 of 20,000. These diagnostics indicate material approximation error and unstable tail sampling. They do not correct the optimum or profile intervals. Treat the reported intervals as exploratory and uncalibrated; use better integration or converged MCMC before a decisive inference.

## Limitations
- Laplace integration, profile-likelihood asymptotics and one deposited phylogenetic tree.
- No age, ascertainment, longevity or gestation correction in this extension.
- Mortality excludes two species absent from the tree rather than grafting them onto congeners.
- This is independent exploratory code, not a replication of the published Bayesian models or verification by an independent agent.
