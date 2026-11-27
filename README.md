# ESTM: Entropy Structural Topic Model

[![R-CMD-check](https://github.com/Bshps/ESTM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Bshps/ESTM/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE.md)

**ESTM** is an open-source, clean-room R/C++17 package implementing the **Entropy Structural Topic Model (ESTM)** via Laplace-variational Expectation-Maximization. Designed for empirical text analysis across both the **social sciences** (e.g., political communication, policy agendas, corporate disclosures, law, sociology, and economics) and the **natural, biomedical, and computational sciences** (e.g., scientific abstracts, clinical narratives, ecological or technical reports, and online scientific forums), ESTM goes beyond measuring *how much* a document discusses each topic. Under any given topic, it also captures *how* a document speaks—whether in broad, general prose or focused, specialized vocabulary—and *how widely* thematic attention varies across documents and groups, giving researchers richer opportunities to uncover topic–document–corpus patterns.

## Working Paper

A companion methodological working paper (*The Entropy Structural Topic Model: Joint Generative Modeling and Statistical Inference for Within-Topic Granularity and Between-Topic Dispersion*) has been submitted to SocArXiv (OSF Preprints) and is currently undergoing moderation. Once publicly posted, a direct link to the full manuscript, DOI, and updated citation details will be added here for readers seeking complete mathematical derivations, simulation benchmarks, and empirical analyses.

## Model Overview

<p align="center">
  <img src="man/figures/estm_plate_diagram.png" alt="Graphical plate representation of the Entropy Structural Topic Model (ESTM)" width="680">
</p>
<p align="center">
  <em>Figure 1. Graphical plate representation of ESTM. Shaded squares denote observed document covariates, shaded circles denote observed word tokens, unshaded circles denote latent variables, and dashed boxes denote corpus-level global parameters.</em>
</p>

Traditional topic models (such as LDA, CTM, and STM) model **what** documents discuss through topical prevalence ($`\theta_{d,k}`$), while holding within-topic lexical concentration and between-topic covariance constant across documents. **ESTM** augments logistic-normal structural topic modeling with two continuous, document-level entropy layers:

1. **Layer 1 — Within-Topic Lexical Granularity ($`\lambda_{d,k}`$)**:
   Each document $`d`$ and topic $`k`$ carries a latent log inverse-temperature parameter $`\lambda_{d,k} \sim \mathcal{N}(\mathbf{g}_d^\top \boldsymbol{\delta}_k,\, \sigma^2_{\lambda,k})`$ that exponentially tilts the baseline topic-word distribution $`\beta_{k,v}`$:

```math
\beta_{d,k,v}(\lambda_{d,k}) = \frac{\beta_{k,v}^{\,\tau_{d,k}}}{\sum_{j=1}^V \beta_{k,j}^{\,\tau_{d,k}}}, \qquad \tau_{d,k} = \exp(\lambda_{d,k}).
```

   Higher $`\lambda_{d,k}`$ concentrates probability mass onto core topic terms (strictly lower within-topic Shannon entropy $`H_{d,k}`$ — focused, specialized vocabulary); lower $`\lambda_{d,k}`$ flattens probabilities toward peripheral terms (higher $`H_{d,k}`$ — broader, general vocabulary).

2. **Layer 2 — Between-Topic Dispersion ($`\omega_d`$)**:
   Each document carries a latent heteroscedastic log-scale parameter $`\omega_d \sim \mathcal{N}(\mathbf{s}_d^\top \boldsymbol{\psi},\, \sigma^2_\omega)`$ scaling the covariance of its logistic-normal topic coordinates:

```math
\boldsymbol{\eta}_d \mid \omega_d \sim \mathcal{N}_{K-1}\!\left(\mathbf{x}_d^\top \boldsymbol{\Gamma},\; e^{2\omega_d}\boldsymbol{\Sigma}\right),
```

   governing how widely document topic allocations vary around their covariate-conditional baseline alongside document-level topic entropy $`H(\boldsymbol{\theta}_d)`$ and effective topic count $`\exp(H(\boldsymbol{\theta}_d))`$.

## Key Features

- **Document-Level Variational Inference**: Even without `granularity` or `dispersion` covariates, `ESTM` infers document-topic granularity $`\hat{\lambda}_{d,k}`$ and dispersion $`\hat{\omega}_d`$ directly from text, and projects unseen documents onto the fitted topic space via `predict(fit, newdata, use_covariates = FALSE)`.
- **Identifiable and Backward-Compatible with Baseline STM**: Active-document weighted anchoring fixes multiplicative scale invariance; disabling both added layers (`granularity_mode = "none"` and `dispersion_mode = "none"`) returns directly to the baseline logistic-normal structural topic model.
- **Fast Native C++17 Engine with Zero External C++ Dependencies**: Uses only R's native `.Call()` interface, BLAS/LAPACK, OpenMP, and $`O(1)`$ piecewise cubic Hermite partition lookup tables — compiles cleanly on Windows, macOS, and Linux without requiring `Rcpp` or `RcppArmadillo`.
- **Configurable Initialization & Model-Selection Diagnostics**: Supports `init = c("spectral", "kmeans", "random", "custom")` (default `"spectral"`) and `search_k()` reporting held-out log-likelihood, semantic coherence, FREX exclusivity, multinomial residual deviance, and Granularity SNR.
- **Uncertainty-Propagated Statistical Inference**: Combines variational posterior propagation with Gaussian, Quasibinomial (fractional logit AME), and Gamma GLMs as well as penalized REML GAMs (`mgcv`), optional `HC1` and `CR1` cluster-robust sandwich covariance, BH-FDR correction, joint `wald_test()`, composite `estimate_doc_entropy()`, cluster-preserving permutation tests (`test_group_entropy()`), qualitative exemplars (`find_exemplars()`), ESTM effect planes (`plot_dual_effects()`), and `tidy_*()` extractors for `ggplot2`.

## Installation

```r
# Install directly from GitHub
# install.packages("remotes")
remotes::install_github("Bshps/ESTM")

# Or install from a local source tarball
install.packages("ESTM_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Quick Start

```r
library(ESTM)

# 1. Simulate a synthetic corpus (or pass a Matrix::dgCMatrix / quanteda dfm)
sim <- simulate_estm(D = 300, V = 160, K = 4, seed = 2026)

# 2. Evaluate candidate K with held-out log-likelihood, coherence, exclusivity & Granularity SNR
sk <- search_k(sim$dtm, K = c(2, 4, 6), seed = 2026)
plot(sk)

# 3. Fit ESTM with structured formula presets (init = "spectral" default)
f_grp <- estm_formula("group", var = "treatment", controls = "x_cont")
fit <- estm(
  sim$dtm, K = 4,
  prevalence  = f_grp,
  granularity = f_grp,
  dispersion  = ~ treatment,
  data = sim$meta,
  init = "spectral",
  seed = 2026
)
summary(fit)

# 4. Estimate effects across all layers & plot the ESTM Effect Plane
all_ef <- estimate_all_effects(fit, f_grp, sim$meta, seed = 1)
plot_dual_effects(all_ef, term = "treatment")

# 5. Inspect 2x2 Discourse Typology, Word-Shift Profile, and Qualitative Exemplars
plot(fit, type = "typology")
plot(fit, type = "word_shift", topics = 1)
ex <- find_exemplars(fit, topic = 1, n = 3)

# 6. Out-of-sample variational projection onto the fitted topic space
pred_new <- predict(fit, sim$dtm[1:30, ], use_covariates = FALSE)
```

## License, Open-Source Attribution, and References

Released under the **MIT License** (`LICENSE` / `LICENSE.md`). All C++17 and R source code in `ESTM` is an independent clean-room implementation; no source code is copied from `stm` or other topic-modeling packages. `ESTM` gratefully acknowledges the methodological, statistical, and open-source software foundations established by `stm` (Roberts et al., 2019), `quanteda` (Benoit et al., 2018), `mgcv` (Wood, 2011, 2017), and `Matrix` (Bates et al., 2024).

### References

- Aitchison, J. (1982). The statistical analysis of compositional data. *Journal of the Royal Statistical Society: Series B (Methodological)*, *44*(2), 139–160. https://doi.org/10.1111/j.2517-6161.1982.tb01195.x
- Arora, S., Ge, R., Halpern, Y., Mimno, D., Moitra, A., Sontag, D., Wu, Y., & Zhu, M. (2013). A practical algorithm for topic modeling with provable guarantees. In *Proceedings of the 30th International Conference on Machine Learning (PMLR)* (Vol. 28, pp. 280–288). https://proceedings.mlr.press/v28/arora13.html
- Bates, D., Maechler, M., & Jagan, M. (2024). *Matrix: Sparse and dense matrix classes and methods* (R package version 1.7-0) [Computer software]. Comprehensive R Archive Network. https://CRAN.R-project.org/package=Matrix
- Benoit, K., Watanabe, K., Wang, H., Nulty, P., Obeng, A., Müller, S., & Matsuo, A. (2018). quanteda: An R package for the quantitative analysis of textual data. *Journal of Open Source Software*, *3*(30), 774. https://doi.org/10.21105/joss.00774
- Bischof, J. M., & Airoldi, E. M. (2012). Summarizing topical content with word frequency and exclusivity. In *Proceedings of the 29th International Conference on Machine Learning* (pp. 201–208). https://doi.org/10.48550/arXiv.1206.4631
- Blei, D. M., & Lafferty, J. D. (2007). A correlated topic model of *Science*. *The Annals of Applied Statistics*, *1*(1), 17–35. https://doi.org/10.1214/07-AOAS114
- Cameron, A. C., & Miller, D. L. (2015). A practitioner's guide to cluster-robust inference. *Journal of Human Resources*, *50*(2), 317–372. https://doi.org/10.3368/jhr.50.2.317
- Mimno, D., Wallach, H. M., Talley, E., Leenders, M., & McCallum, A. (2011). Optimizing semantic coherence in topic models. In *Proceedings of the 2011 Conference on Empirical Methods in Natural Language Processing* (pp. 262–272). Association for Computational Linguistics. https://aclanthology.org/D11-1024/
- Phipson, B., & Smyth, G. K. (2010). Permutation *P*-values should never be zero: Calculating exact *P*-values when permutations are randomly drawn. *Statistical Applications in Genetics and Molecular Biology*, *9*(1), Article 39. https://doi.org/10.2202/1544-6115.1585
- Roberts, M. E., Stewart, B. M., & Airoldi, E. M. (2016). A model of text for experimentation in the social sciences. *Journal of the American Statistical Association*, *111*(515), 988–1003. https://doi.org/10.1080/01621459.2016.1141684
- Roberts, M. E., Stewart, B. M., & Tingley, D. (2016). Navigating the local modes of big data: The case of topic models. In R. M. Alvarez (Ed.), *Computational social science: Discovery and prediction* (pp. 51–97). Cambridge University Press. https://doi.org/10.1017/CBO9781316257340.004
- Roberts, M. E., Stewart, B. M., & Tingley, D. (2019). stm: An R package for structural topic models. *Journal of Statistical Software*, *91*(2), 1–40. https://doi.org/10.18637/jss.v091.i02
- Roberts, M. E., Stewart, B. M., Tingley, D., Lucas, C., Leder-Luis, J., Gadarian, S. K., Albertson, B., & Rand, D. G. (2014). Structural topic models for open-ended survey responses. *American Journal of Political Science*, *58*(4), 1064–1082. https://doi.org/10.1111/ajps.12103
- Taddy, M. (2012). On estimation and selection for topic models. In *Proceedings of the 15th International Conference on Artificial Intelligence and Statistics (PMLR)* (Vol. 22, pp. 1184–1193). https://proceedings.mlr.press/v22/taddy12.html
- Treier, S., & Jackman, S. (2008). Democracy as a latent variable. *American Journal of Political Science*, *52*(1), 201–217. https://doi.org/10.1111/j.1540-5907.2007.00308.x
- Wallach, H. M., Murray, I., Salakhutdinov, R., & Mimno, D. (2009). Evaluation methods for topic models. In *Proceedings of the 26th International Conference on Machine Learning* (pp. 1105–1112). Association for Computing Machinery. https://doi.org/10.1145/1553374.1553515
- Wang, C., & Blei, D. M. (2013). Variational inference in nonconjugate models. *Journal of Machine Learning Research*, *14*, 1005–1031. https://www.jmlr.org/papers/volume14/wang13a/wang13a.pdf
- Wood, S. N. (2011). Fast stable restricted maximum likelihood and marginal likelihood estimation of semiparametric generalized linear models. *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, *73*(1), 3–36. https://doi.org/10.1111/j.1467-9868.2010.00749.x
- Wood, S. N. (2017). *Generalized additive models: An introduction with R* (2nd ed.). Chapman and Hall/CRC. https://doi.org/10.1201/9781315370279

**Development Note & Disclaimer**: Gemini 4 Neon was used as an assistive tool for code review, debugging, and C++17 compilation checks. `ESTM` is provided as open-source research software under the MIT License on an "as-is" basis without warranty of any kind; it remains under active development, and users should independently validate inputs, diagnostics, and outputs and evaluate any potential downstream consequences before relying on the software.
