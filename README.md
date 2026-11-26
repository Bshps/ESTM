# ESTM: Entropy Structural Topic Model

**ESTM** is a clean-room R/C++ package implementing the **Entropy Structural Topic Model (ESTM)** via Laplace-variational Expectation-Maximization.

Traditional topic models (such as LDA, CTM, and STM) capture **what** documents talk about (topical prevalence $\theta_{d,k}$), but treat every document's vocabulary usage within a topic as having the same fixed sharpness and treat topic covariance as homoscedastic across documents. **ESTM** extends logistic-normal structural topic modeling with two orthogonal information-entropy layers:

1. **Layer 1 -- Within-Topic Word Granularity ($\lambda_{d,k}$)**:
   Each document $d$ and topic $k$ carries a latent log-granularity variable $\lambda_{d,k} \sim \mathcal{N}(\tilde{Z}_d^\top \gamma_k, \sigma^2_{\lambda,k})$ that exponentially tilts the base topic-word distribution:
   $$\beta_{d,k,v}(\tau_{d,k}) \propto \beta_{k,v}^{\tau_{d,k}}, \qquad \tau_{d,k} = \exp(\lambda_{d,k}).$$
   Higher $\lambda_{d,k}$ sharpens the vocabulary onto core topic terms (lower Shannon word entropy $H_{d,k}$ -- specialized, concentrated discourse); lower $\lambda_{d,k}$ flattens the distribution (higher $H_{d,k}$ -- broad, general discourse).
2. **Layer 2 -- Between-Topic Document Dispersion ($\omega_d$)**:
   Each document carries a latent heteroscedastic scale $\omega_d \sim \mathcal{N}(\tilde{W}_d^\top \delta, \sigma^2_\omega)$ governing the covariance of its topic logits:
   $$\eta_d \mid \omega_d \sim \mathcal{N}\big(X_d \Gamma,\; e^{2\omega_d}\Sigma\big),$$
   capturing whether documents focus tightly on a few dominant topics or diffuse across multiple topics ($H(\theta_d)$ and effective topic count $\exp(H(\theta_d))$).

## Key Advantages

- **Document-Level Variational Inference**: Even without `granularity` or `dispersion` covariates, ESTM infers document-topic granularity $\hat{\lambda}_{d,k}$ and dispersion $\hat{\omega}_d$ directly from text, and projects unseen documents onto the learned topic space via `predict(fit, newdata, use_covariates = FALSE)`.
- **Identifiable and Backward-Compatible with Baseline STM**: Active-document weighted zero-mean reparameterization fixes scale invariance; setting `granularity_mode = "none"` and `dispersion_mode = "none"` returns directly to the baseline logistic-normal structural topic model.
- **Fast Native C++17 Engine with Zero External C++ Dependencies**: Uses only R's native `.Call()` API, BLAS/LAPACK, OpenMP, and $O(1)$ cubic Hermite partition-function lookup tables -- compiles cleanly in seconds on Windows, macOS, Linux, and Google Colab without requiring `Rcpp` or `RcppArmadillo`.
- **Flexible Statistical Inference & Diagnostics**: Includes `search_k()` (with granularity reliability SNR), structured `estm_formula()` presets, Monte Carlo posterior propagation across Gaussian, Quasibinomial (fractional logit), and Gamma GLMs as well as penalized REML GAMs (`mgcv`), optional `HC1` and `CR1` cluster-robust covariance, BH-FDR correction, joint `wald_test()`, composite `estimate_doc_entropy()`, cluster-preserving permutation tests (`test_group_entropy()`), qualitative exemplars (`find_exemplars()`), dual-effect planes (`plot_dual_effects()`), and `tidy_*()` extractors for `ggplot2`.

## Installation

```r
# Install directly from GitHub
# install.packages("remotes")
remotes::install_github("Bshps/ESTM")

# Or from a local source tarball
install.packages("ESTM_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Quick Start

```r
library(ESTM)

# 1. Simulate a synthetic corpus (or pass your own dgCMatrix / quanteda dfm)
sim <- simulate_estm(D = 300, V = 160, K = 4, seed = 2026)

# 2. Select K with held-out likelihood, coherence, exclusivity, deviance & granularity SNR
sk <- search_k(sim$dtm, K = c(2, 4, 6), seed = 2026)
plot(sk)

# 3. Fit ESTM with structured formula presets
f_grp <- estm_formula("group", var = "treatment", controls = "x_cont")
fit <- estm(
  sim$dtm, K = 4,
  prevalence  = f_grp,
  granularity = f_grp,
  dispersion  = ~ treatment,
  data = sim$meta,
  seed = 2026
)
summary(fit)

# 4. Estimate effects across all layers & plot the ESTM Effect Plane
all_ef <- estimate_all_effects(fit, f_grp, sim$meta, seed = 1)
plot_dual_effects(all_ef, term = "treatment")

# 5. Inspect 2x2 Discourse Typology, Word-Shift Zoom, and Qualitative Exemplars
plot(fit, type = "typology")
plot(fit, type = "word_shift", topics = 1)
ex <- find_exemplars(fit, topic = 1, n = 3)

# 6. Out-of-sample variational projection onto the fitted topic space
pred_new <- predict(fit, sim$dtm[1:30, ], use_covariates = FALSE)
```

## License, Open-Source Attribution & Acknowledgments

Released under the **MIT License** (`LICENSE`). All C++17 and R source code in `ESTM` is an independent clean-room implementation; no source code is copied from `stm` or other topic-modeling packages. `ESTM` gratefully acknowledges the methodological, statistical, and open-source software foundations on which it builds—especially the `stm` package and workflow conventions (Roberts, Stewart, & Tingley, 2019), `quanteda` DFM interoperability (Benoit et al., 2018), penalized GAM estimation via `mgcv` (Wood, 2011, 2017), and sparse matrix infrastructure in `Matrix` (Bates, Maechler, & Jagan, 2024):

- Aitchison, J. (1982). *The statistical analysis of compositional data*. JRSS-B, 44(2), 139--160.
- Blei, D. M., & Lafferty, J. D. (2007). *A correlated topic model of Science*. Annals of Applied Statistics, 1(1), 17--35.
- Treier, S., & Jackman, S. (2008). *Democracy as a latent variable*. AJPS, 52(1), 201--217.
- Wallach, H. M., Murray, I., Salakhutdinov, R., & Mimno, D. (2009). *Evaluation methods for topic models*. ICML 2009.
- Phipson, B., & Smyth, G. K. (2010). *Permutation P-values should never be zero*. SAGMB, 9(1), Article 39.
- Mimno, D., Wallach, H. M., Talley, E., Leenders, M., & McCallum, A. (2011). *Optimizing semantic coherence in topic models*. EMNLP 2011.
- Wood, S. N. (2011). *Fast stable restricted maximum likelihood and marginal likelihood estimation of semiparametric generalized linear models*. JRSS-B, 73(1), 3--36.
- Bischof, J. M., & Airoldi, E. M. (2012). *Summarizing topical content with word frequency and exclusivity*. ICML 2012.
- Taddy, M. (2012). *On estimation and selection for topic models*. AISTATS 2012.
- Arora, S., Ge, R., Halpern, Y., Mimno, D., Moitra, A., Sontag, D., Wu, Y., & Zhu, M. (2013). *A practical algorithm for topic modeling with provable guarantees*. ICML 2013.
- Wang, C., & Blei, D. M. (2013). *Variational inference in nonconjugate models*. JMLR, 14, 1005--1031.
- Roberts, M. E., Stewart, B. M., Tingley, D., et al. (2014). *Structural topic models for open-ended survey responses*. AJPS, 58(4), 1064--1082.
- Cameron, A. C., & Miller, D. L. (2015). *A practitioner's guide to cluster-robust inference*. Journal of Human Resources, 50(2), 317--372.
- Roberts, M. E., Stewart, B. M., & Airoldi, E. M. (2016). *A model of text for experimentation in the social sciences*. JASA, 111(515), 988--1003.
- Roberts, M. E., Stewart, B. M., & Tingley, D. (2016). *Navigating the local modes of big data: The case of topic models*. Cambridge University Press.
- Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R* (2nd ed.). Chapman and Hall/CRC.
- Benoit, K., et al. (2018). *quanteda: An R package for the quantitative analysis of textual data*. JOSS, 3(30), 774.
- Roberts, M. E., Stewart, B. M., & Tingley, D. (2019). *stm: An R package for structural topic models*. Journal of Statistical Software, 91(2), 1--40.
- Bates, D., Maechler, M., & Jagan, M. (2024). *Matrix: Sparse and Dense Matrix Classes and Methods*. R package version 1.7-0.

**Development Note & Disclaimer**: Gemini 4 Neon was used as an assistive tool for code review, debugging, and C++17 compilation checks. `ESTM` is provided as open-source research software under the MIT License on an "as-is" basis without warranty of any kind; it remains under active development, and users should independently validate inputs, diagnostics, and outputs and evaluate any potential downstream consequences before relying on the software.
