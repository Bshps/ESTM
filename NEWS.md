# ESTM 0.1.0

* Initial release of the clean-room Entropy Structural Topic Model (`ESTM`) package.
* Implemented native C++17 Laplace-variational EM engine with OpenMP parallelism and 1D cubic Hermite partition-function lookup tables (zero external C++ package dependencies).
* Added Layer 1 (within-topic document-level granularity via latent inverse-temperature exponential tilting with active-document weighted anchoring) and Layer 2 (between-topic document dispersion via heteroscedastic covariance scaling).
* Added configurable initialization options (`init = "spectral"`, `"kmeans"`, `"random"`, `"custom"`), `search_k()`, and `make_heldout()` for token-level held-out evaluation, residual deviance, and Granularity SNR diagnostics.
* Added variational posterior propagation across Gaussian, Quasibinomial (fractional logit AME), and Gamma GLMs as well as penalized REML GAMs (`mgcv`), `HC1`/`CR1` sandwich variance estimators, BH-FDR correction, joint `wald_test()`, `estimate_doc_entropy()`, and cluster-preserving permutation tests (`test_group_entropy()`).
* Added `estm_formula()`, `estimate_all_effects()`, `contrast_effects()`, `find_exemplars()`, `plot_dual_effects()`, `predict.estm()`, and `tidy_*()` extractors with dual base-R and `ggplot2` plotting support.
