# Replication Materials for ESTM

This directory contains the R scripts used to reproduce the Monte Carlo simulation benchmarks (Section 5) and the empirical illustration on the public 20 Newsgroups (`sci.*`) benchmark (Section 6) reported in *The Entropy Structural Topic Model: Joint Generative Modeling and Statistical Inference for Within-Topic Granularity and Between-Topic Dispersion*.

## Prerequisites

Install the `ESTM` package from this repository:

```r
remotes::install_github("Bshps/ESTM")
```

## 1. Monte Carlo Simulation Benchmarks

Run from the repository root:

```r
source("replication/01_simulations.R")
```

Outputs are written to `replication/results/` and `replication/figures/`.

## 2. Empirical Illustration (20 Newsgroups `sci.*`)

Download and extract the public `20news-bydate.tar.gz` archive (Lang, 1995; originally distributed via the 20 Newsgroups benchmark) so that `20news-bydate-train/` and `20news-bydate-test/` reside in a local directory (default: `data/20news-bydate/`, or set the environment variable `NEWS20_DIR`), then run:

```r
Sys.setenv(NEWS20_DIR = "path/to/20news-bydate")
source("replication/02_empirical_20news.R")
```
