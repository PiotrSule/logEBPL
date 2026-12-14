# LogEBPL: The Log-Exponentiated Bimodal Power Laplace Distribution

[![License: MIT](https://shields.io)](LICENSE)

Official **R package** and **reproducible research repository** accompanying the paper:

> **Sulewski, P., & Stoltmann, D. (2026).** *The Log-Exponentiated Bimodal Power Laplace Distribution: Properties and Applications to Unimodal and Bimodal Economic Data.*

## Overview

The four-parameter **Log-EBPL(m, sigma, a, b)** distribution on `(0, Inf)` unifies:
- **Sharp-peaked unimodal cusps** (`0 < a < 1`), ideal for elementary price relatives clustered around unity;
- **Piecewise log-Laplace behavior** (`a = 1`), admitting closed-form rational and incomplete-beta moments;
- **Genuine twin-peak bimodal densities** (`a > 1`) separated by an anti-modal valley at `x = m`, without component label-switching non-identifiability.

## Installation

Install the development version directly from GitHub using `remotes`:

```r
install.packages("remotes")
remotes::install_github("psulewski/LogEBPL")
```

## Quick Example

```r
library(LogEBPL)

# Simulate 500 observations from a bimodal Log-EBPL distribution
set.seed(42)
x <- rlogEBPL(500, m = 10, sigma = 0.35, a = 2.0, b = 1.5)

# Compute interior modes and anti-mode
mlogEBPL(m = 10, sigma = 0.35, a = 2.0, b = 1.5)

# Fit parameters via profile multi-start Maximum Likelihood Estimation
fit <- mle_logEBPL(x, B_boot = 500)
print(fit[["par"]])
```

## Package Structure

```text
LogEBPL/
├── .Rbuildignore, DESCRIPTION, LICENSE, NAMESPACE, README.md
├── R/
│   └── logEBPL_core.R
├── man/
│   └── dlogEBPL.Rd, plogEBPL.Rd, qlogEBPL.Rd, rlogEBPL.Rd, mlogEBPL.Rd, elogEBPL.Rd,
│       slogEBPL.Rd, dratio_logEBPL.Rd, pratio_logEBPL.Rd, sratio_logEBPL.Rd,
│       calc_gof_EBPL.Rd, mle_logEBPL.Rd
└── inst/
    ├── scripts/
    │   └── Figure_1.R, Table_1.R, Table_2.R, Table_3.R, Table_4.R, Table_5.R,
    │       Tables_6_9_Figure_2.R, Tables_10_13_Figure_3.R
    └── output/
        └── Figure_1.pdf, Table_1.tex, Table_2.tex, Table_3.tex, Table_4.tex,
            Table_5.tex, Tables_6_9.tex, Figure_2.pdf, Tables_10_13.tex, Figure_3.pdf
```

## Reproducing All Tables and Figures from the Paper

All replication scripts for **Figures 1–3** and **Tables 1–13** (alongside pre-generated reference outputs in `inst/output/`) are bundled inside the installed package under `inst/scripts/`.

After installing `LogEBPL`, locate the replication scripts directory in R via:

```r
scripts_dir <- system.file("scripts", package = "LogEBPL")
list.files(scripts_dir)
```

| Script | Reproduces |
| :--- | :--- |
| `Figure_1.R` | Figure 1 (density gallery across parameter regimes) |
| `Table_1.R` – `Table_4.R` | Tables 1–4 (quantiles, series convergence, moments, price ratios) |
| `Table_5.R` | Table 5 (Monte Carlo bias and RMSE of MLE) |
| `Tables_6_9_Figure_2.R` | Tables 6–9 & Figure 2 (Case I: 4 unimodal scanner datasets) |
| `Tables_10_13_Figure_3.R` | Tables 10–13 & Figure 3 (Case II: 4 bimodal economic & financial datasets) |

## Authors

- **Piotr Sulewski** — Institute of Exact and Technical Sciences, Pomeranian University in Słupsk, Poland ([ORCID: 0000-0002-0788-6567](https://orcid.org))
- **Damian Stoltmann** — Institute of Exact and Technical Sciences, Pomeranian University in Słupsk, Poland ([ORCID: 0000-0001-7053-2684](https://orcid.org))
