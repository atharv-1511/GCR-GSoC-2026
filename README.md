# Generalized Changepoint Regression - GSoC 2026

## Project Overview

This repository contains my work for the Google Summer of Code 2026 project "Generalized Changepoint Regression" under the R Project for Statistical Computing.

**Mentors:**
- Rebecca Killick (Lancaster University) - Author of changepoint, EnvCpt packages
- Colin Gallagher (Clemson University) - Author of weightedPortTest package

**Contributor:** Atharv Raskar

---

## Table of Contents

1. [Project Understanding](#project-understanding)
2. [Repository Structure](#repository-structure)
3. [Completed Tests](#completed-tests)
4. [Technical Approach](#technical-approach)
5. [Research and Background](#research-and-background)
6. [Installation and Usage](#installation-and-usage)

---

## Project Understanding

### The Problem

Current changepoint regression packages have a fundamental limitation: when a changepoint occurs, ALL regression coefficients must change together. This is unrealistic for many real-world scenarios.

**Example:** Consider modeling retail sales with seasonality and marketing effects:
- Seasonality stays constant (Christmas always boosts sales)
- Marketing effectiveness changes (new campaign strategy in July)

Current packages cannot model this because they force both effects to change at every changepoint.

### The Innovation

This project implements a framework where users can specify:
- **Fixed covariates**: Effects that remain constant throughout the time series
- **Changing covariates**: Effects that can change at each changepoint

This allows practitioners to encode domain knowledge about which relationships are stable versus dynamic.

### Mathematical Framework

For a time series with K changepoints at positions t1, t2, ..., tK:

```
Y_t = X_fixed * beta_fixed + X_changing * beta_k + epsilon_t
```

Where:
- `beta_fixed` is estimated using ALL data (constant across segments)
- `beta_k` varies by segment k (changes at each changepoint)

---

## Repository Structure

```
GCR-GSoC-2026/
│
├── README.md                    # This file
├── project_explainer.html       # Visual explanation of the project
│
├── easy_test.R                  # Easy Test: AR changepoint detection
├── easy_test_results.rds        # Results from Easy Test
├── easy_test_plots.pdf          # Visualizations from Easy Test
│
├── EnvCpt/                      # Medium Test: Forked EnvCpt with new tests
│   └── tests/testthat/
│       └── test-cptreg.R        # 118 comprehensive tests (PR #17)
│
├── arcpt/                       # Hard Test: Complete R package
│   ├── R/                       # Package source code (4 files)
│   │   ├── ar_cpt.R             # AR changepoint detection
│   │   ├── methods.R            # S3 methods for arcpt
│   │   ├── mixed_effects_cpt.R  # Mixed effects changepoints
│   │   └── nonparametric_cpt.R  # Spline-based changepoints
│   ├── tests/                   # 97 comprehensive tests
│   ├── man/                     # Documentation
│   └── .github/workflows/       # CI/CD configuration
│
├── docs/                        # Documentation
│   ├── mathematical_foundations.md
│   ├── algorithm_comparison.md
│   └── implementation_notes.md
│
├── research/                    # Research materials
│   ├── papers/                  # Key papers summaries
│   └── notes/                   # Technical notes
│
├── demos/                       # Demonstration scripts
│   ├── demo_ar_changepoints.R
│   ├── demo_regression_changepoints.R
│   └── demo_fixed_vs_changing.R
│
└── data/                        # Example datasets
    └── simulated_examples.R
```

---

## Completed Tests

### Easy Test

**Task:** Use non-exported functions from EnvCpt to detect AR(1) and AR(2) changepoints.

**Completed:** `easy_test.R`

Key accomplishments:
- Created synthetic AR(1) and AR(2) data with known changepoints
- Used `EnvCpt:::cpt.reg()` directly (NOT the main `envcpt()` function)
- Constructed design matrices manually for AR regression
- Generated visualizations comparing true versus detected changepoints
- Estimated per-segment AR coefficients

Results:
- AR(1): Detected changepoints at t=96 and t=201 (true: 100, 200)
- Demonstrated understanding of internal EnvCpt mechanics

### Medium Test

**Task:** Fork EnvCpt and write new tests to increase code coverage.

**Completed:** Pull Request #17 to rkillick/EnvCpt

Link: https://github.com/rkillick/EnvCpt/pull/17

Key accomplishments:
- Added `test-cptreg.R` with **118 comprehensive tests**
- Covered previously untested functions: `cpt.reg()`, `check_data()`, `ChangepointRegression()`
- Tested `CptReg_AMOC_Normal()`, `CptReg_PELT_Normal()` internal functions
- Full coverage of `BIC.envcpt()`, `AICweights()`, `plot.envcpt()`
- Found and documented a typo in source code ("penelty" vs "penalty")

Coverage areas:
- Input validation (25+ tests)
- AR(1), AR(2), and Trend model testing (15+ tests)
- Penalty variations: MBIC, BIC, SIC, AIC, Hannan-Quinn, Manual (12+ tests)
- Shape parameter tests (estimated vs fixed variance) (8+ tests)
- Internal function coverage (20+ tests)
- envcpt integration tests (15+ tests)
- Numerical stability and data size robustness (20+ tests)

### Hard Test

**Task:** Create an R package with AR changepoint functions, tests, and CI/CD.

**Completed:** arcpt package (v0.2.0)

Repository: https://github.com/atharv-1511/arcpt

Key accomplishments:
- Created `ar_cpt()` function for AR(1)/AR(2) changepoint detection
- Created `me_cpt()` function for mixed effects changepoint detection
- Created `np_cpt()` function for non-parametric (spline) changepoint regression
- Supports optional trend components
- Implements PELT and AMOC methods
- Multiple penalty options (MBIC, BIC, SIC, AIC, Hannan-Quinn, Manual)
- Comprehensive input validation with informative error messages
- Full S3 methods for all model types
- **97 comprehensive tests** with testthat
- GitHub Actions for R-CMD-check across multiple platforms
- Code coverage integration with codecov

**Advanced Features (Stretch Goals Implemented):**

1. **Mixed Effects Changepoint Detection (`me_cpt`):**
   - Hierarchical/grouped data support
   - Random intercepts that stay constant
   - Fixed effects that change at changepoints
   - lme4-style formula syntax: `y ~ x + (1|group)`

2. **Non-parametric Changepoint Detection (`np_cpt`):**
   - B-spline and natural spline support
   - Flexible smooth relationships per segment
   - Prediction for new data points
   - Multiple visualization options

Test coverage includes:
- AR model tests (52 tests)
- Mixed effects tests (22 tests)
- Non-parametric tests (23 tests)

---

## Technical Approach

### Algorithms Implemented

1. **PELT (Pruned Exact Linear Time)**
   - Optimal changepoint detection in O(n) expected time
   - Uses dynamic programming with pruning
   - Best for multiple changepoints

2. **AMOC (At Most One Change)**
   - Single changepoint detection
   - Faster for simple cases
   - Good for initial exploration

3. **Binary Segmentation**
   - Recursive approximate method
   - O(n log n) complexity
   - Good interpretability

### Penalty Functions

| Penalty | Formula | Use Case |
|---------|---------|----------|
| MBIC | Modified BIC with segment adjustment | Conservative, fewer false positives |
| BIC/SIC | log(n) per parameter | Standard choice |
| AIC | 2 per parameter | More changepoints, risk of overfitting |
| Manual | User-specified | Domain-specific tuning |

### Design Matrix Construction

For AR(p) models, the design matrix is constructed as:

**AR(1):**
```
[y_2, y_3, ..., y_n] ~ [1, y_1, y_2, ..., y_{n-1}]
Response             ~  Intercept + Lag1
```

**AR(2):**
```
[y_3, ..., y_n] ~ [1, y_2, ..., y_{n-1}, y_1, ..., y_{n-2}]
Response        ~  Intercept + Lag1 + Lag2
```

**With Trend:**
```
[y_t] ~ [1, t, y_{t-1}, ...]
Response ~ Intercept + Time + Lags
```

---

## Research and Background

### Key Papers

1. **Killick, R., Fearnhead, P., & Eckley, I. A. (2012)**
   "Optimal detection of changepoints with a linear computational cost"
   Journal of the American Statistical Association
   - Introduces PELT algorithm
   - Foundation for efficient changepoint detection

2. **Bai, J., & Perron, P. (1998)**
   "Estimating and testing linear models with multiple structural changes"
   Econometrica
   - Classical structural change framework
   - Multiple break points in regression

3. **Gallagher, C., Lund, R., & Robbins, M. (2012)**
   "Changepoint detection in climate time series with long-term trends"
   Journal of Climate
   - Environmental applications
   - Trend plus changepoint models

### Related R Packages

| Package | Approach | Limitation |
|---------|----------|------------|
| strucchange | Classical structural change | All coefficients change together |
| fastcpd | Gradient descent PELT | All coefficients change together |
| mcp | Bayesian | All coefficients change together |
| changepoint | PELT/BinSeg | Mean/variance only, no regression |
| EnvCpt | Environmental models | Pre-defined model types |

### Gap This Project Fills

None of the existing packages allow:
- Some coefficients to remain fixed while others change
- User-specified fixed versus changing covariates
- Flexible regression formulas with partial changepoints

---

## Installation and Usage

### Prerequisites

```r
install.packages(c("changepoint", "EnvCpt", "testthat", "devtools"))
```

### Install arcpt Package

```r
devtools::install_github("atharv-1511/arcpt")
```

### Quick Start

```r
library(arcpt)

# Generate sample data with AR(1) changepoint
set.seed(42)
x1 <- arima.sim(model = list(ar = 0.3), n = 100)
x2 <- arima.sim(model = list(ar = 0.9), n = 100)
data <- c(x1, x2)

# Detect changepoints
result <- ar_cpt(data, order = 1, method = "PELT")

# View results
print(result)
summary(result)
plot(result)

# Extract information
cpts.arcpt(result)    # Changepoint locations
ncpts.arcpt(result)   # Number of changepoints
coef(result)          # Coefficients per segment
```

### Run Easy Test

```r
source("easy_test.R")
```

---

## Next Steps for GSoC Project

If selected, the project will involve:

1. **Phase 1: Core Algorithm**
   - Generalize prototype code from mentors
   - Implement fixed + changing covariate framework
   - Support arbitrary regression formulas

2. **Phase 2: User Interface**
   - Design intuitive function interface
   - Implement formula parsing (similar to lm syntax)
   - Create clear error messages

3. **Phase 3: S3 Methods**
   - print, summary, plot methods
   - coef, fitted, predict, residuals
   - Model comparison tools

4. **Phase 4: Package Development**
   - Comprehensive documentation
   - Vignettes with examples
   - Unit tests for all functions

5. **Phase 5: CRAN Submission**
   - Pass R CMD check
   - Address reviewer feedback
   - Publish to CRAN

---

## Contact

**Contributor:** Atharv Raskar
- GitHub: [@atharv-1511](https://github.com/atharv-1511)

**Mentors:**
- Rebecca Killick: r.killick@lancaster.ac.uk
- Colin Gallagher: cgallag@clemson.edu

---

## License

This project is licensed under GPL-3, consistent with the R ecosystem and dependent packages.
