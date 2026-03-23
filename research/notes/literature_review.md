# Literature Review: Changepoint Detection in Regression

## 1. Foundational Papers

### 1.1 Bai and Perron (1998, 2003)
**"Estimating and Testing Linear Models with Multiple Structural Changes"**

Key contributions:
- Established theoretical framework for multiple structural breaks in linear regression
- Proved consistency of break point estimators
- Developed tests for number of breaks (sequential, double-maximum)
- Showed asymptotic distributions under various conditions

Methodology:
- Uses least squares estimation within segments
- Dynamic programming for optimal break point estimation
- Information criteria for selecting number of breaks

Limitations addressed by our project:
- All coefficients change at each break
- No mechanism for partial structural change

### 1.2 Killick, Fearnhead, and Eckley (2012)
**"Optimal Detection of Changepoints with a Linear Computational Cost"**

Key contributions:
- Introduced PELT algorithm
- Proved O(n) expected complexity under certain conditions
- Unified framework for various cost functions

Technical details:
- Pruning condition based on cost function properties
- Works for mean, variance, regression
- Optimal solution guaranteed

Implementation notes:
- Available in R package "changepoint"
- Forms the basis for EnvCpt's regression changepoints

### 1.3 Fryzlewicz (2014)
**"Wild Binary Segmentation for Multiple Change-point Detection"**

Key contributions:
- Improved binary segmentation with random intervals
- Better theoretical properties than standard BinSeg
- More robust to weak signals

When to use:
- Many changepoints expected
- Signals with varying strengths
- When BinSeg fails

---

## 2. Regression Changepoints

### 2.1 Zeileis et al. (2002)
**"strucchange: An R Package for Testing for Structural Change"**

Package capabilities:
- CUSUM and MOSUM tests
- Dating structural changes
- Monitoring for changes

User interface:
```r
breakpoints(formula, h = 0.15, breaks = 5)
```

Limitation relevant to us:
- Formula applies globally, no fixed/changing distinction

### 2.2 Zhang and Siegmund (2012)
**"Modified Bayes Information Criterion for Regression Changepoints"**

Key contributions:
- MBIC penalty for changepoint problems
- Better calibration than standard BIC
- Accounts for changepoint-specific issues

Formula:
```
MBIC = -2 * logL + k * log(n) + sum(log(segment_lengths))
```

The segment length term adjusts for the multiple testing nature of changepoint detection.

---

## 3. AR Changepoints

### 3.1 Davis et al. (1995)
**"The Piecewise Constant Autoregressive Model"**

Key contributions:
- Formal treatment of AR changepoints
- Maximum likelihood estimation
- Asymptotic theory for AR order selection

Model:
```
y_t = sum(phi_i * y_{t-i}) + epsilon_t
```
where phi_i can change at breakpoints.

### 3.2 Killick and Eckley (2014)
**"changepoint: An R Package for Changepoint Analysis"**

Practical implementation:
- cpt.mean, cpt.var, cpt.meanvar
- PELT, BinSeg, SegNeigh algorithms
- Various penalties

Connection to our work:
- Foundation for EnvCpt
- AR changepoints via regression formulation

---

## 4. Partial Structural Change

### 4.1 Bai et al. (1998)
**"Testing for and Dating Partial Structural Change"**

Key idea:
- Some coefficients change while others remain constant
- Two-step estimation procedure

Stage 1: Assume all coefficients change, estimate break dates
Stage 2: Constrain some coefficients to be constant, re-estimate

Limitation:
- Requires knowing which coefficients are fixed beforehand

### 4.2 Recent Developments

**Qu and Perron (2007)**
- Testing for partial structural instability
- Score-type tests for subset of coefficients

**Chen and Gupta (2012)**
- Book: "Parametric Statistical Change Point Analysis"
- Comprehensive treatment of theory

---

## 5. Bayesian Approaches

### 5.1 Chib (1998)
**"Estimation and Comparison of Multiple Change-point Models"**

Key contributions:
- MCMC methods for changepoint models
- Model comparison via marginal likelihood
- Reversible jump MCMC for variable number of changepoints

### 5.2 Adams and MacKay (2007)
**"Bayesian Online Changepoint Detection"**

Key contributions:
- Online algorithm for streaming data
- Maintains distribution over run length
- Conjugate prior framework for efficiency

Use cases:
- Real-time monitoring
- Anomaly detection

### 5.3 mcp Package (Lindelov, 2020)

R package for Bayesian changepoint analysis:
- Uses JAGS for MCMC
- Flexible model specification
- Uncertainty quantification for changepoints

Interface:
```r
mcp(list(
  y ~ 1 + x,           # Segment 1
  ~ 0 + x              # Segment 2 (different slope)
), data = df)
```

---

## 6. Related Statistical Methods

### 6.1 Fused Lasso
**Tibshirani et al. (2005)**

Penalized regression with fusion penalty:
```
minimize: ||y - X*beta||^2 + lambda_1 * ||beta||_1 + lambda_2 * sum|beta_t - beta_{t-1}|
```

Connection to changepoints:
- Encourages piecewise constant coefficients
- Automatic changepoint detection via sparsity

### 6.2 Group Lasso
**Yuan and Lin (2006)**

Groups of coefficients selected together:
```
minimize: ||y - X*beta||^2 + lambda * sum ||beta_g||_2
```

Application to our problem:
- Group changing coefficients by segment
- Select active segments

---

## 7. Computational Advances

### 7.1 Maidstone et al. (2017)
**"On Optimal Multiple Changepoint Algorithms for Large Data"**

Key contributions:
- Comparison of algorithms at scale
- Recommendations based on data characteristics
- Parallelization strategies

Findings:
- PELT best for small to moderate number of changepoints
- Wild Binary Segmentation robust but slower
- Segment Neighborhood only for small K

### 7.2 Fearnhead and Rigaill (2019)
**"Changepoint Detection in the Presence of Outliers"**

Key contributions:
- Robust cost functions
- Detection despite contamination
- Theoretical guarantees

Relevance:
- Real data often has outliers
- Methods should be robust

---

## 8. Applications

### 8.1 Climate Science
- Detecting shifts in temperature trends
- Separating climate change from natural variability
- EnvCpt designed for these applications

### 8.2 Finance
- Regime changes in market volatility
- Structural breaks in return processes
- Risk management applications

### 8.3 Genomics
- Copy number variation detection
- ChIP-seq peak detection
- DNA segmentation

### 8.4 Signal Processing
- Speech segmentation
- EEG analysis
- Sensor data processing

---

## 9. Gaps This Project Addresses

From the literature review, the following gaps are identified:

1. **Partial changepoints in user-friendly form**
   - Bai (1998) addressed theory but not practical software
   - No R package allows easy specification of fixed vs changing

2. **Flexible formula interface**
   - strucchange uses standard formulas but all change together
   - Need syntax for specifying which terms change

3. **Integration with existing ecosystem**
   - Should work with changepoint/EnvCpt
   - Familiar S3 methods for R users

4. **Computational efficiency**
   - PELT-based for large datasets
   - Not sacrificing speed for flexibility

---

## 10. Key References

1. Bai, J., & Perron, P. (1998). Estimating and testing linear models with multiple structural changes. Econometrica, 66(1), 47-78.

2. Killick, R., Fearnhead, P., & Eckley, I. A. (2012). Optimal detection of changepoints with a linear computational cost. JASA, 107(500), 1590-1598.

3. Fryzlewicz, P. (2014). Wild binary segmentation for multiple change-point detection. Annals of Statistics, 42(6), 2243-2281.

4. Zeileis, A., Leisch, F., Hornik, K., & Kleiber, C. (2002). strucchange: An R package for testing for structural change in linear regression models. Journal of Statistical Software, 7(2), 1-38.

5. Chen, J., & Gupta, A. K. (2012). Parametric statistical change point analysis. Springer.

6. Adams, R. P., & MacKay, D. J. (2007). Bayesian online changepoint detection. arXiv:0710.3742.

7. Haynes, K., Eckley, I. A., & Fearnhead, P. (2017). Computationally efficient changepoint detection for a range of penalties. JCGS, 26(1), 134-143.

8. Maidstone, R., Hocking, T., Rigaill, G., & Fearnhead, P. (2017). On optimal multiple changepoint algorithms for large data. Statistics and Computing, 27(2), 519-533.
