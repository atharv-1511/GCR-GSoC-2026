# Key Paper Summaries for Generalized Changepoint Regression

## Paper 1: Killick et al. (2012) - PELT Algorithm

**Title:** Optimal Detection of Changepoints with a Linear Computational Cost

**Citation:** Killick, R., Fearnhead, P., & Eckley, I. A. (2012). Journal of the American Statistical Association, 107(500), 1590-1598.

### Summary

This paper introduces PELT (Pruned Exact Linear Time), an algorithm for detecting multiple changepoints that is both exact (finds the optimal solution) and efficient (O(n) expected time complexity).

### Key Ideas

1. **Dynamic Programming Foundation**
   The optimal segmentation can be found via dynamic programming:
   ```
   F(t) = min over tau { F(tau) + C(y_{tau+1:t}) + penalty }
   ```
   where F(t) is the optimal cost for segmenting y_1, ..., y_t.

2. **Pruning Rule**
   The key innovation is a pruning rule that eliminates candidate changepoints that can never be optimal:
   - If F(tau) + C(y_{tau+1:t}) > F(t), then tau can be pruned
   - Under certain conditions on C, this leads to O(n) expected complexity

3. **Conditions for Linear Time**
   - Cost function must satisfy: there exists K such that for all s < t < T:
     C(y_{s+1:T}) + K >= C(y_{s+1:t}) + C(y_{t+1:T})
   - This holds for common cost functions (normal mean, regression)

### Relevance to Our Project

- PELT is the core algorithm used in changepoint and EnvCpt packages
- We will use PELT for the regression changepoint detection
- The pruning concept may need modification for fixed + changing covariates
- Computational efficiency is crucial for practical use

### Implementation Notes

The paper provides pseudocode that is implemented in the changepoint package. Key considerations:
- Memory management for the candidate set
- Numerical stability in cost function computation
- Handling edge cases (very short segments)

---

## Paper 2: Bai and Perron (1998) - Structural Change Theory

**Title:** Estimating and Testing Linear Models with Multiple Structural Changes

**Citation:** Bai, J., & Perron, P. (1998). Econometrica, 66(1), 47-78.

### Summary

This foundational paper establishes the theoretical framework for detecting and estimating multiple structural changes in linear regression models.

### Key Ideas

1. **Model Formulation**
   ```
   y_t = x_t' * beta_j + epsilon_t   for T_{j-1} < t <= T_j
   ```
   where T_1, ..., T_m are the break dates.

2. **Estimation**
   - Given break dates, OLS within each regime
   - Break dates estimated by minimizing total SSR
   - Global optimization via dynamic programming

3. **Asymptotic Theory**
   - Break date estimates are T-consistent (converge at rate T)
   - Coefficient estimates are root-T consistent within regimes
   - Distribution theory for inference on break dates

4. **Testing**
   - sup F test for existence of breaks
   - Double maximum test for unknown number of breaks
   - Sequential testing procedure for determining number of breaks

### Relevance to Our Project

- Provides theoretical justification for multiple changepoints in regression
- The limitation (all coefficients change) is exactly what we address
- Sequential testing ideas may be useful for model selection

### Limitation to Address

The paper assumes all coefficients change at each break. Section 5 briefly discusses partial structural change but does not provide software implementation. Our project fills this gap.

---

## Paper 3: Fryzlewicz (2014) - Wild Binary Segmentation

**Title:** Wild Binary Segmentation for Multiple Change-point Detection

**Citation:** Fryzlewicz, P. (2014). Annals of Statistics, 42(6), 2243-2281.

### Summary

This paper proposes Wild Binary Segmentation (WBS), an enhancement of standard binary segmentation that draws changepoint candidates from random intervals.

### Key Ideas

1. **Standard Binary Segmentation Problem**
   - Greedy: finds changepoints one at a time
   - May miss changepoints if masked by stronger nearby changes
   - Order of detection matters

2. **WBS Solution**
   - Draw M random intervals [s_m, e_m]
   - For each interval, compute test statistic for changepoint within it
   - Aggregate evidence across intervals
   - Detect changepoint with strongest aggregated evidence
   - Recursively apply

3. **Theoretical Properties**
   - Consistent: detects all true changepoints with probability approaching 1
   - More powerful than standard BinSeg for difficult configurations
   - Computational cost: O(Mn) where M is number of random intervals

### Relevance to Our Project

- Alternative to PELT for challenging signals
- Might be useful when changepoints are close together
- Could be combined with our fixed/changing framework

### When to Prefer WBS

- Many changepoints expected
- Some changepoints have weak signal
- When PELT fails to detect known changepoints

---

## Paper 4: Gallagher et al. (2012) - Climate Changepoints

**Title:** Changepoint Detection in Climate Time Series with Long-term Trends

**Citation:** Gallagher, C., Lund, R., & Robbins, M. (2012). Journal of Climate.

### Summary

Focuses on detecting changepoints in climate data where long-term trends are present, directly relevant to environmental applications of EnvCpt.

### Key Ideas

1. **Trend Plus Change Model**
   ```
   y_t = mu_j + beta_j * t + epsilon_t
   ```
   where both intercept and trend may change.

2. **Challenges**
   - Trends can mask changepoints
   - Changepoints can be confused with trend changes
   - Need for careful model selection

3. **Methodology**
   - Penalized likelihood for model selection
   - MBIC-type penalties
   - Model comparison across trend specifications

### Relevance to Our Project

- Climate is a key application area
- Trend + changepoint models are natural use case
- Our fixed/changing framework could separate trend components:
  - Fixed: long-term climate trend
  - Changing: regional or short-term effects

---

## Paper 5: Chen and Gupta (2012) - Change Point Analysis Book

**Title:** Parametric Statistical Change Point Analysis: With Applications to Genetics, Medicine, and Finance (2nd ed.)

**Citation:** Chen, J., & Gupta, A. K. (2012). Springer.

### Summary

Comprehensive textbook covering parametric changepoint analysis methods.

### Key Topics

1. **Single Changepoint**
   - Likelihood ratio tests
   - Bayesian approaches
   - Exact and asymptotic distributions

2. **Multiple Changepoints**
   - Binary segmentation
   - Information criteria
   - Bayesian methods with prior on number of changes

3. **Regression Context**
   - Structural change in regression
   - Testing procedures
   - Applications

### Relevance to Our Project

- Reference for theoretical foundations
- Testing procedures we may implement
- Application examples for documentation

---

## Paper 6: Adams and MacKay (2007) - Bayesian Online CPD

**Title:** Bayesian Online Changepoint Detection

**Citation:** Adams, R. P., & MacKay, D. J. (2007). arXiv:0710.3742.

### Summary

Presents an online algorithm for changepoint detection using Bayesian inference.

### Key Ideas

1. **Run Length Distribution**
   - r_t is the number of observations since last changepoint
   - Maintain P(r_t | y_{1:t}) over time
   - Update via recursive formula

2. **Prediction**
   - Predictive distribution is mixture over run lengths
   - Weight by posterior run length probability

3. **Online Updates**
   - O(1) update per observation (with truncation)
   - Suitable for streaming data

### Relevance to Our Project

- Future extension: online version of our method
- Useful if real-time monitoring is needed
- Different paradigm but related problem

---

## Paper 7: Maidstone et al. (2017) - Algorithm Comparison

**Title:** On Optimal Multiple Changepoint Algorithms for Large Data

**Citation:** Maidstone, R., Hocking, T., Rigaill, G., & Fearnhead, P. (2017). Statistics and Computing, 27(2), 519-533.

### Summary

Empirical comparison of changepoint algorithms at scale, providing practical guidance.

### Key Findings

1. **Algorithm Performance**
   - PELT: fastest for sparse changepoints
   - Segment Neighborhood: best for known K, small data
   - Wild Binary Seg: robust but slower

2. **Scaling Behavior**
   - PELT scales linearly in practice
   - Memory is the main constraint for very large n
   - Parallelization limited for PELT

3. **Recommendations**
   - Default to PELT with MBIC
   - Use WBS when PELT fails
   - Segment Neighborhood only for small K

### Relevance to Our Project

- Guides algorithm choice in implementation
- PELT should be our primary method
- Benchmark our implementation against these results

---

## Summary Table

| Paper | Year | Key Contribution | Our Use |
|-------|------|------------------|---------|
| Killick et al. | 2012 | PELT algorithm | Core algorithm |
| Bai & Perron | 1998 | Multiple break theory | Theoretical foundation |
| Fryzlewicz | 2014 | Wild Binary Seg | Alternative method |
| Gallagher et al. | 2012 | Climate applications | Motivation, examples |
| Chen & Gupta | 2012 | Comprehensive theory | Reference text |
| Adams & MacKay | 2007 | Online detection | Future extension |
| Maidstone et al. | 2017 | Algorithm comparison | Implementation guidance |
