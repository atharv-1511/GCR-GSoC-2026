# Mathematical Foundations of Changepoint Regression

## 1. Introduction to Changepoints

A changepoint is a point in a sequence where the statistical properties change. In the context of regression, this means the relationship between variables changes at certain points.

### Formal Definition

Given observations y_1, y_2, ..., y_n, we say there is a changepoint at position tau if:

```
E[y_t | X_t] = f_1(X_t)  for t <= tau
E[y_t | X_t] = f_2(X_t)  for t > tau
```

where f_1 and f_2 are different regression functions.

## 2. Classical Changepoint Regression

### Standard Formulation

In classical changepoint regression with K changepoints at positions tau_1 < tau_2 < ... < tau_K:

```
y_t = X_t * beta_k + epsilon_t    for tau_{k-1} < t <= tau_k
```

where:
- y_t is the response at time t
- X_t is the design matrix row at time t
- beta_k is the coefficient vector for segment k
- epsilon_t is the error term (typically N(0, sigma^2))

### Limitation

In this formulation, when a changepoint occurs, ALL coefficients in beta must change. There is no mechanism to keep some coefficients fixed while others change.

## 3. Generalized Changepoint Regression (This Project)

### Key Innovation

We partition the covariates into two sets:
- X_fixed: covariates whose effects remain constant
- X_changing: covariates whose effects can change at changepoints

### Mathematical Model

```
y_t = X_fixed_t * beta_fixed + X_changing_t * beta_k + epsilon_t
```

where:
- beta_fixed is estimated using ALL observations (does not change at breakpoints)
- beta_k changes at each changepoint k

### Estimation Challenge

This model cannot be solved by simply segmenting the data because:
1. beta_fixed depends on all data points
2. The changepoint locations depend on beta_fixed
3. This creates a joint optimization problem

### Solution Approaches

**Approach 1: Iterative Estimation**
1. Initialize changepoint locations
2. Given changepoints, estimate beta_fixed using partial regression
3. Given beta_fixed, re-estimate changepoints
4. Repeat until convergence

**Approach 2: Profile Likelihood**
1. For each candidate changepoint configuration
2. Profile out beta_fixed analytically
3. Optimize over changepoint locations only

**Approach 3: Penalized Regression**
1. Reformulate as a penalized regression problem
2. Use group lasso or fused lasso penalties
3. Coefficients in beta_fixed get no changepoint penalty

## 4. Algorithms for Changepoint Detection

### 4.1 Exact Methods

#### PELT (Pruned Exact Linear Time)

The PELT algorithm finds the exact optimal segmentation in expected O(n) time under certain conditions.

**Cost Function:**
```
C(y_{s+1:t}) = sum_{i=s+1}^{t} (y_i - theta_hat)^2
```

for mean-only. For regression:
```
C(y_{s+1:t}) = RSS(y_{s+1:t})
```

where RSS is the residual sum of squares from fitting the regression model to segment [s+1, t].

**Recursion:**
```
F(t) = min_{s < t} [ F(s) + C(y_{s+1:t}) + penalty ]
```

**Pruning Rule:**
If F(s) + C(y_{s+1:t}) > F(t) for some t > s, then s can never be the optimal last changepoint before any future time point.

#### Dynamic Programming (Segment Neighborhood)

Computes the optimal segmentation for exactly K changepoints in O(Kn^2) time.

```
F(t, k) = min_{s < t} [ F(s, k-1) + C(y_{s+1:t}) ]
```

### 4.2 Approximate Methods

#### Binary Segmentation

1. Find the single best changepoint in the entire series
2. If significant, split the series at this point
3. Recursively apply to each segment
4. Stop when no more significant changepoints found

Complexity: O(n log n)

Limitation: May miss changepoints if earlier splits mask later ones.

#### Wild Binary Segmentation

Like Binary Segmentation, but searches over many random intervals to improve detection.

### 4.3 Bayesian Methods

Model changepoint locations as random variables with prior distributions. Use MCMC or dynamic programming to compute posterior distributions.

## 5. Penalty Functions

The choice of penalty affects the number of detected changepoints.

### Information Criteria

| Name | Formula | Notes |
|------|---------|-------|
| AIC | 2 * p | Tends to overfit |
| BIC | log(n) * p | Consistent for large n |
| MBIC | log(n) * p + log(n_seg) | Modified for changepoint setting |
| Hannan-Quinn | 2 * log(log(n)) * p | Between AIC and BIC |

where p is the number of parameters added per changepoint.

### CROPS (Changepoints for a Range Of PenaltieS)

Instead of choosing one penalty, CROPS computes the optimal segmentation for a range of penalties, providing:
- All distinct segmentations
- Penalty values that would select each segmentation

This helps users understand sensitivity to penalty choice.

## 6. Regression Changepoints for AR Models

### AR(1) Model

```
y_t = mu + phi * y_{t-1} + epsilon_t
```

This is a regression with:
- Response: y_t
- Covariates: 1 (intercept), y_{t-1} (lag)

Design matrix:
```
Y = [y_2, y_3, ..., y_n]'
X = [1  y_1]
    [1  y_2]
    [... ]
    [1  y_{n-1}]
```

### AR(2) Model

```
y_t = mu + phi_1 * y_{t-1} + phi_2 * y_{t-2} + epsilon_t
```

Design matrix adds lag-2 column.

### Changepoints in AR Structure

A changepoint in AR structure means:
- The autoregressive coefficients change
- Possibly the intercept or variance changes too

This is detected using the regression changepoint framework with the AR design matrix.

## 7. Testing for Changepoints

### Likelihood Ratio Test

Test statistic:
```
LR = 2 * (log L(model with changepoint) - log L(model without))
```

Under the null hypothesis of no changepoint, the distribution is non-standard due to the unknown changepoint location.

### CUSUM (Cumulative Sum)

For mean changes:
```
CUSUM(t) = sum_{i=1}^{t} (y_i - y_bar) / (sigma * sqrt(n))
```

Detects changes based on cumulative deviations from the mean.

### F-test for Structural Change

For regression:
```
F = ((RSS_0 - RSS_1) / p) / (RSS_1 / (n - 2p))
```

where RSS_0 is residual SS without changepoint, RSS_1 with changepoint.

## 8. Confidence Intervals for Changepoint Locations

### Bootstrap Methods

1. Fit model with estimated changepoints
2. Generate bootstrap samples from fitted model
3. Re-estimate changepoints on each bootstrap sample
4. Use bootstrap distribution for confidence intervals

### Bayesian Credible Intervals

From the posterior distribution of changepoint locations.

## 9. Model Selection

### Choosing AR Order

- AIC/BIC comparison across orders
- Partial autocorrelation function (PACF)
- Cross-validation

### Choosing Number of Changepoints

- Information criteria (as above)
- CROPS for sensitivity analysis
- Cross-validation if prediction is the goal

## 10. Computational Considerations

### Memory

- PELT: O(n) typically, but depends on number of retained candidates
- Segment Neighborhood: O(Kn) for storing optimal costs

### Speed

For n = 10,000 observations:
- PELT: ~0.1 seconds
- Binary Segmentation: ~0.5 seconds
- Segment Neighborhood (K=10): ~10 seconds
- Full search: Infeasible

### Numerical Stability

- Use QR decomposition for regression rather than normal equations
- Scale data to avoid numerical overflow
- Use log-likelihood rather than likelihood when possible

---

## References

1. Killick, R., Fearnhead, P., & Eckley, I. A. (2012). Optimal detection of changepoints with a linear computational cost. JASA, 107(500), 1590-1598.

2. Bai, J., & Perron, P. (1998). Estimating and testing linear models with multiple structural changes. Econometrica, 66(1), 47-78.

3. Fryzlewicz, P. (2014). Wild binary segmentation for multiple change-point detection. Annals of Statistics, 42(6), 2243-2281.

4. Maidstone, R., Hocking, T., Rigaill, G., & Fearnhead, P. (2017). On optimal multiple changepoint algorithms for large data. Statistics and Computing, 27(2), 519-533.
