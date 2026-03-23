# Algorithm Comparison for Changepoint Detection

## Overview

This document compares different algorithms for changepoint detection, their strengths, weaknesses, and appropriate use cases.

---

## 1. Summary Table

| Algorithm | Type | Complexity | Multiple CPs | Optimal | Best For |
|-----------|------|------------|--------------|---------|----------|
| PELT | Exact | O(n) expected | Yes | Yes | General use, large data |
| Binary Seg | Approx | O(n log n) | Yes | No | Quick exploration |
| Segment Neigh | Exact | O(Kn^2) | Yes (fixed K) | Yes | Known number of CPs |
| AMOC | Exact | O(n) | No (single) | Yes | Single changepoint |
| WBS | Approx | O(n log n) | Yes | No | Challenging signals |
| BOCPD | Online | O(n) | Yes | - | Streaming data |

---

## 2. PELT (Pruned Exact Linear Time)

### Algorithm Description

PELT uses dynamic programming with an efficient pruning rule that eliminates candidate changepoints that can never be optimal.

### Pseudocode

```
Initialize: F[0] = -penalty, R = {0}
For t = 1 to n:
    F[t] = min over tau in R of { F[tau] + C(y_{tau+1:t}) + penalty }
    Store optimal tau giving F[t]

    # Pruning step
    R_new = {}
    For tau in R:
        If F[tau] + C(y_{tau+1:t}) < F[t]:
            Add tau to R_new
    Add t to R_new
    R = R_new

Return changepoints by backtracking from F[n]
```

### Complexity Analysis

- **Best case**: O(n) when few changepoints
- **Worst case**: O(n^2) when many changepoints
- **Expected**: O(n) under mild conditions on cost function

### When to Use

- Default choice for most problems
- Large datasets (n > 1000)
- Unknown number of changepoints
- When optimality guarantee is important

### Limitations

- Requires cost function to satisfy pruning condition
- Can be slow if true number of changepoints is large
- Not naturally suited for online/streaming use

---

## 3. Binary Segmentation

### Algorithm Description

Recursively find the most significant single changepoint in each segment.

### Pseudocode

```
Function BinSeg(y, start, end):
    If end - start < min_segment:
        return {}

    best_tau = argmax over tau of TestStatistic(y, start, tau, end)

    If TestStatistic(y, start, best_tau, end) > threshold:
        left_cps = BinSeg(y, start, best_tau)
        right_cps = BinSeg(y, best_tau, end)
        return left_cps + {best_tau} + right_cps
    Else:
        return {}
```

### Complexity Analysis

- O(n log n) for balanced splits
- O(n^2) worst case for unbalanced splits

### When to Use

- Quick initial analysis
- When you need interpretable step-by-step process
- Moderate-sized data (n < 10000)
- When approximate solution is acceptable

### Limitations

- Not optimal: later changepoints may be missed
- Order of detection affects results
- Cannot recover from early wrong decisions

### Example of Failure

Consider data with two close changepoints:
```
[----segment1----][--short--][----segment3----]
```
Binary segmentation might first find the boundary between segment1+short and segment3, then fail to find the boundary between segment1 and short because the contrast is reduced.

---

## 4. Segment Neighborhood

### Algorithm Description

Dynamic programming to find optimal segmentation into exactly K+1 segments.

### Pseudocode

```
Initialize: G[0, 0] = 0, G[t, 0] = infinity for t > 0

For k = 1 to K:
    For t = k to n:
        G[t, k] = min over s in {k-1, ..., t-1} of { G[s, k-1] + C(y_{s+1:t}) }
        Store optimal s giving G[t, k]

Return changepoints by backtracking
```

### Complexity Analysis

O(Kn^2) time, O(Kn) space

### When to Use

- Known number of changepoints
- Small to moderate n
- Need optimality for fixed K
- Want to compare different values of K

### Limitations

- Computational cost grows with K
- Does not select K automatically
- Not practical for large n with large K

---

## 5. AMOC (At Most One Change)

### Algorithm Description

Special case for at most one changepoint. Tests each position and selects the best.

### Pseudocode

```
For tau = 1 to n-1:
    cost_without = C(y_{1:n})
    cost_with = C(y_{1:tau}) + C(y_{tau+1:n})
    gain[tau] = cost_without - cost_with

If max(gain) > threshold:
    return argmax(gain)
Else:
    return no changepoint
```

### Complexity Analysis

O(n) if costs can be computed incrementally

### When to Use

- Known to be at most one changepoint
- Simple hypothesis testing framework
- First stage of iterative methods

### Limitations

- Only one changepoint
- Must be combined with other methods for multiple changepoints

---

## 6. Wild Binary Segmentation (WBS)

### Algorithm Description

Like binary segmentation, but searches over many random intervals to improve power.

### Pseudocode

```
Draw M random intervals [s_m, e_m] for m = 1, ..., M
Store all detected changepoints across intervals

For each unique changepoint candidate:
    Aggregate evidence across intervals

Select changepoints with sufficient evidence
Recursively apply to remaining segments
```

### Complexity Analysis

O(Mn) where M is number of random intervals (typically M = O(n log n))

### When to Use

- Challenging signals with weak changepoints
- When binary segmentation fails
- Situations with frequent changepoints

### Parameters

- M: number of random intervals (more = better but slower)
- Minimum interval length
- Detection threshold

---

## 7. Bayesian Online Changepoint Detection (BOCPD)

### Algorithm Description

Maintains probability distribution over "run length" (time since last changepoint).

### Recursion

```
P(r_t = 0 | data) = sum over r_{t-1} of P(changepoint) * P(data | r_{t-1}) * P(r_{t-1} | data)
P(r_t = r_{t-1}+1 | data) = P(no changepoint) * P(data | r_{t-1}) * P(r_{t-1} | data)
```

### Complexity Analysis

O(n) per time point (with truncation), O(n^2) total without truncation

### When to Use

- Streaming/online data
- Real-time monitoring
- Probabilistic inference needed

### Limitations

- Requires prior specification
- Harder to implement than frequentist methods
- Not directly comparable to offline methods

---

## 8. Practical Recommendations

### Scenario: Large Dataset, Unknown Number of Changepoints

**Recommended**: PELT with MBIC penalty

Rationale:
- PELT is fast and exact
- MBIC provides good balance between sensitivity and specificity
- Scales well to large n

### Scenario: Small Dataset, Need Quick Analysis

**Recommended**: Binary Segmentation or AMOC

Rationale:
- Fast to compute
- Easy to interpret
- Good starting point for exploration

### Scenario: Known Number of Changepoints

**Recommended**: Segment Neighborhood

Rationale:
- Optimal for fixed K
- Can compare results across different K values

### Scenario: Streaming Data

**Recommended**: BOCPD or online PELT

Rationale:
- Processing data as it arrives
- No need to re-process entire history

### Scenario: Challenging Signal with Many Weak Changepoints

**Recommended**: Wild Binary Segmentation

Rationale:
- More powerful than standard binary segmentation
- Random intervals help detect subtle changes

---

## 9. Implementation Notes

### Cost Function Requirements

For PELT pruning to work efficiently:
1. Cost must be additive: C(y_{a:c}) >= C(y_{a:b}) + C(y_{b+1:c})
2. Cost should be "quadratic type" for linear pruning

Common cost functions:
- Sum of squared errors (mean change)
- Negative log-likelihood (general parametric)
- Regression RSS (regression changepoints)

### Numerical Considerations

1. **Overflow**: Use log-likelihoods for long sequences
2. **Underflow**: Rescale probabilities in BOCPD
3. **Regression**: Use QR decomposition for stability

### Parallelization

- Binary Segmentation: Parallelize recursive calls
- PELT: Limited parallelization (sequential nature)
- WBS: Parallelize random interval processing

---

## 10. Code Examples

### PELT in R (using changepoint package)

```r
library(changepoint)

# Mean change detection
result <- cpt.mean(data, method = "PELT", penalty = "MBIC")
cpts(result)

# Variance change detection
result <- cpt.var(data, method = "PELT")

# Mean and variance
result <- cpt.meanvar(data, method = "PELT")
```

### Binary Segmentation in R

```r
library(changepoint)

result <- cpt.mean(data, method = "BinSeg", Q = 10)  # max 10 changepoints
cpts(result)
```

### Regression Changepoints (EnvCpt)

```r
library(EnvCpt)

# Using non-exported cpt.reg
design_matrix <- cbind(y[-1], rep(1, n-1), y[-n])
result <- EnvCpt:::cpt.reg(design_matrix, method = "PELT")
```

---

## References

1. Killick, R., & Eckley, I. A. (2014). changepoint: An R package for changepoint analysis. Journal of Statistical Software, 58(3), 1-19.

2. Fryzlewicz, P. (2014). Wild binary segmentation for multiple change-point detection. Annals of Statistics, 42(6), 2243-2281.

3. Adams, R. P., & MacKay, D. J. (2007). Bayesian online changepoint detection. arXiv:0710.3742.

4. Haynes, K., Eckley, I. A., & Fearnhead, P. (2017). Computationally efficient changepoint detection for a range of penalties. Journal of Computational and Graphical Statistics, 26(1), 134-143.
