# Implementation Notes for Generalized Changepoint Regression

## 1. Design Decisions

### 1.1 Package Architecture

The generalized changepoint regression package should follow this architecture:

```
gcpr/
├── R/
│   ├── gcpr.R              # Main user-facing function
│   ├── formula_parser.R    # Parse fixed/changing formulas
│   ├── design_matrix.R     # Build design matrices
│   ├── algorithms.R        # PELT, BinSeg implementations
│   ├── cost_functions.R    # Cost function library
│   ├── methods.R           # S3 methods
│   ├── param_estimation.R  # Parameter estimation
│   └── utils.R             # Helper functions
├── src/
│   └── pelt_regression.c   # C code for speed-critical parts
└── tests/
    └── testthat/
```

### 1.2 User Interface Design

The main function should mirror R's formula syntax:

```r
gcpr(
  fixed = ~ season + day_of_week,
  changing = ~ trend + marketing,
  data = my_data,
  response = "sales",
  method = "PELT",
  penalty = "MBIC"
)
```

Alternative interface for simpler cases:

```r
gcpr(
  formula = sales ~ season + (trend | changepoint),
  data = my_data
)
```

where terms inside `(... | changepoint)` are changing covariates.

### 1.3 S3 Class Structure

```r
# Main result class
structure(
  list(
    data = original_data,
    response = response_vector,
    fixed_covariates = fixed_design_matrix,
    changing_covariates = changing_design_matrix,
    changepoints = detected_changepoints,
    coefficients = list(
      fixed = beta_fixed,
      changing = list(segment_coefs)
    ),
    residuals = residual_vector,
    fitted_values = fitted_vector,
    log_likelihood = loglik,
    information_criteria = list(aic = aic, bic = bic),
    method = method_used,
    penalty = penalty_used,
    call = original_call
  ),
  class = "gcpr"
)
```

---

## 2. Algorithm Implementation

### 2.1 Modified PELT for Fixed + Changing Covariates

The key challenge is that beta_fixed depends on all data, while changepoints depend on beta_fixed. We use an iterative approach:

```
Algorithm: Iterative PELT for Generalized Changepoint Regression

Input: y (response), X_fixed, X_changing, penalty
Output: changepoint locations, beta_fixed, beta_k for each segment

1. Initialize:
   - Set initial changepoints (e.g., none or evenly spaced)
   - Compute initial beta_fixed using full data

2. Iterate until convergence:
   a. Given beta_fixed:
      - Compute partial residuals: r = y - X_fixed * beta_fixed
      - Run standard PELT on r ~ X_changing with changepoints allowed
      - Get new changepoint locations

   b. Given changepoints:
      - Construct indicator variables for segments
      - Fit combined model:
        y ~ X_fixed + X_changing:Segment
        where : denotes interaction
      - Extract beta_fixed and segment-specific beta_k

   c. Check convergence:
      - Compare new changepoints to previous
      - Compare parameter estimates to previous
      - If both stable, stop

3. Return final changepoints and coefficients
```

### 2.2 Cost Function for Regression

For segment [s+1, t], the cost is the residual sum of squares:

```r
compute_segment_cost <- function(y, X, s, t) {
  segment_y <- y[(s+1):t]
  segment_X <- X[(s+1):t, , drop = FALSE]

  # Fit regression
  fit <- lm.fit(segment_X, segment_y)

  # Return RSS
  sum(fit$residuals^2)
}
```

For numerical stability, use QR decomposition:

```r
compute_segment_cost_stable <- function(y, X, s, t) {
  segment_y <- y[(s+1):t]
  segment_X <- X[(s+1):t, , drop = FALSE]

  # QR decomposition
  qr_result <- qr(segment_X)

  # Residuals from QR
  residuals <- qr.resid(qr_result, segment_y)

  sum(residuals^2)
}
```

### 2.3 Handling the Fixed Covariates

The challenge: beta_fixed must be estimated from all data, but segments have different changing coefficients.

**Approach 1: Two-Stage Estimation**

Stage 1: Estimate changing coefficients assuming beta_fixed = 0
Stage 2: Pool residuals and estimate beta_fixed
Iterate until convergence

**Approach 2: Augmented Design Matrix**

Create an augmented design matrix where:
- Fixed covariates appear once (global effect)
- Changing covariates are interacted with segment indicators

```r
build_augmented_matrix <- function(X_fixed, X_changing, changepoints) {
  n <- nrow(X_fixed)
  segments <- cut_segments(1:n, changepoints)
  n_segments <- max(segments)

  # Fixed part: same for all observations
  aug_fixed <- X_fixed

  # Changing part: segment-specific
  aug_changing <- matrix(0, n, ncol(X_changing) * n_segments)

  for (k in 1:n_segments) {
    idx <- which(segments == k)
    col_start <- (k-1) * ncol(X_changing) + 1
    col_end <- k * ncol(X_changing)
    aug_changing[idx, col_start:col_end] <- X_changing[idx, ]
  }

  cbind(aug_fixed, aug_changing)
}
```

### 2.4 Efficient Updates

For PELT, we need to compute many segment costs efficiently.

**Precomputation:**

Store cumulative sums for efficient range queries:

```r
precompute <- function(y, X) {
  n <- length(y)
  p <- ncol(X)

  # Cumulative X'X
  XtX_cumsum <- array(0, dim = c(n+1, p, p))
  for (i in 1:n) {
    XtX_cumsum[i+1,,] <- XtX_cumsum[i,,] + tcrossprod(X[i,])
  }

  # Cumulative X'y
  Xty_cumsum <- matrix(0, n+1, p)
  for (i in 1:n) {
    Xty_cumsum[i+1,] <- Xty_cumsum[i,] + X[i,] * y[i]
  }

  # Cumulative y'y
  yty_cumsum <- c(0, cumsum(y^2))

  list(XtX = XtX_cumsum, Xty = Xty_cumsum, yty = yty_cumsum)
}

segment_cost_fast <- function(precomp, s, t) {
  XtX <- precomp$XtX[t+1,,] - precomp$XtX[s+1,,]
  Xty <- precomp$Xty[t+1,] - precomp$Xty[s+1,]
  yty <- precomp$yty[t+1] - precomp$yty[s+1]

  # Solve normal equations
  beta <- solve(XtX, Xty)

  # RSS = y'y - 2*beta'X'y + beta'X'X*beta
  #     = y'y - beta'X'y  (since X'X*beta = X'y)
  rss <- yty - sum(beta * Xty)

  max(rss, 0)  # Ensure non-negative due to numerical issues
}
```

---

## 3. Formula Parsing

### 3.1 Parsing Fixed and Changing Formulas

```r
parse_gcpr_formula <- function(fixed, changing, data) {
  # Parse fixed formula
  fixed_terms <- terms(fixed, data = data)
  fixed_matrix <- model.matrix(fixed, data = data)

  # Parse changing formula
  changing_terms <- terms(changing, data = data)
  changing_matrix <- model.matrix(changing, data = data)

  # Check for overlap
  fixed_names <- colnames(fixed_matrix)
  changing_names <- colnames(changing_matrix)
  overlap <- intersect(fixed_names, changing_names)

  if (length(overlap) > 1 || !"(Intercept)" %in% overlap) {
    warning("Covariates appear in both fixed and changing: ",
            paste(setdiff(overlap, "(Intercept)"), collapse = ", "))
  }

  list(
    fixed_matrix = fixed_matrix,
    changing_matrix = changing_matrix,
    fixed_terms = fixed_terms,
    changing_terms = changing_terms
  )
}
```

### 3.2 Alternative Unified Formula Syntax

```r
# Syntax: response ~ fixed_terms + (changing_terms | changepoint)
parse_unified_formula <- function(formula, data) {
  # Extract response
  response_name <- as.character(formula[[2]])

  # Extract RHS
  rhs <- formula[[3]]

  # Find changepoint terms
  # Look for pattern: (... | changepoint)
  extract_cp_terms <- function(expr) {
    if (is.call(expr) && expr[[1]] == as.name("|")) {
      if (as.character(expr[[3]]) == "changepoint") {
        return(list(changing = expr[[2]], found = TRUE))
      }
    }
    if (is.call(expr)) {
      # Recurse into + expressions
      if (expr[[1]] == as.name("+")) {
        left <- extract_cp_terms(expr[[2]])
        right <- extract_cp_terms(expr[[3]])
        # Combine results
        # ... (implementation details)
      }
    }
    list(changing = NULL, found = FALSE)
  }

  # Parse and separate fixed vs changing
  # ... (full implementation)
}
```

---

## 4. S3 Methods Implementation

### 4.1 Print Method

```r
print.gcpr <- function(x, ...) {
  cat("Generalized Changepoint Regression\n")
  cat(paste(rep("-", 40), collapse = ""), "\n\n")

  cat("Fixed covariates:", paste(names(x$coefficients$fixed), collapse = ", "), "\n")
  cat("Changing covariates:", paste(x$changing_names, collapse = ", "), "\n\n")

  cat("Number of changepoints:", length(x$changepoints), "\n")
  if (length(x$changepoints) > 0) {
    cat("Changepoint locations:", paste(x$changepoints, collapse = ", "), "\n")
  }
  cat("\nMethod:", x$method, "\n")
  cat("Penalty:", x$penalty, "\n")

  invisible(x)
}
```

### 4.2 Summary Method

```r
summary.gcpr <- function(object, ...) {
  cat("Generalized Changepoint Regression Summary\n")
  cat(paste(rep("=", 50), collapse = ""), "\n\n")

  # Fixed coefficients (global)
  cat("Fixed Coefficients (constant across all segments):\n")
  print_coef_table(object$coefficients$fixed, object$std_errors$fixed)
  cat("\n")

  # Changing coefficients (per segment)
  n_segments <- length(object$coefficients$changing)
  for (k in 1:n_segments) {
    cat(sprintf("Segment %d (t = %d to %d):\n", k,
                object$segment_bounds[k, 1],
                object$segment_bounds[k, 2]))
    print_coef_table(object$coefficients$changing[[k]],
                     object$std_errors$changing[[k]])
    cat("\n")
  }

  # Model fit statistics
  cat("Model Fit:\n")
  cat(sprintf("  Log-likelihood: %.2f\n", object$log_likelihood))
  cat(sprintf("  AIC: %.2f\n", object$information_criteria$aic))
  cat(sprintf("  BIC: %.2f\n", object$information_criteria$bic))
  cat(sprintf("  Residual std error: %.4f\n", object$sigma))

  invisible(object)
}
```

### 4.3 Plot Method

```r
plot.gcpr <- function(x, which = c(1, 2, 3), ...) {
  # which:
  # 1 = Data with fitted values and changepoints
  # 2 = Coefficient evolution
  # 3 = Residual diagnostics

  if (1 %in% which) {
    plot_fit(x, ...)
  }
  if (2 %in% which) {
    plot_coefficients(x, ...)
  }
  if (3 %in% which) {
    plot_residuals(x, ...)
  }

  invisible(x)
}

plot_fit <- function(x, ...) {
  n <- length(x$response)
  time <- 1:n

  plot(time, x$response, type = "l", col = "gray",
       main = "Generalized Changepoint Regression Fit",
       xlab = "Time", ylab = "Response", ...)

  lines(time, x$fitted_values, col = "blue", lwd = 2)

  if (length(x$changepoints) > 0) {
    abline(v = x$changepoints, col = "red", lty = 2, lwd = 1.5)
  }

  legend("topright", c("Data", "Fitted", "Changepoints"),
         col = c("gray", "blue", "red"), lty = c(1, 1, 2), lwd = c(1, 2, 1.5))
}
```

### 4.4 Predict Method

```r
predict.gcpr <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) {
    return(object$fitted_values)
  }

  # Build design matrices for new data
  X_fixed_new <- model.matrix(object$fixed_terms, newdata)
  X_changing_new <- model.matrix(object$changing_terms, newdata)

  # For prediction, need to assign new data to segments
  # Option 1: Use last segment's coefficients
  # Option 2: User specifies segment
  # Option 3: Extrapolate based on time

  # Default: use last segment
  last_segment <- length(object$coefficients$changing)
  beta_fixed <- object$coefficients$fixed
  beta_changing <- object$coefficients$changing[[last_segment]]

  y_pred <- X_fixed_new %*% beta_fixed + X_changing_new %*% beta_changing

  as.vector(y_pred)
}
```

---

## 5. Testing Strategy

### 5.1 Unit Tests

```r
# Test: Input validation
test_that("gcpr rejects invalid inputs", {
  expect_error(gcpr(fixed = ~ x, changing = ~ z, data = "not_data"))
  expect_error(gcpr(fixed = 123, changing = ~ z, data = test_data))
})

# Test: Known changepoint recovery
test_that("gcpr detects known changepoints", {
  # Generate data with known changepoint at t=100
  data <- simulate_gcpr_data(n = 200, changepoints = 100)
  result <- gcpr(fixed = ~ 1, changing = ~ x, data = data)

  # Changepoint should be within 10 of true location
  expect_true(any(abs(result$changepoints - 100) < 10))
})

# Test: Fixed coefficients constant
test_that("fixed coefficients are constant", {
  data <- simulate_gcpr_data(n = 200, changepoints = 100)
  result <- gcpr(fixed = ~ season, changing = ~ trend, data = data)

  # There should be only one set of fixed coefficients
  expect_equal(length(result$coefficients$fixed), ncol(model.matrix(~ season, data)))
})
```

### 5.2 Integration Tests

```r
# Test full workflow
test_that("gcpr workflow completes successfully", {
  # Generate data
  data <- simulate_gcpr_data(n = 500, changepoints = c(150, 350))

  # Fit model
  result <- gcpr(fixed = ~ season, changing = ~ trend + marketing,
                 data = data, response = "sales")

  # Check output structure
  expect_s3_class(result, "gcpr")
  expect_true("changepoints" %in% names(result))
  expect_true("coefficients" %in% names(result))

  # Methods work
  expect_output(print(result))
  expect_output(summary(result))
  expect_silent(plot(result))
  expect_length(coef(result), 2)  # fixed and changing
  expect_length(predict(result), nrow(data))
})
```

---

## 6. Performance Optimization

### 6.1 C Code for PELT Core

```c
// pelt_regression.c
#include <R.h>
#include <Rinternals.h>

SEXP pelt_regression_c(SEXP y, SEXP X, SEXP penalty, SEXP minseglen) {
    int n = length(y);
    double *y_ptr = REAL(y);
    double pen = asReal(penalty);
    int minlen = asInteger(minseglen);

    // Allocate cost matrix, etc.
    // ... (implementation)

    // Return changepoint vector
}
```

### 6.2 Caching and Memoization

```r
# Cache segment costs to avoid recomputation
create_cost_cache <- function(precomp, max_segments = 1000) {
  cache <- new.env(hash = TRUE)

  get_cost <- function(s, t) {
    key <- paste(s, t, sep = "_")
    if (exists(key, envir = cache)) {
      return(get(key, envir = cache))
    }

    cost <- segment_cost_fast(precomp, s, t)
    assign(key, cost, envir = cache)
    cost
  }

  get_cost
}
```

---

## 7. Error Handling

### 7.1 Informative Error Messages

```r
validate_inputs <- function(fixed, changing, data, response) {
  # Check data
  if (!is.data.frame(data)) {
    stop("Argument 'data' must be a data frame. ",
         "Received: ", class(data)[1])
  }

  # Check response exists
  if (!response %in% names(data)) {
    stop("Response variable '", response, "' not found in data. ",
         "Available columns: ", paste(names(data), collapse = ", "))
  }

  # Check for NA
  if (any(is.na(data[[response]]))) {
    n_na <- sum(is.na(data[[response]]))
    stop("Response variable contains ", n_na, " missing values. ",
         "Please remove or impute missing values before fitting.")
  }

  # Check formula variables exist
  fixed_vars <- all.vars(fixed)
  missing_fixed <- setdiff(fixed_vars, names(data))
  if (length(missing_fixed) > 0) {
    stop("Variables in 'fixed' formula not found in data: ",
         paste(missing_fixed, collapse = ", "))
  }

  # ... (more checks)
}
```

### 7.2 Warnings for Edge Cases

```r
check_edge_cases <- function(result, data) {
  n <- nrow(data)

  # Too many changepoints
  if (length(result$changepoints) > n / 10) {
    warning("Detected ", length(result$changepoints), " changepoints in ",
            n, " observations. This may indicate overfitting. ",
            "Consider using a larger penalty.")
  }

  # Short segments
  segment_lengths <- diff(c(0, result$changepoints, n))
  min_seg <- min(segment_lengths)
  if (min_seg < 10) {
    warning("Shortest segment has only ", min_seg, " observations. ",
            "Coefficient estimates may be unreliable.")
  }

  # Numerical issues
  if (result$sigma < .Machine$double.eps * 100) {
    warning("Estimated residual variance is nearly zero. ",
            "This may indicate perfect fit or numerical issues.")
  }
}
```

---

## 8. Future Extensions

### 8.1 Mixed Effects

Support random effects that are constant across segments:

```r
gcpr(
  fixed = ~ treatment,
  changing = ~ time,
  random = ~ (1 | subject),
  data = my_data
)
```

### 8.2 Non-parametric Components

Allow smooth terms using splines:

```r
gcpr(
  fixed = ~ s(season, k = 4),  # Smooth seasonal effect
  changing = ~ trend,
  data = my_data
)
```

### 8.3 Multivariate Responses

Extend to multiple response variables with shared changepoints:

```r
gcpr_multivariate(
  response = c("sales", "traffic"),
  fixed = ~ season,
  changing = ~ marketing,
  shared_changepoints = TRUE,
  data = my_data
)
```
