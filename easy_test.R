# =============================================================================
# GSoC 2026 - Easy Test: AR Changepoint Detection using EnvCpt
# =============================================================================
# Task: Load changepoint and EnvCpt packages, create a time series with
#       changing AR structure, run only the change in AR1 and AR2 algorithms
#       from EnvCpt NOT using the envcpt function (i.e. using the non-exported
#       functions in the package) and plot the results.
# =============================================================================

# -----------------------------------------------------------------------------
# STEP 1: Install and Load Required Packages
# -----------------------------------------------------------------------------

# Install packages if not already installed
install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org/")
  }
}

install_if_missing("changepoint")
install_if_missing("EnvCpt")

# Load the packages
library(changepoint)
library(EnvCpt)

cat("=== Packages loaded successfully! ===\n\n")

# -----------------------------------------------------------------------------
# STEP 2: Create Time Series with Changing AR Structure
# -----------------------------------------------------------------------------

# We'll create a time series with 3 segments:
# Segment 1 (t=1 to 100):   AR(1) with phi = 0.3 (weak autocorrelation)
# Segment 2 (t=101 to 200): AR(1) with phi = 0.9 (strong autocorrelation)
# Segment 3 (t=201 to 300): AR(1) with phi = -0.5 (negative autocorrelation)
#
# The changepoints are at t=100 and t=200

set.seed(42)  # For reproducibility

# Function to generate AR(1) data
generate_ar1 <- function(n, phi, sigma = 1, start_value = 0) {
  x <- numeric(n)
  x[1] <- start_value
  for (i in 2:n) {
    x[i] <- phi * x[i-1] + rnorm(1, sd = sigma)
  }
  return(x)
}

# Generate three segments with different AR(1) coefficients
n1 <- 100
n2 <- 100
n3 <- 100

# Segment 1: phi = 0.3 (weak positive autocorrelation)
segment1 <- generate_ar1(n1, phi = 0.3, sigma = 1)

# Segment 2: phi = 0.9 (strong positive autocorrelation)
# Start from the last value of segment 1 for continuity
segment2 <- generate_ar1(n2, phi = 0.9, sigma = 1, start_value = segment1[n1])

# Segment 3: phi = -0.5 (negative autocorrelation)
segment3 <- generate_ar1(n3, phi = -0.5, sigma = 1, start_value = segment2[n2])

# Combine into one time series
data_ar1 <- c(segment1, segment2, segment3)
n <- length(data_ar1)

# True changepoints
true_cpts <- c(100, 200)

cat("=== Time Series Created ===\n")
cat("Total length:", n, "\n")
cat("True changepoints at:", true_cpts, "\n")
cat("AR(1) coefficients: 0.3 -> 0.9 -> -0.5\n\n")

# -----------------------------------------------------------------------------
# STEP 3: Access Non-Exported Functions from EnvCpt
# -----------------------------------------------------------------------------

# The EnvCpt package has internal (non-exported) functions that we need to use.
# We can access them using the ::: operator (triple colon)

# Key internal function: cpt.reg() - changepoint regression
# This function is NOT exported but is used internally by envcpt()

# Let's see what internal functions are available
cat("=== Non-exported functions in EnvCpt ===\n")
envcpt_internals <- ls(getNamespace("EnvCpt"), all.names = TRUE)
# Filter to likely user-relevant functions (exclude .onLoad etc)
relevant_internals <- envcpt_internals[!grepl("^\\.", envcpt_internals)]
cat(paste(relevant_internals, collapse = "\n"), "\n\n")

# The key functions we need are:
# - EnvCpt:::cpt.reg() - main changepoint regression function
# - EnvCpt:::check_data() - data validation
# - EnvCpt:::ChangepointRegression() - core algorithm dispatcher

# -----------------------------------------------------------------------------
# STEP 4: Run AR(1) Changepoint Detection
# -----------------------------------------------------------------------------

cat("=== Running AR(1) Changepoint Detection ===\n\n")

# For AR(1) changepoint detection, we set up a regression where:
# y[t] = intercept + phi * y[t-1] + error
#
# The cpt.reg() function expects data as a matrix where:
# - Column 1: Response variable (y[t])
# - Column 2: Intercept (column of 1s)
# - Column 3+: Regressors (lagged values)
#
# This is EXACTLY how envcpt() sets it up internally:
# cbind(data[-1], rep(1, n - 1), data[-n])

# Prepare the data matrix for AR(1) as EnvCpt does internally
# Looking at EnvCpt source: cbind(data[-1], rep(1, n - 1), data[-n])
ar1_data_matrix <- cbind(
  data_ar1[-1],           # Response: y[t] for t = 2, ..., n
  rep(1, n - 1),          # Intercept column
  data_ar1[-n]            # Lag 1: y[t-1] for t = 2, ..., n
)

cat("Data matrix for AR(1):\n")
cat("  Dimensions:", nrow(ar1_data_matrix), "x", ncol(ar1_data_matrix), "\n")
cat("  Column 1: Response (y[t])\n")
cat("  Column 2: Intercept (1s)\n")
cat("  Column 3: Lag-1 (y[t-1])\n\n")

# Run changepoint regression using EnvCpt's internal cpt.reg function
# This is the NON-EXPORTED function from EnvCpt
ar1_result <- EnvCpt:::cpt.reg(
  data = ar1_data_matrix,
  method = "PELT",
  penalty = "MBIC",
  minseglen = 5   # Minimum segment length
)

# Extract detected changepoints
cat("AR(1) Changepoint Detection Results:\n")
cat("Result class:", class(ar1_result), "\n")

# For cpt.reg objects, use the cpts() accessor
if (inherits(ar1_result, "cpt.reg") || inherits(ar1_result, "cpt")) {
  detected_cpts_ar1 <- cpts(ar1_result)
  # Adjust by +1 because we removed the first observation when creating the matrix
  detected_cpts_ar1_adjusted <- detected_cpts_ar1 + 1
} else if (is.list(ar1_result) && "cpts" %in% names(ar1_result)) {
  detected_cpts_ar1 <- ar1_result$cpts
  detected_cpts_ar1_adjusted <- detected_cpts_ar1 + 1
} else {
  detected_cpts_ar1_adjusted <- ar1_result + 1
}

# Remove the final point (which is always n)
detected_cpts_ar1_adjusted <- detected_cpts_ar1_adjusted[detected_cpts_ar1_adjusted < n]

cat("Detected changepoints (AR1):",
    if(length(detected_cpts_ar1_adjusted) == 0) "None" else detected_cpts_ar1_adjusted, "\n")
cat("True changepoints:", true_cpts, "\n\n")

# -----------------------------------------------------------------------------
# STEP 5: Run AR(2) Changepoint Detection
# -----------------------------------------------------------------------------

cat("=== Running AR(2) Changepoint Detection ===\n\n")

# Generate AR(2) data with changing coefficients
# AR(2): y[t] = phi1 * y[t-1] + phi2 * y[t-2] + error

generate_ar2 <- function(n, phi1, phi2, sigma = 1, start_values = c(0, 0)) {
  x <- numeric(n)
  x[1:2] <- start_values
  for (i in 3:n) {
    x[i] <- phi1 * x[i-1] + phi2 * x[i-2] + rnorm(1, sd = sigma)
  }
  return(x)
}

# Create AR(2) data with changepoints
# Segment 1 (t=1 to 100):   phi1 = 0.5, phi2 = 0.2
# Segment 2 (t=101 to 200): phi1 = 0.1, phi2 = 0.6
# Segment 3 (t=201 to 300): phi1 = -0.3, phi2 = 0.3

segment1_ar2 <- generate_ar2(n1, phi1 = 0.5, phi2 = 0.2, sigma = 1)
segment2_ar2 <- generate_ar2(n2, phi1 = 0.1, phi2 = 0.6, sigma = 1,
                              start_values = segment1_ar2[(n1-1):n1])
segment3_ar2 <- generate_ar2(n3, phi1 = -0.3, phi2 = 0.3, sigma = 1,
                              start_values = segment2_ar2[(n2-1):n2])

data_ar2 <- c(segment1_ar2, segment2_ar2, segment3_ar2)

# Prepare data matrix for AR(2)
# Looking at EnvCpt source for meanar2cpt:
# cbind(data[-c(1:2)], rep(1, n-2), data[-c(1,n)], data[-c((n-1):n)])
# Which is: Response, Intercept, Lag1, Lag2

ar2_data_matrix <- cbind(
  data_ar2[-(1:2)],           # Response: y[t] for t = 3, ..., n
  rep(1, n - 2),              # Intercept column
  data_ar2[-c(1, n)],         # Lag 1: y[t-1]
  data_ar2[-c((n-1):n)]       # Lag 2: y[t-2]
)

cat("Data matrix for AR(2):\n")
cat("  Dimensions:", nrow(ar2_data_matrix), "x", ncol(ar2_data_matrix), "\n")
cat("  Column 1: Response (y[t])\n")
cat("  Column 2: Intercept (1s)\n")
cat("  Column 3: Lag-1 (y[t-1])\n")
cat("  Column 4: Lag-2 (y[t-2])\n\n")

# Run AR(2) changepoint detection
ar2_result <- EnvCpt:::cpt.reg(
  data = ar2_data_matrix,
  method = "PELT",
  penalty = "MBIC",
  minseglen = 6  # Need slightly larger minimum for AR(2)
)

cat("AR(2) Changepoint Detection Results:\n")
cat("Result class:", class(ar2_result), "\n")

# Extract changepoints
if (inherits(ar2_result, "cpt.reg") || inherits(ar2_result, "cpt")) {
  detected_cpts_ar2 <- cpts(ar2_result)
  # Adjust by +2 because we removed first 2 observations
  detected_cpts_ar2_adjusted <- detected_cpts_ar2 + 2
} else if (is.list(ar2_result) && "cpts" %in% names(ar2_result)) {
  detected_cpts_ar2 <- ar2_result$cpts
  detected_cpts_ar2_adjusted <- detected_cpts_ar2 + 2
} else {
  detected_cpts_ar2_adjusted <- ar2_result + 2
}

# Remove the final point
detected_cpts_ar2_adjusted <- detected_cpts_ar2_adjusted[detected_cpts_ar2_adjusted < n]

cat("Detected changepoints (AR2):",
    if(length(detected_cpts_ar2_adjusted) == 0) "None" else detected_cpts_ar2_adjusted, "\n")
cat("True changepoints:", true_cpts, "\n\n")

# -----------------------------------------------------------------------------
# STEP 6: Plot the Results
# -----------------------------------------------------------------------------

cat("=== Generating Plots ===\n\n")

# Set up a 2x2 plot layout
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

# --- Plot 1: AR(1) Time Series with Changepoints ---
plot(data_ar1, type = "l", col = "steelblue", lwd = 1.5,
     main = "AR(1) Data with Changing Coefficients",
     xlab = "Time", ylab = "Value")

# Add true changepoints (dashed green)
abline(v = true_cpts, col = "darkgreen", lwd = 2, lty = 2)

# Add detected changepoints (solid red)
if (length(detected_cpts_ar1_adjusted) > 0) {
  abline(v = detected_cpts_ar1_adjusted, col = "red", lwd = 2, lty = 1)
}

# Add legend
legend("topright",
       legend = c("Data", "True CP", "Detected CP"),
       col = c("steelblue", "darkgreen", "red"),
       lty = c(1, 2, 1), lwd = c(1.5, 2, 2),
       cex = 0.8, bg = "white")

# Add segment labels
text(50, max(data_ar1) * 0.9, expression(phi == 0.3), cex = 0.9)
text(150, max(data_ar1) * 0.9, expression(phi == 0.9), cex = 0.9)
text(250, max(data_ar1) * 0.9, expression(phi == -0.5), cex = 0.9)

# --- Plot 2: AR(1) ACF by Segment ---
plot(1, type = "n", xlim = c(0, 15), ylim = c(-0.6, 1),
     main = "AR(1) ACF by Segment",
     xlab = "Lag", ylab = "ACF")

# Calculate and plot ACF for each segment
acf1 <- acf(segment1, plot = FALSE, lag.max = 15)
acf2 <- acf(segment2, plot = FALSE, lag.max = 15)
acf3 <- acf(segment3, plot = FALSE, lag.max = 15)

lines(0:15, acf1$acf[1:16], col = "blue", lwd = 2, type = "b", pch = 19)
lines(0:15, acf2$acf[1:16], col = "orange", lwd = 2, type = "b", pch = 17)
lines(0:15, acf3$acf[1:16], col = "purple", lwd = 2, type = "b", pch = 15)

abline(h = 0, col = "gray", lty = 2)
legend("topright",
       legend = c("Seg 1 (phi=0.3)", "Seg 2 (phi=0.9)", "Seg 3 (phi=-0.5)"),
       col = c("blue", "orange", "purple"),
       lwd = 2, pch = c(19, 17, 15), cex = 0.7, bg = "white")

# --- Plot 3: AR(2) Time Series with Changepoints ---
plot(data_ar2, type = "l", col = "darkorange", lwd = 1.5,
     main = "AR(2) Data with Changing Coefficients",
     xlab = "Time", ylab = "Value")

# Add true changepoints
abline(v = true_cpts, col = "darkgreen", lwd = 2, lty = 2)

# Add detected changepoints
if (length(detected_cpts_ar2_adjusted) > 0) {
  abline(v = detected_cpts_ar2_adjusted, col = "red", lwd = 2, lty = 1)
}

legend("topright",
       legend = c("Data", "True CP", "Detected CP"),
       col = c("darkorange", "darkgreen", "red"),
       lty = c(1, 2, 1), lwd = c(1.5, 2, 2),
       cex = 0.8, bg = "white")

# --- Plot 4: Summary Statistics ---
plot(1, type = "n", xlim = c(0, 10), ylim = c(0, 10),
     main = "Detection Summary", xlab = "", ylab = "", axes = FALSE)

# Add summary text
text(5, 9, "AR(1) Changepoint Detection", font = 2, cex = 1.1)
text(5, 7.5, paste("True changepoints:", paste(true_cpts, collapse = ", ")), cex = 0.9)
text(5, 6.5, paste("Detected:",
     if(length(detected_cpts_ar1_adjusted) == 0) "None"
     else paste(detected_cpts_ar1_adjusted, collapse = ", ")), cex = 0.9)

text(5, 4.5, "AR(2) Changepoint Detection", font = 2, cex = 1.1)
text(5, 3, paste("True changepoints:", paste(true_cpts, collapse = ", ")), cex = 0.9)
text(5, 2, paste("Detected:",
     if(length(detected_cpts_ar2_adjusted) == 0) "None"
     else paste(detected_cpts_ar2_adjusted, collapse = ", ")), cex = 0.9)

text(5, 0.5, "Method: PELT with MBIC penalty", cex = 0.8, col = "gray40")

# Reset plot parameters
par(mfrow = c(1, 1))

cat("Plots generated successfully!\n\n")

# -----------------------------------------------------------------------------
# STEP 7: Additional Analysis - Fit Models per Segment
# -----------------------------------------------------------------------------

cat("=== Segment-wise AR Coefficient Estimates ===\n\n")

# For AR(1) data, fit AR model to each detected segment
cat("AR(1) Data - Estimated Coefficients per Segment:\n")
cat("(True values: 0.3, 0.9, -0.5)\n\n")

# Determine segments based on detected changepoints
all_cpts_ar1 <- c(0, detected_cpts_ar1_adjusted, n)

for (i in 1:(length(all_cpts_ar1) - 1)) {
  start_idx <- all_cpts_ar1[i] + 1
  end_idx <- all_cpts_ar1[i + 1]

  if (end_idx - start_idx >= 10) {  # Need enough data for estimation
    segment_data <- data_ar1[start_idx:end_idx]

    # Fit AR(1) model
    ar_fit <- tryCatch(
      arima(segment_data, order = c(1, 0, 0)),
      error = function(e) NULL
    )

    if (!is.null(ar_fit)) {
      cat(sprintf("  Segment %d (t=%d to %d): phi = %.3f\n",
                  i, start_idx, end_idx, ar_fit$coef["ar1"]))
    }
  }
}

cat("\nAR(2) Data - Estimated Coefficients per Segment:\n")
cat("(True values: (0.5,0.2), (0.1,0.6), (-0.3,0.3))\n\n")

# Determine segments based on detected changepoints
all_cpts_ar2 <- c(0, detected_cpts_ar2_adjusted, n)

for (i in 1:(length(all_cpts_ar2) - 1)) {
  start_idx <- all_cpts_ar2[i] + 1
  end_idx <- all_cpts_ar2[i + 1]

  if (end_idx - start_idx >= 15) {  # Need enough data for AR(2)
    segment_data <- data_ar2[start_idx:end_idx]

    # Fit AR(2) model
    ar_fit <- tryCatch(
      arima(segment_data, order = c(2, 0, 0)),
      error = function(e) NULL
    )

    if (!is.null(ar_fit)) {
      cat(sprintf("  Segment %d (t=%d to %d): phi1 = %.3f, phi2 = %.3f\n",
                  i, start_idx, end_idx, ar_fit$coef["ar1"], ar_fit$coef["ar2"]))
    }
  }
}

# -----------------------------------------------------------------------------
# STEP 8: Save Results
# -----------------------------------------------------------------------------

cat("\n=== Saving Results ===\n")

# Create a results object
easy_test_results <- list(
  ar1 = list(
    data = data_ar1,
    true_changepoints = true_cpts,
    detected_changepoints = detected_cpts_ar1_adjusted,
    true_coefficients = c(0.3, 0.9, -0.5),
    result_object = ar1_result
  ),
  ar2 = list(
    data = data_ar2,
    true_changepoints = true_cpts,
    detected_changepoints = detected_cpts_ar2_adjusted,
    true_coefficients = list(
      segment1 = c(phi1 = 0.5, phi2 = 0.2),
      segment2 = c(phi1 = 0.1, phi2 = 0.6),
      segment3 = c(phi1 = -0.3, phi2 = 0.3)
    ),
    result_object = ar2_result
  ),
  session_info = sessionInfo()
)

# Save to RDS file
saveRDS(easy_test_results, "easy_test_results.rds")
cat("Results saved to 'easy_test_results.rds'\n")

# Save plot to PDF
pdf("easy_test_plots.pdf", width = 10, height = 8)

par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

# Recreate plots for PDF
plot(data_ar1, type = "l", col = "steelblue", lwd = 1.5,
     main = "AR(1) Data with Changing Coefficients",
     xlab = "Time", ylab = "Value")
abline(v = true_cpts, col = "darkgreen", lwd = 2, lty = 2)
if (length(detected_cpts_ar1_adjusted) > 0) {
  abline(v = detected_cpts_ar1_adjusted, col = "red", lwd = 2, lty = 1)
}
legend("topright", legend = c("Data", "True CP", "Detected CP"),
       col = c("steelblue", "darkgreen", "red"), lty = c(1, 2, 1),
       lwd = c(1.5, 2, 2), cex = 0.8, bg = "white")
text(50, max(data_ar1) * 0.9, expression(phi == 0.3), cex = 0.9)
text(150, max(data_ar1) * 0.9, expression(phi == 0.9), cex = 0.9)
text(250, max(data_ar1) * 0.9, expression(phi == -0.5), cex = 0.9)

plot(1, type = "n", xlim = c(0, 15), ylim = c(-0.6, 1),
     main = "AR(1) ACF by Segment", xlab = "Lag", ylab = "ACF")
lines(0:15, acf1$acf[1:16], col = "blue", lwd = 2, type = "b", pch = 19)
lines(0:15, acf2$acf[1:16], col = "orange", lwd = 2, type = "b", pch = 17)
lines(0:15, acf3$acf[1:16], col = "purple", lwd = 2, type = "b", pch = 15)
abline(h = 0, col = "gray", lty = 2)
legend("topright",
       legend = c("Segment 1", "Segment 2", "Segment 3"),
       col = c("blue", "orange", "purple"), lwd = 2, pch = c(19, 17, 15),
       cex = 0.7, bg = "white")

plot(data_ar2, type = "l", col = "darkorange", lwd = 1.5,
     main = "AR(2) Data with Changing Coefficients",
     xlab = "Time", ylab = "Value")
abline(v = true_cpts, col = "darkgreen", lwd = 2, lty = 2)
if (length(detected_cpts_ar2_adjusted) > 0) {
  abline(v = detected_cpts_ar2_adjusted, col = "red", lwd = 2, lty = 1)
}
legend("topright", legend = c("Data", "True CP", "Detected CP"),
       col = c("darkorange", "darkgreen", "red"), lty = c(1, 2, 1),
       lwd = c(1.5, 2, 2), cex = 0.8, bg = "white")

plot(1, type = "n", xlim = c(0, 10), ylim = c(0, 10),
     main = "Detection Summary", xlab = "", ylab = "", axes = FALSE)
text(5, 9, "AR(1) Changepoint Detection", font = 2, cex = 1.1)
text(5, 7.5, paste("True changepoints:", paste(true_cpts, collapse = ", ")), cex = 0.9)
text(5, 6.5, paste("Detected:",
     if(length(detected_cpts_ar1_adjusted) == 0) "None"
     else paste(detected_cpts_ar1_adjusted, collapse = ", ")), cex = 0.9)
text(5, 4.5, "AR(2) Changepoint Detection", font = 2, cex = 1.1)
text(5, 3, paste("True changepoints:", paste(true_cpts, collapse = ", ")), cex = 0.9)
text(5, 2, paste("Detected:",
     if(length(detected_cpts_ar2_adjusted) == 0) "None"
     else paste(detected_cpts_ar2_adjusted, collapse = ", ")), cex = 0.9)
text(5, 0.5, "Method: PELT with MBIC penalty", cex = 0.8, col = "gray40")

par(mfrow = c(1, 1))
dev.off()

cat("Plots saved to 'easy_test_plots.pdf'\n")

# -----------------------------------------------------------------------------
# COMPLETION MESSAGE
# -----------------------------------------------------------------------------

cat("\n")
cat("=================================================================\n")
cat("  EASY TEST COMPLETED SUCCESSFULLY!\n")
cat("=================================================================\n")
cat("\n")
cat("What you accomplished:\n")
cat("  1. Created time series with changing AR(1) and AR(2) structures\n")
cat("  2. Used EnvCpt's NON-EXPORTED cpt.reg() function directly\n")
cat("     (NOT the main envcpt() function as required by the test)\n")
cat("  3. Detected changepoints in AR structure using PELT algorithm\n")
cat("  4. Generated visualizations comparing true vs detected changepoints\n")
cat("\n")
cat("Key function used:\n")
cat("  EnvCpt:::cpt.reg() - the internal changepoint regression function\n")
cat("\n")
cat("Files created:\n")
cat("  - easy_test_results.rds (R object with all results)\n")
cat("  - easy_test_plots.pdf (visualization)\n")
cat("\n")
cat("Next steps:\n")
cat("  1. Upload this script and results to your GitHub\n")
cat("  2. Proceed to the MEDIUM test (adding tests to improve coverage)\n")
cat("=================================================================\n")
