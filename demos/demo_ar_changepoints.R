# =============================================================================
# Demonstration: AR Changepoint Detection
# =============================================================================
# This script demonstrates the detection of changepoints in autoregressive
# time series using different methods and configurations.
# =============================================================================

# -----------------------------------------------------------------------------
# Setup
# -----------------------------------------------------------------------------

library(changepoint)
library(EnvCpt)

set.seed(42)

# -----------------------------------------------------------------------------
# Section 1: Understanding AR Models
# -----------------------------------------------------------------------------

cat("=== Section 1: Understanding AR Models ===\n\n")

# AR(1) Model: y_t = phi * y_{t-1} + epsilon_t
# The parameter phi determines the autocorrelation structure

# Generate AR(1) with different phi values
n <- 200

# Weak autocorrelation (phi = 0.3)
ar1_weak <- arima.sim(model = list(ar = 0.3), n = n)

# Strong autocorrelation (phi = 0.9)
ar1_strong <- arima.sim(model = list(ar = 0.9), n = n)

# Negative autocorrelation (phi = -0.5)
ar1_negative <- arima.sim(model = list(ar = -0.5), n = n)

# Plot to compare
par(mfrow = c(3, 1), mar = c(4, 4, 2, 1))
plot(ar1_weak, type = "l", main = "AR(1) with phi = 0.3 (Weak)", ylab = "Value")
plot(ar1_strong, type = "l", main = "AR(1) with phi = 0.9 (Strong)", ylab = "Value")
plot(ar1_negative, type = "l", main = "AR(1) with phi = -0.5 (Negative)", ylab = "Value")
par(mfrow = c(1, 1))

cat("Notice:\n")
cat("- phi = 0.3: Values fluctuate quickly, low persistence\n")
cat("- phi = 0.9: Values persist, smooth wandering\n")
cat("- phi = -0.5: Alternating pattern\n\n")

# -----------------------------------------------------------------------------
# Section 2: Creating Data with AR Changepoints
# -----------------------------------------------------------------------------

cat("=== Section 2: Creating Data with AR Changepoints ===\n\n")

# Function to generate AR data with changepoints
generate_ar_changepoint_data <- function(segment_lengths, ar_coefficients, sigma = 1) {
  n_segments <- length(segment_lengths)

  if (length(ar_coefficients) != n_segments) {
    stop("Number of AR coefficients must match number of segments")
  }

  data <- numeric(0)

  for (i in 1:n_segments) {
    seg_n <- segment_lengths[i]
    phi <- ar_coefficients[i]

    # Initialize with last value from previous segment for continuity
    start_value <- if (length(data) > 0) data[length(data)] else 0

    segment <- numeric(seg_n)
    segment[1] <- start_value

    for (t in 2:seg_n) {
      segment[t] <- phi * segment[t-1] + rnorm(1, sd = sigma)
    }

    data <- c(data, segment)
  }

  list(
    data = data,
    n = length(data),
    true_changepoints = cumsum(segment_lengths[-n_segments]),
    ar_coefficients = ar_coefficients
  )
}

# Create data with 3 segments
simdata <- generate_ar_changepoint_data(
  segment_lengths = c(100, 100, 100),
  ar_coefficients = c(0.3, 0.9, -0.5)
)

cat("Generated data:\n")
cat("  Total length:", simdata$n, "\n")
cat("  True changepoints:", simdata$true_changepoints, "\n")
cat("  AR coefficients:", simdata$ar_coefficients, "\n\n")

# Plot the data
plot(simdata$data, type = "l", main = "AR(1) Data with Changepoints",
     xlab = "Time", ylab = "Value", col = "steelblue")
abline(v = simdata$true_changepoints, col = "red", lty = 2, lwd = 2)
legend("topright", c("Data", "True Changepoints"),
       col = c("steelblue", "red"), lty = c(1, 2), lwd = c(1, 2))

# -----------------------------------------------------------------------------
# Section 3: Detecting AR Changepoints using EnvCpt
# -----------------------------------------------------------------------------

cat("=== Section 3: Detecting AR Changepoints ===\n\n")

# Method 1: Using envcpt() function (fits all models)
cat("Method 1: Full EnvCpt analysis\n")
result_envcpt <- envcpt(simdata$data, verbose = FALSE)

# Display AIC values for different models
cat("\nModel comparison (AIC):\n")
aic_values <- AIC(result_envcpt)
for (i in seq_along(aic_values)) {
  if (!is.na(aic_values[i])) {
    cat(sprintf("  %s: %.2f\n", names(aic_values)[i], aic_values[i]))
  }
}

# Best model
best_model <- names(which.min(aic_values))
cat("\nBest model (lowest AIC):", best_model, "\n\n")

# Method 2: Using cpt.reg directly for AR(1) changepoints
cat("Method 2: Direct AR(1) changepoint detection\n")

n <- length(simdata$data)
ar1_matrix <- cbind(
  simdata$data[-1],           # Response
  rep(1, n - 1),              # Intercept
  simdata$data[-n]            # Lag 1
)

result_ar1 <- EnvCpt:::cpt.reg(
  data = ar1_matrix,
  method = "PELT",
  penalty = "MBIC",
  minseglen = 10
)

detected_cpts <- cpts(result_ar1)
detected_cpts <- detected_cpts[detected_cpts < n] + 1  # Adjust for lag

cat("Detected changepoints:", detected_cpts, "\n")
cat("True changepoints:", simdata$true_changepoints, "\n\n")

# Method 3: Using AMOC (At Most One Change)
cat("Method 3: AMOC (single changepoint)\n")

result_amoc <- EnvCpt:::cpt.reg(
  data = ar1_matrix,
  method = "AMOC",
  penalty = "MBIC",
  minseglen = 10
)

amoc_cpts <- cpts(result_amoc)
amoc_cpts <- amoc_cpts[amoc_cpts < n] + 1

cat("AMOC detected changepoint:", amoc_cpts, "\n")
cat("(AMOC only detects one changepoint, so it finds the strongest change)\n\n")

# -----------------------------------------------------------------------------
# Section 4: Comparing Different Penalties
# -----------------------------------------------------------------------------

cat("=== Section 4: Comparing Different Penalties ===\n\n")

penalties <- c("MBIC", "BIC", "SIC", "AIC")
penalty_results <- list()

for (pen in penalties) {
  result <- EnvCpt:::cpt.reg(
    data = ar1_matrix,
    method = "PELT",
    penalty = pen,
    minseglen = 10
  )

  cpts_detected <- cpts(result)
  cpts_detected <- cpts_detected[cpts_detected < n] + 1

  penalty_results[[pen]] <- cpts_detected
  cat(sprintf("%s: %d changepoints at %s\n",
              pen,
              length(cpts_detected),
              paste(cpts_detected, collapse = ", ")))
}

cat("\nNote: AIC typically detects more changepoints (lower penalty)\n")
cat("      MBIC is more conservative (higher penalty)\n\n")

# -----------------------------------------------------------------------------
# Section 5: AR(2) Changepoint Detection
# -----------------------------------------------------------------------------

cat("=== Section 5: AR(2) Changepoint Detection ===\n\n")

# Generate AR(2) data
generate_ar2_segment <- function(n, phi1, phi2, start_values = c(0, 0)) {
  x <- numeric(n)
  x[1:2] <- start_values
  for (t in 3:n) {
    x[t] <- phi1 * x[t-1] + phi2 * x[t-2] + rnorm(1)
  }
  x
}

# Three segments with different AR(2) coefficients
seg1 <- generate_ar2_segment(100, phi1 = 0.5, phi2 = 0.2)
seg2 <- generate_ar2_segment(100, phi1 = 0.1, phi2 = 0.6,
                              start_values = seg1[99:100])
seg3 <- generate_ar2_segment(100, phi1 = -0.3, phi2 = 0.3,
                              start_values = seg2[99:100])

ar2_data <- c(seg1, seg2, seg3)
n_ar2 <- length(ar2_data)

# Build AR(2) design matrix
ar2_matrix <- cbind(
  ar2_data[-(1:2)],           # Response: y[3:n]
  rep(1, n_ar2 - 2),          # Intercept
  ar2_data[-c(1, n_ar2)],     # Lag 1
  ar2_data[-c(n_ar2-1, n_ar2)] # Lag 2
)

result_ar2 <- EnvCpt:::cpt.reg(
  data = ar2_matrix,
  method = "PELT",
  penalty = "MBIC",
  minseglen = 10
)

ar2_cpts <- cpts(result_ar2)
ar2_cpts <- ar2_cpts[ar2_cpts < n_ar2] + 2  # Adjust for 2 lags

cat("AR(2) Changepoint Detection:\n")
cat("  True changepoints: 100, 200\n")
cat("  Detected changepoints:", ar2_cpts, "\n\n")

# Plot
plot(ar2_data, type = "l", main = "AR(2) Data with Changepoints",
     xlab = "Time", ylab = "Value", col = "darkorange")
abline(v = c(100, 200), col = "darkgreen", lty = 2, lwd = 2)
if (length(ar2_cpts) > 0) {
  abline(v = ar2_cpts, col = "red", lty = 1, lwd = 2)
}
legend("topright", c("Data", "True CP", "Detected CP"),
       col = c("darkorange", "darkgreen", "red"),
       lty = c(1, 2, 1), lwd = c(1, 2, 2))

# -----------------------------------------------------------------------------
# Section 6: Estimating Coefficients per Segment
# -----------------------------------------------------------------------------

cat("=== Section 6: Segment-wise Coefficient Estimation ===\n\n")

# Function to estimate AR coefficients for each segment
estimate_segment_ar <- function(data, changepoints, order = 1) {
  n <- length(data)
  all_cpts <- c(0, changepoints, n)
  n_segments <- length(all_cpts) - 1

  results <- list()

  for (i in seq_len(n_segments)) {
    start_idx <- all_cpts[i] + 1
    end_idx <- all_cpts[i + 1]

    segment_data <- data[start_idx:end_idx]

    if (length(segment_data) > order + 2) {
      fit <- tryCatch(
        arima(segment_data, order = c(order, 0, 0), method = "CSS-ML"),
        error = function(e) NULL
      )

      if (!is.null(fit)) {
        results[[i]] <- list(
          segment = i,
          start = start_idx,
          end = end_idx,
          length = length(segment_data),
          coefficients = fit$coef,
          sigma2 = fit$sigma2
        )
      }
    }
  }

  results
}

# Estimate for AR(1) data
cat("AR(1) Coefficient Estimates:\n")
cat("(True values: 0.3, 0.9, -0.5)\n\n")

ar1_estimates <- estimate_segment_ar(simdata$data, detected_cpts, order = 1)

for (seg in ar1_estimates) {
  cat(sprintf("Segment %d (t=%d to %d, n=%d):\n",
              seg$segment, seg$start, seg$end, seg$length))
  cat(sprintf("  ar1 = %.4f\n", seg$coefficients["ar1"]))
  cat(sprintf("  intercept = %.4f\n", seg$coefficients["intercept"]))
  cat("\n")
}

# -----------------------------------------------------------------------------
# Section 7: Visualization Summary
# -----------------------------------------------------------------------------

cat("=== Section 7: Summary Visualization ===\n\n")

# Create comprehensive plot
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

# Plot 1: Original data with changepoints
plot(simdata$data, type = "l", col = "steelblue", lwd = 1.5,
     main = "AR(1) Data with Detected Changepoints",
     xlab = "Time", ylab = "Value")
abline(v = simdata$true_changepoints, col = "darkgreen", lty = 2, lwd = 2)
abline(v = detected_cpts, col = "red", lty = 1, lwd = 2)
legend("topright", c("True CP", "Detected CP"),
       col = c("darkgreen", "red"), lty = c(2, 1), lwd = 2, cex = 0.8)

# Plot 2: ACF by segment
all_cpts <- c(0, detected_cpts, simdata$n)
colors <- c("blue", "orange", "purple", "green")[1:(length(all_cpts)-1)]

plot(1, type = "n", xlim = c(0, 15), ylim = c(-0.6, 1),
     main = "ACF by Segment", xlab = "Lag", ylab = "ACF")

for (i in 1:(length(all_cpts) - 1)) {
  seg_data <- simdata$data[(all_cpts[i]+1):all_cpts[i+1]]
  if (length(seg_data) > 10) {
    seg_acf <- acf(seg_data, plot = FALSE, lag.max = 15)
    lines(0:15, seg_acf$acf[1:16], col = colors[i], lwd = 2, type = "b", pch = 19)
  }
}
abline(h = 0, col = "gray", lty = 2)
legend("topright", paste("Segment", 1:(length(all_cpts)-1)),
       col = colors, lwd = 2, pch = 19, cex = 0.7)

# Plot 3: Coefficients across segments
coef_values <- sapply(ar1_estimates, function(x) x$coefficients["ar1"])
segments_idx <- sapply(ar1_estimates, function(x) (x$start + x$end) / 2)

true_coefs <- c(0.3, 0.9, -0.5)
true_positions <- c(50, 150, 250)

plot(segments_idx, coef_values, type = "b", pch = 19, col = "blue", lwd = 2,
     main = "AR(1) Coefficients by Segment",
     xlab = "Time", ylab = "phi (AR coefficient)",
     ylim = c(-0.8, 1.2))
points(true_positions, true_coefs, pch = 4, col = "red", cex = 2, lwd = 2)
legend("topright", c("Estimated", "True"), col = c("blue", "red"),
       pch = c(19, 4), lwd = 2, cex = 0.8)

# Plot 4: Detection summary
plot(1, type = "n", xlim = c(0, 10), ylim = c(0, 10),
     main = "Detection Summary", xlab = "", ylab = "", axes = FALSE)
box()

text(5, 9, "Detection Results", font = 2, cex = 1.2)
text(5, 7.5, paste("True changepoints:", paste(simdata$true_changepoints, collapse = ", ")))
text(5, 6, paste("Detected changepoints:", paste(detected_cpts, collapse = ", ")))
text(5, 4.5, sprintf("Detection error: +/- %.1f time points",
                      mean(abs(sort(detected_cpts) - sort(simdata$true_changepoints)))))
text(5, 3, sprintf("Number of segments: %d", length(ar1_estimates)))
text(5, 1.5, "Method: PELT with MBIC penalty", col = "gray40")

par(mfrow = c(1, 1))

cat("Demonstration complete.\n")
cat("Key takeaways:\n")
cat("1. AR changepoints are detected via regression on lagged values\n")
cat("2. PELT with MBIC provides good balance of sensitivity and specificity\n")
cat("3. Coefficient estimation per segment validates detection\n")
cat("4. Different penalties affect number of detected changepoints\n")
