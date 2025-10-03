#' Optimal Bandwidth Selection for Time Series
#' 
#' This package provides functions for selecting optimal bandwidths in time series
#' analysis using spectral estimation methods.
#' 
#' @name bandwidthSelection-package
#' @docType package
NULL

#' Calculate Optimal Bandwidth for Time Series
#' 
#' Uses spectral estimation methods to select optimal bandwidth for time series data.
#' The bn parameter is automatically selected using: min(mhatnew(y), floor(N^(1/3)))
#' 
#' @importFrom stats qnorm
#' @importFrom stats sd
#' @importFrom stats acf
#' @param y Time series data (vector, matrix, or list)
#' @param bn Bandwidth parameter. If NULL, will be automatically selected
#' 
#' @return A list containing bandwidth selection results
#' 
#' @export
#' 
#' @examples
#' # Example with AR(1) data
#' set.seed(123)
#' ar_data <- arima.sim(model = list(ar = 0.7), n = 1000)
#' result <- calculate_optimal_bandwidth(ar_data)
#' print(result)
#' 
#' # Example with white noise
#' white_noise <- rnorm(1000)
#' result2 <- calculate_optimal_bandwidth(white_noise)
#' print(result2)
calculate_optimal_bandwidth <- function(y, bn = NULL) {
   if (stats::is.ts(y)) {
    y <- as.vector(y)
  }
  
  # Input validation
  if (!is.vector(y) && !is.matrix(y) && !is.data.frame(y) && !is.list(y)) {
    stop("Input must be a vector, matrix, dataframe, or list")
  }

  
  # Determine data structure and sample size
  if (is.matrix(y) || is.data.frame(y)) {
    times <- nrow(y)
    N <- ncol(y)
    data_type <- "matrix"
  } else if (is.list(y)) {
    times <- length(y)
    N <- length(y[[1]])
    data_type <- "list"
  } else if (is.vector(y)) {
    times <- 1
    N <- length(y)
    data_type <- "vector"
  }
  
  # Automatically select bn if not provided
  if (is.null(bn)) {
    if (data_type == "vector") {
      y_vector <- as.numeric(y)
    } else if (data_type == "matrix" || data_type == "dataframe") {
      y_vector <- as.numeric(y[1, ])  # Use first series for bn selection
    } else if (data_type == "list") {
      y_vector <- as.numeric(y[[1]])  # Use first series for bn selection
    }
    
    mhat_value <- .mhatnew(y_vector)
    n13_value <- floor(N^(1/3))
    bn <- min(mhat_value, n13_value)
    
    message("Automatically selected bn = ", bn, 
            " (min(mhatnew = ", mhat_value, ", floor(N^(1/3)) = ", n13_value, "))")
  }
  
  if (bn <= 0 || bn >= N) {
    stop("Bandwidth parameter bn must be between 1 and N-1")
  }
  
  # Initialize results
  rd <- rep(0, times)
  rdor <- rep(0, times)
  
  # Process data
  if (times == 1) {
    # Single time series
    if (data_type == "vector") {
      X <- as.numeric(y)
    } else if (data_type == "matrix" || data_type == "dataframe") {
      X <- as.numeric(y[1, ])
    } else if (data_type == "list") {
      X <- as.numeric(y[[1]])
    }
    
    result <- .process_single_series(X, N, bn)
    rd <- result$rd
    rdor <- result$rdor
    
    results <- list(
      rd = rd,
      rdor = rdor,
      C1nmethod2 = result$C1nmethod2,
      H = result$H,
      H_n = result$H_n,
      n = N,
      bn = bn,
      bn_selection_method = "auto",
      mhatnew_value = if(exists("mhat_value")) mhat_value else NA,
      n13_value = if(exists("n13_value")) n13_value else NA,
      data_type = "single"
    )
    
  } else {
    # Multiple time series
    C1n_estimates <- rep(0, times)
    H_values <- rep(0, times)
    H_n_values <- rep(0, times)
    
    for (k in 1:times) {
      if (data_type == "matrix" || data_type == "dataframe") {
        X <- as.numeric(y[k, 1:N])
      } else if (data_type == "list") {
        X <- as.numeric(y[[k]][1:N])
      }
      
      result <- .process_single_series(X, N, bn)
      rd[k] <- result$rd
      rdor[k] <- result$rdor
      C1n_estimates[k] <- result$C1nmethod2
      H_values[k] <- result$H
      H_n_values[k] <- result$H_n
    }
    
    results <- list(
      rd = rd,
      rdor = rdor,
      C1n_estimates = C1n_estimates,
      H_values = H_values,
      H_n_values = H_n_values,
      n = N,
      bn = bn,
      bn_selection_method = ifelse(is.null(bn), "auto", "manual"),
      mhatnew_value = if(exists("mhat_value")) mhat_value else NA,
      n13_value = if(exists("n13_value")) n13_value else NA,
      data_type = "multiple",
      times = times
    )
  }
  
  class(results) <- "bandwidth_result"
  return(results)
}

#' Get Bandwidth Selection Information
#' 
#' Returns detailed information about how bandwidth parameters were selected
#' 
#' @param result Bandwidth result object from calculate_optimal_bandwidth
#' 
#' @return A list with bandwidth selection details
#' 
#' @export
#' 
#' @examples
#' data <- arima.sim(model = list(ar = 0.5), n = 500)
#' result <- calculate_optimal_bandwidth(data)
#' selection_info <- get_bn_selection_info(result)
#' print(selection_info)
get_bn_selection_info <- function(result) {
  if (!inherits(result, "bandwidth_result")) {
    stop("Input must be a bandwidth_result object")
  }
  
  info <- list(
    bn_used = result$bn,
    selection_method = result$bn_selection_method,
    sample_size = result$n,
    mhatnew_value = result$mhatnew_value,
    n13_value = result$n13_value
  )
  
  if (result$bn_selection_method == "auto") {
    info$formula <- "bn = min(mhatnew(y), floor(n^(1/3)))"
    info$calculation <- paste0("min(", result$mhatnew_value, ", ", result$n13_value, ")")
  } else {
    info$formula <- "bn manually specified by user"
  }
  
  return(info)
}

#' Print Method for Bandwidth Results
#' 
#' @param x Bandwidth result object
#' @param ... Additional arguments
#' 
#' @export
print.bandwidth_result <- function(x, ...) {
  cat("Bandwidth Selection Results\n")
  cat("===========================\n")
  cat("Sample size (n):", x$n, "\n")
  cat("Bandwidth parameter (bn):", x$bn, "\n")
  cat("bn selection method:", x$bn_selection_method, "\n")
  
  if (x$bn_selection_method == "auto") {
    cat("mhatnew value:", x$mhatnew_value, "\n")
    cat("floor(n^(1/3)) value:", x$n13_value, "\n")
  }
  
  if (x$data_type == "single") {
    cat("Data type: Single time series\n")
    cat("Integer bandwidth (rd):", x$rd, "\n")
    cat("Non-integer bandwidth (rdor):", round(x$rdor, 4), "\n")
    cat("C1n estimate:", round(x$C1nmethod2, 4), "\n")
    cat("Kernel bandwidth H:", round(x$H, 4), "\n")
    cat("H * n:", round(x$H_n, 2), "\n")
  } else {
    cat("Data type: Multiple time series (", x$times, " repetitions)\n")
    cat("Integer bandwidth (rd) - Mean:", round(mean(x$rd), 2), 
        "SD:", round(sd(x$rd), 2), "\n")
    cat("Non-integer bandwidth (rdor) - Mean:", round(mean(x$rdor), 2), 
        "SD:", round(sd(x$rdor), 2), "\n")
    cat("C1n estimates - Mean:", round(mean(x$C1n_estimates), 4), 
        "SD:", round(sd(x$C1n_estimates), 4), "\n")
    cat("Kernel bandwidth H - Mean:", round(mean(x$H_values), 4), 
        "SD:", round(sd(x$H_values), 4), "\n")
  }
}

# Internal helper functions (not exported)

.process_single_series <- function(X, n, bn) {
  # Calculate initial bandwidth using Politis-White method
  ln1 <- min(floor(n^(1/6)), .mhatnew(X))
  
  # Create the new series W[i] as specified
  W <- numeric(n - bn)
  for (i in 1:(n - bn)) {
    W[i] <- sum(X[i] * X[(i+1):(i+bn)])
  }
  
  # Perform kernel density estimation with plug-in bandwidth selector
  time_series_data <- W
  H <- ks::hpi(time_series_data)  # Compute the bandwidth using the plug-in selector
  
  # Create u values for integration
  u_vals <- seq(0, 1, length.out = 100)
  
  # Calculate spectral density estimates using H*n as the n parameter
  hat_f_vals <- sapply(u_vals, function(u) .hat_f_n_theta_0(u, X, H*n, bn))
  
  # Integrate the squared function over u using the trapezoidal rule
  f_vals_squared <- sapply(u_vals, function(u) .integrate_hat_f_n_theta_0_squared(u, X, H*n, bn))
  integral_result_squared <- .integrate_squared_function(u_vals, f_vals_squared)
  C1nmethod2 <- integral_result_squared
  
  # Calculate optimal bandwidth
  d <- .nbandselectspec(X, C1nmethod2, cut = floor(length(X)^(1/6)))
  dor <- .nbandselectspecor(X, C1nmethod2, cut = floor(length(X)^(1/6)))
  
  return(list(rd = d, rdor = dor, C1nmethod2 = C1nmethod2, H = H, H_n = H*n))
}

.mhatnew <- function(data, Kn = NULL, mmax = NULL, Bmax = NULL, c = NULL) {
  data <- data.frame(data)
  n <- nrow(data)
  k <- ncol(data)
  
  if (is.null(Kn)) Kn <- max(5, ceiling(log10(n)))
  if (is.null(mmax)) mmax <- ceiling(sqrt(n)) + Kn
  if (is.null(Bmax)) Bmax <- ceiling(min(3 * sqrt(n), n / 3))
  if (is.null(c)) c <- qnorm(0.975)
  
  for (i in 1:k) {
    rho.k <- acf(data[, i], lag.max = mmax, type = "correlation", plot = FALSE)$acf[-1]
    rho.k.crit <- c * sqrt(log10(n) / n)
    num.insignificant <- sapply(1:(mmax - Kn + 1), function(j) {
      sum((abs(rho.k) < rho.k.crit)[j:(j + Kn - 1)])
    })
    
    if (any(num.insignificant == Kn)) {
      mhat <- which(num.insignificant == Kn)[1]
    } else {
      if (any(abs(rho.k) > rho.k.crit)) {
        lag.sig <- which(abs(rho.k) > rho.k.crit)
        k.sig <- length(lag.sig)
        if (k.sig == 1) {
          mhat <- lag.sig
        } else {
          mhat <- max(lag.sig)
        }
      } else {
        mhat <- 1
      }
    }
  }
  return(mhat)
}

.nbandselectspec <- function(x, C1nmethod2, cut = floor(length(x)^(1/6))) {
  a1 <- C1nmethod2
  a2 <- .nbias(x, cut = cut)
  return(max(floor((2 * a2^2 / a1 * length(x))^(1/3)), 1))
}

.nbandselectspecor <- function(x, C1nmethod2, cut = floor(length(x)^(1/6))) {
  a1 <- C1nmethod2
  a2 <- .nbias(x, cut = cut)
  return(max((2 * a2^2 / a1 * length(x))^(1/3), 1))
}

.nbias <- function(x, cut = floor(length(x)^(1/6))) {
  sequ <- .blksum(x, cut)
  l <- length(sequ)
  s1 <- sequ[1:(l - 2 * cut)]
  s2 <- sequ[(1 + cut):(l - cut)]
  s3 <- sequ[(1 + 2 * cut):(l)]
  return(2 * mean((s1) * (s2 - s3)))
}

.blksum <- function(x, m) {
  l = length(x)
  y <- c(0, cumsum(x))
  return(y[(m + 1):(l + 1)] - y[1:(l - m + 1)])
}

.hat_f_n_theta_0 <- function(u, X, n, B_n) {
  sum_val <- 0
  for (k in -B_n:B_n) {
    r_uk <- .hat_r(u, k, X, n)
    a_k_Bn <- .a(k / B_n)
    sum_val <- sum_val + r_uk * 1
  }
  result <- sum_val
  return(result)
}

.hat_r <- function(u, k, X, n) {
  N <- length(X)
  uN <- floor(u * N)
  sum_val <- 0
  for (i in 1:N) {
    tau_i <- .tau((i - uN) / n)
    tau_i_k <- .tau((i + k - uN) / n)
    if ((i + k) <= N && (i + k) > 0) {
      sum_val <- sum_val + tau_i * tau_i_k * X[i] * X[i + k]
    }
  }
  result <- sum_val / n
  return(result)
}

.integrate_hat_f_n_theta_0_squared <- function(u, X, n, B_n) {
  f_val <- .hat_f_n_theta_0(u, X, n, B_n)
  return((4 / 3) * f_val^2)
}

.integrate_squared_function <- function(u_vals, f_vals_squared) {
  sum_val <- 0
  for (i in 1:(length(u_vals) - 1)) {
    sum_val <- sum_val + (f_vals_squared[i] + f_vals_squared[i + 1]) * (u_vals[i + 1] - u_vals[i]) / 2
  }
  return(sum_val)
}

.a <- function(x) {
  return(ifelse(abs(x) <= 1, (1 - abs(x)^3)^3, 0))
}

.tau <- function(x) {
  return(ifelse(abs(x) <= 0.5, (sqrt(30) / 4) * (1 - 4 * x^2), 0))
}
