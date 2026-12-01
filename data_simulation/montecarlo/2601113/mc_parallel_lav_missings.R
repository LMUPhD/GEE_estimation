library(parallel)

# ==============================================================================
# Monte Carlo simulation: 3-dimensional ordinal CFA / GRM
# Estimators: WLSMV, PML, GEE
# ==============================================================================

mc_reps <- 1000

# ------------------------------------------------------------------------------
# Model dimensions
# ------------------------------------------------------------------------------

J <- 12          # Number of items
K <- 4           # Categories: 0, 1, 2, 3 #six cat takes too long
D <- 3           # Number of latent variables

estimators <- c("wls", "pml", "gee")

lavaan_model <- "
  F1 =~ i1 + i2 + i3 + i4
  F2 =~ i5 + i6 + i7 + i8
  F3 =~ i9 + i10 + i11 + i12
"

# ------------------------------------------------------------------------------
# True population parameters
# ------------------------------------------------------------------------------

Sigma_true <- matrix(
  c(1.00, 0.35, 0.25,
    0.35, 1.00, 0.40,
    0.25, 0.40, 1.00),
  nrow = D,
  byrow = TRUE
)

# GRM discriminations
a_true <- matrix(0, nrow = J, ncol = D)

items_per_factor <- J / D

a_true[1:items_per_factor, 1] <-
  runif(items_per_factor, 0.8, 1.6)

a_true[(items_per_factor + 1):(2 * items_per_factor), 2] <-
  runif(items_per_factor, 0.8, 1.6)

a_true[(2 * items_per_factor + 1):J, 3] <-
  runif(items_per_factor, 0.8, 1.6)

# GRM threshold parameters
b_true <- matrix(
  rep(c(-1.00, 0.00, 1.00), J), #6 cat: c(-1.50, -0.70, 0.00, 0.70, 1.50)
  nrow = J,
  byrow = TRUE
)

# Item-specific threshold perturbations
set.seed(123)

b_true <- b_true +
  matrix(
    rnorm(J * (K - 1), mean = 0, sd = 0.15),
    nrow = J
  )

b_true <- t(apply(b_true, 1, sort))

# Convert GRM parameters to lavaan's probit parameterization
Lambda_true <- a_true / sqrt(1 + a_true^2)

tau_true <- b_true / sqrt(
  1 + rowSums(a_true^2)
)

# ------------------------------------------------------------------------------
# Construct lavaan population model for simulateData()
# ------------------------------------------------------------------------------

make_population_model <- function(Lambda, tau, Sigma) {

  n_items <- nrow(Lambda)
  n_factors <- ncol(Lambda)

  syntax <- character(0)

  # Measurement model
  for (d in seq_len(n_factors)) {

    items <- which(Lambda[, d] != 0)

    syntax <- c(
      syntax,
      sprintf(
        "F%d =~ %s",
        d,
        paste(
          sprintf("%.10f*i%d", Lambda[items, d], items),
          collapse = " + "
        )
      )
    )
  }

  # Factor variances
  for (d in seq_len(n_factors)) {

    syntax <- c(
      syntax,
      sprintf("F%d ~~ 1*F%d", d, d)
    )
  }

  # Factor covariances
  if (n_factors > 1) {

    for (d1 in seq_len(n_factors - 1)) {

      for (d2 in (d1 + 1):n_factors) {

        syntax <- c(
          syntax,
          sprintf(
            "F%d ~~ %.10f*F%d",
            d1,
            Sigma[d1, d2],
            d2
          )
        )
      }
    }
  }

  # Thresholds
  for (j in seq_len(n_items)) {

    syntax <- c(
      syntax,
      sprintf(
        "i%d | %s",
        j,
        paste(
          sprintf("%.10f*t%d", tau[j, ], seq_len(ncol(tau))),
          collapse = " + "
        )
      )
    )
  }

  paste(syntax, collapse = "\n")
}

population_model <- make_population_model(
  Lambda = Lambda_true,
  tau = tau_true,
  Sigma = Sigma_true
)

# ------------------------------------------------------------------------------
# True parameters in lavaan's probit parameterization
# ------------------------------------------------------------------------------

get_true_params_probit <- function(
    Lambda_true,
    tau_true,
    Sigma_true
) {

  c(

    # Factor loadings
    setNames(
      c(
        Lambda_true[1:4, 1],
        Lambda_true[5:8, 2],
        Lambda_true[9:12, 3]
      ),
      c(
        paste0("F1=~i", 1:4),
        paste0("F2=~i", 5:8),
        paste0("F3=~i", 9:12)
      )
    ),

    # Thresholds
    setNames(
      as.vector(t(tau_true)),
      paste0(
        rep(paste0("i", 1:J), each = K - 1),
        "|t",
        rep(seq_len(K - 1), times = J)
      )
    ),

    # Factor covariances
    c(
      "F1~~F2" = Sigma_true[1, 2],
      "F1~~F3" = Sigma_true[1, 3],
      "F2~~F3" = Sigma_true[2, 3]
    )
  )
}

true_params <- get_true_params_probit(
  Lambda_true = Lambda_true,
  tau_true = tau_true,
  Sigma_true = Sigma_true
)

n_params <- length(true_params)

# ------------------------------------------------------------------------------
# Helper functions used on the workers
# ------------------------------------------------------------------------------

# Generate one dataset
generate_data <- function(n, population_model, miss_rate = 0) {

  Data <- lavaan::simulateData(
    model = population_model,
    sample.nobs = n
  )

  # MCAR: every cell is missing independently with probability miss_rate
  Data[matrix(runif(n * ncol(Data)) < miss_rate, n)] <- NA
  Data
}

# Fit WLSMV or PML
fit_lavaan_model <- function(
    model,
    data,
    estimator
) {

  result <- list(
    success = FALSE,
    est = NULL,
    se = NULL,
    time = NULL
  )

  tryCatch(

    withCallingHandlers({

      fit <- lavaan::sem(
        model = model,
        data = data,
        estimator = estimator,
        ordered = TRUE,
        std.lv = TRUE,
        missing = if (estimator == "PML") "available.cases" else "pairwise"
      )

      if (!isTRUE(fit@optim$converged)) {
        return(result)
      }

      free <- fit@ParTable$free > 0L

      est <- fit@Fit@est[free]
      names(est) <- names(coef(fit))

      se <- fit@Fit@se[free]
      names(se) <- names(coef(fit))

      result$success <- TRUE
      result$est <- est
      result$se <- se
      result$time <- fit@timing$total

    },

    warning = function(w) {

      warn_msg <- conditionMessage(w)

      if (grepl(
        "the optimizer warns that a solution has NOT been found!",
        warn_msg,
        ignore.case = TRUE
      )) {
        result$success <- FALSE
      }
    }),

    error = function(e) {
      result$success <- FALSE
    }
  )

  result
}

# Fit GEE
fit_gee_model <- function(
    model,
    data
) {

  result <- list(
    success = FALSE,
    est = NULL,
    se = NULL,
    time = NULL
  )

  tryCatch({

    fit <- fit_GEE(
      model = model,
      Data = data,
      diagonal_weight = TRUE,
      std.lv = TRUE,
      verbose = FALSE
    )

    result$success <- TRUE
    result$est <- fit[["estimates"]][["estimates"]]
    result$se <- fit[["estimates"]][["se"]]
    result$time <- fit[["fitting_process"]][["est_time"]]

  },

  error = function(e) {
    result$success <- FALSE
  })

  result
}

# ------------------------------------------------------------------------------
# Process one Monte Carlo replication
# ------------------------------------------------------------------------------

process_iteration <- function(
    i,
    mc_n,
    population_model,
    lavaan_model,
    miss_rate = 0
) {

  Data <- generate_data(
    n = mc_n,
    population_model = population_model,
    miss_rate = miss_rate
  )

  list(

    wls = fit_lavaan_model(
      model = lavaan_model,
      data = Data,
      estimator = "WLSMV"
    ),

    pml = fit_lavaan_model(
      model = lavaan_model,
      data = Data,
      estimator = "PML"
    ),

    gee = fit_gee_model(
      model = lavaan_model,
      data = Data
    )
  )
}

# ------------------------------------------------------------------------------
# Initialize empty result structure
# ------------------------------------------------------------------------------

empty_estimator_result <- function(mc_reps) {

  list(
    errors = 0,
    success = 0,
    results = vector("list", mc_reps),
    estimates = NULL,
    std_errors = NULL,
    times = NULL,
    bias = NULL,
    bias_se = NULL,
    rmse = NULL,
    coverage = NULL,
    convergence_rate = NULL
  )
}

initialize_mc_results <- function(estimators, mc_reps) {
  
  setNames(
    replicate(
      length(estimators),
      empty_estimator_result(mc_reps),
      simplify = FALSE
    ),
    estimators
  )
}

# ------------------------------------------------------------------------------
# Aggregate results for one estimator
# ------------------------------------------------------------------------------

aggregate_estimator <- function(
    mc_results,
    mc_results_list,
    estimator,
    true_params,
    mc_reps
) {

  n_params <- length(true_params)

  est_matrix <- matrix(
    NA_real_,
    nrow = mc_reps,
    ncol = n_params,
    dimnames = list(
      NULL,
      names(true_params)
    )
  )

  se_matrix <- matrix(
    NA_real_,
    nrow = mc_reps,
    ncol = n_params,
    dimnames = list(
      NULL,
      names(true_params)
    )
  )

  time_vector <- rep(NA_real_, mc_reps)

  for (i in seq_len(mc_reps)) {

    res <- mc_results_list[[i]][[estimator]]

    if (!isTRUE(res$success)) {

      mc_results[[estimator]]$errors <-
        mc_results[[estimator]]$errors + 1

      # Preserve the original list length while leaving
      # failed replications as NULL.
      mc_results[[estimator]]$results[i] <- list(NULL)

      next
    }

    mc_results[[estimator]]$success <-
      mc_results[[estimator]]$success + 1

    mc_results[[estimator]]$results[[i]] <- list(
      res$est,
      res$se,
      res$time
    )

    # Estimates
    if (!is.null(res$est) && length(res$est) > 0) {

      common <- intersect(
        names(res$est),
        names(true_params)
      )

      if (length(common) > 0) {

        idx <- match(
          common,
          names(true_params)
        )

        est_matrix[i, idx] <-
          res$est[common]
      }
    }

    # Standard errors
    if (!is.null(res$se) && length(res$se) > 0) {

      common <- intersect(
        names(res$se),
        names(true_params)
      )

      if (length(common) > 0) {

        idx <- match(
          common,
          names(true_params)
        )

        se_matrix[i, idx] <-
          res$se[common]
      }
    }

    time_vector[i] <- res$time
  }

  mc_results[[estimator]]$estimates <- est_matrix
  mc_results[[estimator]]$std_errors <- se_matrix
  mc_results[[estimator]]$times <- time_vector

  mc_results
}

# ------------------------------------------------------------------------------
# Compute Monte Carlo performance measures
# ------------------------------------------------------------------------------

compute_metrics <- function(
    est_matrix,
    se_matrix,
    true_params
) {

  metric_names <- names(true_params)

  bias <- setNames(
    rep(NA_real_, length(true_params)),
    metric_names
  )

  bias_se <- setNames(
    rep(NA_real_, length(true_params)),
    metric_names
  )

  rmse <- setNames(
    rep(NA_real_, length(true_params)),
    metric_names
  )

  coverage <- setNames(
    rep(NA_real_, length(true_params)),
    metric_names
  )

  for (j in seq_along(true_params)) {

    ok <- !is.na(est_matrix[, j]) &
      !is.na(se_matrix[, j])

    est <- est_matrix[ok, j]
    se <- se_matrix[ok, j]

    if (!length(est)) {
      next
    }

    true <- true_params[j]

    bias[j] <- mean(est - true)

    empirical_sd <- sd(est)

    if (is.finite(empirical_sd) && empirical_sd > 0) {

      bias_se[j] <-
        (mean(se) - empirical_sd) / empirical_sd
    }

    rmse[j] <-
      sqrt(mean((est - true)^2))

    coverage[j] <-
      mean(
        est - 1.96 * se <= true &
          est + 1.96 * se >= true
      )
  }

  list(
    bias = bias,
    bias_se = bias_se,
    rmse = rmse,
    coverage = coverage,
    convergence_rate =
      mean(rowSums(!is.na(est_matrix)) > 0)
  )
}

# ------------------------------------------------------------------------------
# Add performance metrics for all estimators
# ------------------------------------------------------------------------------

add_metrics <- function(
    mc_results,
    estimators,
    true_params
) {

  for (estimator in estimators) {

    metrics <- compute_metrics(
      est_matrix = mc_results[[estimator]]$estimates,
      se_matrix = mc_results[[estimator]]$std_errors,
      true_params = true_params
    )

    mc_results[[estimator]]$bias <-
      metrics$bias

    mc_results[[estimator]]$bias_se <-
      metrics$bias_se

    mc_results[[estimator]]$rmse <-
      metrics$rmse

    mc_results[[estimator]]$coverage <-
      metrics$coverage

    mc_results[[estimator]]$convergence_rate <-
      metrics$convergence_rate
  }

  mc_results
}

# ==============================================================================
# Monte Carlo loop
# ==============================================================================







sample_sizes <- c(2000, 1500, 1000, 900, 700, 500)
miss_rates   <- c(0.1, 0.2, 0.3, 0.4)

# one scenario per combination of sample size and missing rate
scenarios <- expand.grid(n = sample_sizes, miss = miss_rates)

montecarlo_results <- vector(
  "list",
  nrow(scenarios)
)

names(montecarlo_results) <-
  paste0("mc_results_", scenarios$n, "_miss", scenarios$miss)

# ------------------------------------------------------------------------------
# Create cluster once and reuse it for all sample sizes
# ------------------------------------------------------------------------------

n_cores <- max(1, detectCores() - 1)

cl <- makeCluster(n_cores)

# Make sure the cluster is stopped if an unexpected error occurs
on.exit(stopCluster(cl), add = TRUE)

# Load packages / source GEE implementation on workers
clusterEvalQ(cl, {

  library(lavaan)

  source("rcpp/apply_GEE_rcpp.R")

  NULL
})

# Export functions and fixed objects needed by the workers
clusterExport(
  cl,
  varlist = c(
    "lavaan_model",
    "population_model",
    "J",
    "K",
    "D",
    "mc_reps",
    "a_true",
    "b_true",
    "Lambda_true",
    "tau_true",
    "Sigma_true",
    "generate_data",
    "fit_lavaan_model",
    "fit_gee_model",
    "process_iteration"
  ),
  envir = .GlobalEnv
)

# ------------------------------------------------------------------------------
# Run simulation for each sample size
# ------------------------------------------------------------------------------

for (h in seq_len(nrow(scenarios))) {

  mc_n      <- scenarios$n[h]
  miss_rate <- scenarios$miss[h]

  cat(
    "\n============================================================\n"
  )

  cat(
    "Starting Monte Carlo simulation for n =",
    mc_n,
    ", missing rate =",
    miss_rate,
    "\n"
  )

  cat(
    "============================================================\n"
  )

  # Reset the random-number streams for reproducibility.
  # This preserves the original behavior of using seed 123
  # separately for each sample size.
  clusterSetRNGStream(
    cl,
    iseed = 123
  )

  # Run parallel processing
  start_time <- Sys.time()

  mc_results_list <- parLapply(
    cl,
    X = seq_len(mc_reps),
    fun = process_iteration,
    mc_n = mc_n,
    population_model = population_model,
    lavaan_model = lavaan_model,
    miss_rate = miss_rate
  )

  end_time <- Sys.time()

  cat(
    "n =",
    mc_n,
    ": Parallel processing completed in",
    difftime(
      end_time,
      start_time,
      units = "mins"
    ),
    "minutes\n"
  )

  # --------------------------------------------------------------------------
  # Initialize aggregate result object
  # --------------------------------------------------------------------------

  mc_results <- initialize_mc_results(
    estimators = estimators,
    mc_reps = mc_reps
  )

  # --------------------------------------------------------------------------
  # Aggregate results for all estimators
  # --------------------------------------------------------------------------

  for (estimator in estimators) {

    mc_results <- aggregate_estimator(
      mc_results = mc_results,
      mc_results_list = mc_results_list,
      estimator = estimator,
      true_params = true_params,
      mc_reps = mc_reps
    )
  }

  # --------------------------------------------------------------------------
  # Compute bias, RMSE, SE bias and coverage
  # --------------------------------------------------------------------------

  mc_results <- add_metrics(
    mc_results = mc_results,
    estimators = estimators,
    true_params = true_params
  )

  # --------------------------------------------------------------------------
  # Store results
  # --------------------------------------------------------------------------

  montecarlo_results[[h]] <- mc_results

  cat(
    "Finished n =",
    mc_n,
    "\n"
  )

  cat(
    "Convergence rates:\n"
  )

  for (estimator in estimators) {

    cat(
      "  ",
      estimator,
      ":",
      mc_results[[estimator]]$convergence_rate,
      "\n",
      sep = ""
    )
  }
}

# ------------------------------------------------------------------------------
# Stop cluster
# ------------------------------------------------------------------------------

stopCluster(cl)

# Prevent the on.exit() handler from attempting to stop it again
cl <- NULL

# ------------------------------------------------------------------------------
# Save results
# ------------------------------------------------------------------------------

save(
  montecarlo_results,
  file = "data_simulation/montecarlo/mc_WLSMV_PML_GEE_missing.RData"
)

cat(
  "\nMonte Carlo simulation completed.\n",
  "Results saved to:\n",
  "data_simulation/montecarlo/mc_WLSMV_PML_GEE_missing.RData\n"
)
