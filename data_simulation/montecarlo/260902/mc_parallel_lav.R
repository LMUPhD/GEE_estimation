library(parallel)

mc_reps <- 1000  # Number of Monte Carlo replications

################################################################################
###3 dim model

J <- 12          # Number of items
K <- 6           # Categories: 0, 1, 2, 3, 4, 5
D <- 3           # Number of latent variables

# Define lavaan model
lavaan_model <- "
  F1 =~ i1 + i2 + i3 + i4 
  F2 =~ i5 + i6 + i7 + i8
  F3 =~ i9 + i10 + i11 + i12
"

# Predefine true parameters (fixed across all replications)
# Correlation/covariance matrix for the three latent dimensions
Sigma_true <- matrix(
  c(1.00, 0.35, 0.25,
    0.35, 1.00, 0.40,
    0.25, 0.40, 1.00),
  nrow = D, byrow = TRUE
)

# ------------------------------------------------------------
# True parameters on the PROBIT GRM scale
# ------------------------------------------------------------

# GRM discriminations
a_true <- matrix(0, nrow = J, ncol = D)

a_true[1:(J/3), 1] <- runif(J/3, 0.8, 1.6)
a_true[((J/3)+1):((J/3)*2), 2] <- runif(J/3, 0.8, 1.6)
a_true[((J/3)*2+1):J, 3] <- runif(J/3, 0.8, 1.6)


# GRM threshold parameters
b_true <- matrix(
  rep(c(-1.50, -0.70, 0.00, 0.70, 1.50), J),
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


Lambda_true <- a_true / sqrt(1 + a_true^2)

tau_true <- b_true / sqrt(
  1 + rowSums(a_true^2)
)

# ------------------------------------------------------------
# Construct lavaan population model for simulateData()
# ------------------------------------------------------------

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
  
  # Factor variances and covariances
  for (d in seq_len(n_factors)) {
    syntax <- c(
      syntax,
      sprintf("F%d ~~ 1*F%d", d, d)
    )
  }
  
  for (d1 in seq_len(n_factors - 1)) {
    for (d2 in (d1 + 1):n_factors) {
      
      syntax <- c(
        syntax,
        sprintf(
          "F%d ~~ %.10f*F%d",
          d1, Sigma[d1, d2], d2
        )
      )
    }
  }
  
  #thresholds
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
  Lambda_true,
  tau_true,
  Sigma_true
)

# ------------------------------------------------------------
# True parameters in lavaan's probit parameterization
# ------------------------------------------------------------

get_true_params_probit <- function(
    Lambda_true,
    tau_true,
    Sigma_true
) {
  
  c(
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
    
    setNames(
      as.vector(t(tau_true)),
      paste0(
        rep(paste0("i", 1:J), each = K - 1),
        "|t",
        rep(1:(K - 1), times = J)
      )
    ),
    
    c(
      "F1~~F2" = Sigma_true[1, 2],
      "F1~~F3" = Sigma_true[1, 3],
      "F2~~F3" = Sigma_true[2, 3]
    )
  )
}


# Get true parameters once
true_params <- get_true_params_probit(
  Lambda_true = Lambda_true,
  tau_true = tau_true,
  Sigma_true = Sigma_true
)

n_params <- length(true_params)


################################################################################
# loop over mc_n
# Detect number of cores (leave one free for system)

montecarlo_results <- list(); h = 1
for(mc_n in c(2000,1500,1000,900,700,500,300,200,100,50,20)){ 


  n_cores <- detectCores() - 1
  
  # Create cluster
  cl <- makeCluster(n_cores)
  
  # Set random seed for reproducibility across workers (for data generation only)
  clusterSetRNGStream(cl, iseed = 123)
  
  # Export required objects to cluster (fixed parameters + model)
  clusterExport(cl, c(
    "lavaan_model",
    "population_model",
    "J", "K", "D",
    "mc_reps", "mc_n",
    "a_true", "b_true",
    "Lambda_true", "tau_true",
    "Sigma_true"
  ))
  # Load required packages and define data generation on each worker
  # ------------------------------------------------------------
  # Load required packages and define data generation
  # on each worker
  # ------------------------------------------------------------
  
  clusterEvalQ(cl, {
    
    library(lavaan)
    
    source("rcpp/apply_GEE_rcpp.R")
    
    generate_data <- function(rep_num) {
      
      lavaan::simulateData(
        model = population_model,
        sample.nobs = mc_n
      )
    }
  })
  
  # Define function to process one iteration (generates data + fits models)
  process_iteration <- function(i) {
    # Generate data for this iteration using fixed parameters
    Data <- generate_data(i)
    
    # Initialize results for this iteration
    iter_result <- list(
      wls = list(
        success = FALSE,
        est = NULL,
        se = NULL,
        time = NULL
      ),
      gee = list(
        success = FALSE,
        est = NULL,
        se = NULL,
        time = NULL
      )
    )
    
    ########## WLS / WLSMV approach
    # WLS fitting with error handling
    tryCatch({
      withCallingHandlers({
        fit_wls <- lavaan::sem(lavaan_model, data = Data, estimator = "WLSMV", 
                               ordered = TRUE, std.lv = TRUE, bad.marker.crit = 0)
        
        if (fit_wls@optim$converged == FALSE) {
          iter_result$wls$success <- FALSE
        } else {
          
          est_wls <- fit_wls@Fit@est[which(fit_wls@ParTable$free > 0L)]
          names(est_wls) <- names(coef(fit_wls))
          se_wls <- fit_wls@Fit@se[which(fit_wls@ParTable$free > 0L)]
          names(se_wls) <- names(coef(fit_wls))
          time_wls <- fit_wls@timing$total
          
          iter_result$wls$success <- TRUE
          iter_result$wls$est <- est_wls
          iter_result$wls$se <- se_wls
          iter_result$wls$time <- time_wls}
        
      }, warning = function(w) {
        warn_msg <- conditionMessage(w)
        if (grepl("the optimizer warns that a solution has NOT been found!", warn_msg, ignore.case = TRUE)) {
          iter_result$wls$success <- FALSE
        } 
      })
    }, error = function(e) {
      iter_result$wls$success <- FALSE
      NULL
    })
    
    
    
    ############ GEE approach
    gee_error <- NULL
    
    # GEE fitting with error handling
    tryCatch({
      withCallingHandlers({
        fit_gee <- fit_GEE(model = lavaan_model, Data = Data, diagonal_weight = TRUE, std.lv = TRUE, verbose = FALSE)
        est_gee <- fit_gee[["estimates"]][["estimates"]]
        se_gee <- fit_gee[["estimates"]][["se"]]
        time_gee <- fit_gee[["fitting_process"]][["est_time"]]
        
        iter_result$gee$success <- TRUE
        iter_result$gee$est <- est_gee
        iter_result$gee$se <- se_gee
        iter_result$gee$time <- time_gee
        
      })
    }, error = function(e) {
      iter_result$gee$success <- FALSE
      NULL
    })
    
    return(iter_result)
  }
  
  
  
  
  
  
  
  
  ################################################################################
  # Run parallel processing
  start_time <- Sys.time()
  
  # Use parLapply for parallel processing
  mc_results_list <- parLapply(cl, 1:mc_reps, process_iteration)
  
  end_time <- Sys.time()
  cat("Iteration", h, ": Parallel processing completed in", difftime(end_time, start_time, units = "mins"), "minutes\n")
  
  # Stop cluster
  stopCluster(cl)
  
  
  
  
  
  
  
  
  
  
  ################################################################################
  # Aggregate results into the original structure with additional fields
  mc_results <- list(
    wls = list(
      errors = 0,
      success = 0,
      results = vector("list", mc_reps),
      estimates = NULL,      # Will store all estimates as matrix
      std_errors = NULL,     # Will store all standard errors as matrix
      times = NULL,          # Will store all computation times
      bias = NULL,           # Will store bias for each parameter
      bias_se = NULL,        # Will store bias for standard errors
      rmse = NULL,           # Will store RMSE for each parameter
      coverage = NULL        # Will store coverage rates for each parameter
    ),
    gee = list(
      errors = 0,
      success = 0,
      results = vector("list", mc_reps),
      estimates = NULL,
      std_errors = NULL,
      times = NULL,
      bias = NULL,
      bias_se = NULL,
      rmse = NULL,
      coverage = NULL
    )
  )
  
  
  
 
  # Initialize matrices to store results
  wls_est_matrix <- matrix(NA_real_, nrow = mc_reps, ncol = n_params)
  wls_se_matrix  <- matrix(NA_real_, nrow = mc_reps, ncol = n_params)
  wls_time_vector <- rep(NA_real_, mc_reps)
  
  gee_est_matrix <- matrix(NA_real_, nrow = mc_reps, ncol = n_params)
  gee_se_matrix  <- matrix(NA_real_, nrow = mc_reps, ncol = n_params)
  gee_time_vector <- rep(NA_real_, mc_reps)
  
  
  # Populate aggregated results
  for (i in seq_len(mc_reps)) {
    iter_res <- mc_results_list[[i]]
    
    # WLS
    if (isTRUE(iter_res$wls$success)) {
      mc_results$wls$success <- mc_results$wls$success + 1
      mc_results$wls$results[[i]] <- list(
        iter_res$wls$est,
        iter_res$wls$se,
        iter_res$wls$time
      )
      
      if (!is.null(iter_res$wls$est)) {
        common_est <- intersect( names(iter_res$wls$est), names(true_params))

        if (length(common_est) > 0) {
          idx <- match( common_est, names(true_params))
          wls_est_matrix[i, idx] <- iter_res$wls$est[common_est]
        }
      }
      
      if (!is.null(iter_res$wls$se) &&
          length(iter_res$wls$se) > 0) {
        common_se <- intersect( names(iter_res$wls$se), names(true_params))
        
        if (length(common_se) > 0) {
          idx <- match( common_se, names(true_params))
          wls_se_matrix[i, idx] <- iter_res$wls$se[common_se]
        }
      }
      wls_time_vector[i] <- iter_res$wls$time
  
    } else {
      mc_results$wls$errors <- mc_results$wls$errors + 1
      mc_results$wls$results[[i]] <- NULL
    }
    
    # GEE

    if (isTRUE(iter_res$gee$success)) {
      mc_results$gee$success <- mc_results$gee$success + 1
      mc_results$gee$results[[i]] <- list(
        iter_res$gee$est,
        iter_res$gee$se,
        iter_res$gee$time
      )
      
      if (!is.null(iter_res$gee$est) &&
          length(iter_res$gee$est) > 0) {
        common_est <- intersect( names(iter_res$gee$est), names(true_params))
        
        if (length(common_est) > 0) {
          idx <- match( common_est, names(true_params))
          gee_est_matrix[i, idx] <-
            iter_res$gee$est[common_est]
        }
      }
      # SEs can occasionally be missing even though estimation
      # itself succeeded. In that case simply leave the SE row
      # as NA.
      
      if (!is.null(iter_res$gee$se) &&
          length(iter_res$gee$se) > 0) {
        common_se <- intersect( names(iter_res$gee$se), names(true_params))
        
        if (length(common_se) > 0) {
          idx <- match( common_se, names(true_params))
          gee_se_matrix[i, idx] <- iter_res$gee$se[common_se]
        }
      }
      gee_time_vector[i] <- iter_res$gee$time
      
    } else {
      mc_results$gee$errors <- mc_results$gee$errors + 1
      mc_results$gee$results[[i]] <- NULL
    }
  }
  
  # Store matrices in mc_results
  mc_results$wls$estimates <- wls_est_matrix
  mc_results$wls$std_errors <- wls_se_matrix
  mc_results$wls$times <- wls_time_vector
  
  mc_results$gee$estimates <- gee_est_matrix
  mc_results$gee$std_errors <- gee_se_matrix
  mc_results$gee$times <- gee_time_vector
  
  # Compute bias and other metrics in one go
  compute_metrics <- function(
    est_matrix,
    se_matrix,
    true_params
  ) {
    
    bias <- rmse <- bias_se <- coverage <-
      setNames(rep(NA_real_, length(true_params)),
               names(true_params))
    
    for (j in seq_along(true_params)) {
      
      ok <- !is.na(est_matrix[, j]) &
        !is.na(se_matrix[, j])
      
      est <- est_matrix[ok, j]
      se  <- se_matrix[ok, j]
      
      if (!length(est))
        next
      
      true <- true_params[j]
      
      bias[j] <- mean(est - true)
      
      empirical_sd <- sd(est)
      
      if (empirical_sd > 0) {
        bias_se[j] <-
          (mean(se) - empirical_sd) / empirical_sd
      }
      
      rmse[j] <- sqrt(mean((est - true)^2))
      
      coverage[j] <- mean(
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
  
  # Compute metrics for WLS
  wls_metrics <- compute_metrics(
    mc_results$wls$estimates,
    mc_results$wls$std_errors,
    true_params
  )
  
  mc_results$wls$bias <- wls_metrics$bias
  mc_results$wls$bias_se <- wls_metrics$bias_se
  mc_results$wls$rmse <- wls_metrics$rmse
  mc_results$wls$coverage <- wls_metrics$coverage
  mc_results$wls$convergence_rate <- wls_metrics$convergence_rate
  
  # Compute metrics for GEE
  gee_metrics <- compute_metrics(
    mc_results$gee$estimates,
    mc_results$gee$std_errors,
    true_params
  )
  
  mc_results$gee$bias <- gee_metrics$bias
  mc_results$gee$bias_se <- gee_metrics$bias_se
  mc_results$gee$rmse <- gee_metrics$rmse
  mc_results$gee$coverage <- gee_metrics$coverage
  mc_results$gee$convergence_rate <- gee_metrics$convergence_rate
  
  
  
  
  ################################################################################
  ### save res
  
  montecarlo_results[[h]] = mc_results
  names(montecarlo_results)[h] = paste0("mc_results_",mc_n)
  h = h + 1
}


save(montecarlo_results, file = "data_simulation/montecarlo/mc_WLSMV_GEE.RData")
