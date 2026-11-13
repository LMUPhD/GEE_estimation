setwd("C:\\Users\\classe\\Desktop\\GEE_estimation")

############################################################
#### Functions
source("rcpp/apply_GEE_rcpp.R")

# Combined simulation function
simulate_datasets <- function(model_type = c("unidimensional", "multidimensional", "pieg"),
                              ID = 2000,
                              schwellen = 1,
                              times = 1) {
  
  model_type <- match.arg(model_type)
  
  # Source the appropriate file based on model type
  if (model_type == "unidimensional") {
    source("data_simulation/convergence/univ_conv.R", local = TRUE)
  } else if (model_type == "multidimensional") {
    source("data_simulation/convergence/multi_conv.R", local = TRUE)
  } else if (model_type == "pieg") {
    source("data_simulation/convergence/pieg_conv.R", local = TRUE)
  }
  
  # Generate data based on model type
  result <- switch(model_type,
                   "unidimensional" = {
                     fits_random <- datagen(
                       times = times,
                       ID = ID,
                       schwellen = schwellen,
                       mode= 'none'                                             #MonteCarlo Simulation!
                     )
                     
                     model <- fits_random[["model"]][[1]]
                     params = list(fits_random[["kappas"]],fits_random[["betas"]],fits_random[["vars"]])
                     names(params) = c("kappas","betas","vars")
                     
                     list(
                       data = fits_random[["data"]],
                       model = model,
                       model_syntax = model,
                       model_type = "unidimensional",
                       mc_params = list(ID = ID, schwellen = schwellen, times = times),
                       params = params
                     )
                   },
                   
                   "multidimensional" = {
                     items <- 3
                     model_lav <- paste0(
                       'Eta1 =~ ', paste0('simuvar', 1:items, collapse = ' + '), '\n',
                       'Eta2 =~ ', paste0('simuvar', (items+1):(2*items), collapse = ' + '), '\n',
                       'Eta3 =~ ', paste0('simuvar', (2*items+1):(3*items), collapse = ' + ')
                     )
                     
                     fits_random <- datagen(
                       times = times,
                       ID = ID,
                       schwellen = schwellen,
                       mode = 'none'                                            #MonteCarlo Simulation!
                     )
                     
                     params = list(fits_random[["kappas"]],fits_random[["betas"]],fits_random[["covs"]])
                     names(params) = c("kappas","betas","covs")
                     
                     list(
                       data = fits_random[["data"]],
                       model = model_lav,
                       model_syntax = model_lav,
                       model_type = "multidimensional",
                       mc_params = list(ID = ID, schwellen = schwellen, times = times),
                       params = params
                     )
                   },
                   
                   "pieg" = {
                     model_pieg <- paste0(
                       'Eta1 =~ 1*simuvar1 + 1*simuvar2 + 1*simuvar3 + 1*simuvar4 + 1*simuvar5\n',
                       'Eta2 =~ 1*simuvar6 + 1*simuvar7 + 1*simuvar8 + 1*simuvar9 + 1*simuvar10\n',
                       'Eta3 =~ 1*simuvar11 + 1*simuvar12 + 1*simuvar13 + 1*simuvar14 + 1*simuvar15\n',
                       'Beta2 =~ 1*simuvar2 + 1*simuvar7 + 1*simuvar12\n',
                       'Beta3 =~ 1*simuvar3 + 1*simuvar8 + 1*simuvar13\n',
                       'Beta4 =~ 1*simuvar4 + 1*simuvar9 + 1*simuvar14\n',
                       'Beta5 =~ 1*simuvar5 + 1*simuvar10 + 1*simuvar15'
                     )
                     
                     fits_random <- datagen(
                       model = model_pieg,
                       times = times,
                       ID = ID,
                       schwellen = schwellen,
                       mode = "none"                                            #MonteCarlo Simulation!
                     )
                     
                     params = list(fits_random[["kappas"]],fits_random[["covs"]])
                     names(params) = c("kappas","covs")
                     
                     list(
                       data = fits_random[["data"]],
                       model = model_pieg,
                       model_syntax = model_pieg,
                       model_type = "pieg",
                       mc_params = list(ID = ID, schwellen = schwellen, times = times),
                       params = params
                     )
                   }
  )
  
  
  class(result) <- "simulation_data"
  return(result)
}


############################################################
#####   get data
mc_size = 100

datasets <- simulate_datasets(
  model_type = "multidimensional",
  ID = 500,
  schwellen = 4,
  times = mc_size
)


############################################################
# Initialize comparison results with per-dataset tracking
comparison_results <- list(
  wls = list(
    errors = 0,
    warnings = 0,
    success = 0,
    results = list(),
    errors_per_dataset = list(),
    warnings_per_dataset = list(),
    execution_times = numeric()
  ),
  pml = list(
    errors = 0,
    warnings = 0,
    success = 0,
    results = list(),
    errors_per_dataset = list(),
    warnings_per_dataset = list(),
    execution_times = numeric()
  ),
  gee = list(
    errors = 0,
    success = 0,
    results = list(),
    errors_per_dataset = list(),
    execution_times = numeric()
  )
)

# Loop through datasets for BOTH methods
for (i in seq_along(datasets[["data"]])) {
  Data <- datasets[["data"]][[i]]
  
  
  ## WLS / WLSMV approach
  wls_start <- Sys.time()
  wls_warnings <- character()
  wls_error <- NULL
  wls_is_convergence_failure <- FALSE  # Flag to track convergence failure
  
  wls_result <- tryCatch({
    withCallingHandlers({
      model_fit <- lavaan::sem(datasets$model, data = Data, estimator = "WLSMV", 
                               ordered = TRUE, std.lv = FALSE)
      
      # Check if the fit object indicates convergence failure
      if (!is.null(model_fit@optim$iterations) && 
          !is.null(model_fit@optim$converged) && 
          model_fit@optim$converged == FALSE) {
        wls_is_convergence_failure <- TRUE
        # Treat as error
        stop("Optimizer warns that a solution has NOT been found!")
      }
      
      model_fit
    }, warning = function(w) {
      warn_msg <- conditionMessage(w)
      
      # Check if this is the specific convergence warning
      if (grepl("the optimizer warns that a solution has NOT been found!", warn_msg, ignore.case = TRUE)) {
        # Treat this warning as an error
        wls_is_convergence_failure <- TRUE
        # Stop with error
        stop("Optimizer warns that a solution has NOT been found!")
      } else {
        # Regular warning handling
        wls_warnings <<- c(wls_warnings, warn_msg)
        comparison_results$wls$warnings <<- comparison_results$wls$warnings + 1
        invokeRestart("muffleWarning")
      }
    })
  }, error = function(e) {
    wls_error <<- conditionMessage(e)
    comparison_results$wls$errors <<- comparison_results$wls$errors + 1
    NULL
  })
  
  wls_end <- Sys.time()
  comparison_results$wls$execution_times[i] <- difftime(wls_end, wls_start, units = "secs")
  
  if (!is.null(wls_result) && !wls_is_convergence_failure) {
    comparison_results$wls$success <- comparison_results$wls$success + 1
    comparison_results$wls$results[[i]] <- wls_result
  } else {
    comparison_results$wls$results[[i]] <- NULL
    # If convergence failure was detected but not caught as error, add to errors
    if (wls_is_convergence_failure && is.null(wls_error)) {
      comparison_results$wls$errors <- comparison_results$wls$errors + 1
      wls_error <- "Optimizer warns that a solution has NOT been found!"
    }
  }
  comparison_results$wls$warnings_per_dataset[[i]] <- wls_warnings
  comparison_results$wls$errors_per_dataset[i] <- list(wls_error)
  
  ## PML approach
  pml_start <- Sys.time()
  pml_warnings <- character()
  pml_error <- NULL
  pml_is_convergence_failure <- FALSE  # Flag to track convergence failure
  
  pml_result <- tryCatch({
    withCallingHandlers({
      model_fit <- lavaan::sem(datasets$model, data = Data, estimator = "PML", 
                               ordered = TRUE, std.lv = FALSE)
      
      # Check if the fit object indicates convergence failure
      if (!is.null(model_fit@optim$iterations) && 
          !is.null(model_fit@optim$converged) && 
          model_fit@optim$converged == FALSE) {
        pml_is_convergence_failure <- TRUE
        # Treat as error
        stop("Optimizer warns that a solution has NOT been found!")
      }
      
      model_fit
    }, warning = function(w) {
      warn_msg <- conditionMessage(w)
      
      # Check if this is the specific convergence warning
      if (grepl("the optimizer warns that a solution has NOT been found!", warn_msg, ignore.case = TRUE)) {
        # Treat this warning as an error
        pml_is_convergence_failure <- TRUE
        # Stop with error
        stop("Optimizer warns that a solution has NOT been found!")
      } else {
        # Regular warning handling
        pml_warnings <<- c(pml_warnings, warn_msg)
        comparison_results$pml$warnings <<- comparison_results$pml$warnings + 1
        invokeRestart("muffleWarning")
      }
    })
  }, error = function(e) {
    pml_error <<- conditionMessage(e)
    comparison_results$pml$errors <<- comparison_results$pml$errors + 1
    NULL
  })
  
  pml_end <- Sys.time()
  comparison_results$pml$execution_times[i] <- difftime(pml_end, pml_start, units = "secs")
  
  if (!is.null(pml_result) && !pml_is_convergence_failure) {
    comparison_results$pml$success <- comparison_results$pml$success + 1
    comparison_results$pml$results[[i]] <- pml_result
  } else {
    comparison_results$pml$results[[i]] <- NULL
    # If convergence failure was detected but not caught as error, add to errors
    if (pml_is_convergence_failure && is.null(pml_error)) {
      comparison_results$pml$errors <- comparison_results$pml$errors + 1
      pml_error <- "Optimizer warns that a solution has NOT been found!"
    }
  }
  comparison_results$pml$warnings_per_dataset[[i]] <- pml_warnings
  comparison_results$pml$errors_per_dataset[i] <- list(pml_error)
  
  ## GEE approach - Simplified error handling
  gee_start <- Sys.time()
  gee_error <- NULL
  
  gee_result <- tryCatch({
    withCallingHandlers({
      result <- fit_GEE(model = datasets$model, Data = Data, diagonal_weight = T)
    })
  }, error = function(e) {
    gee_error <<- conditionMessage(e)
    comparison_results$gee$errors <<- comparison_results$gee$errors + 1
    NULL
  })
  
  gee_end <- Sys.time()
  comparison_results$gee$execution_times[i] <- difftime(gee_end, gee_start, units = "secs")
  
  if (!is.null(gee_result)) {
    comparison_results$gee$success <- comparison_results$gee$success + 1
    comparison_results$gee$results[[i]] <- gee_result
  } else {
    comparison_results$gee$results[[i]] <- NULL
  }
  comparison_results$gee$errors_per_dataset[i] <- list(gee_error)
  
}







############################################################
# get table of parameter estimates of the models that converged...
#for this model, we always take the last 6 params (latent variable variances and covariances)
nparam = 6

params_gee = params_wlsmv = data.frame()
for(i in 1:mc_size){
  
  #write wlsmv params
  if(is.null(comparison_results[["wls"]][["errors_per_dataset"]][[i]])){
    fit.wls <- comparison_results[["wls"]][["results"]][[i]]
    idx <- which(fit.wls@ParTable$free > 0L)
    est_wlsmv <- fit.wls@Fit@est
    est_wlsmv <- est_wlsmv[idx]
    est_wlsmv <- tail(est_wlsmv, n = nparam)
  } else {
    est_wlsmv <- rep(NA, nparam)
  }
  
  if(is.null(comparison_results[["gee"]][["errors_per_dataset"]][[i]])){
    est_gee <- comparison_results[["gee"]][["results"]][[i]][["estimates"]][["estimates"]]
    est_gee <- tail(est_gee, n = nparam)
  } else {
    est_gee <- rep(NA, nparam)
  }
  
  #create df
  params_wlsmv = rbind(params_wlsmv, est_wlsmv)
  params_gee = rbind(params_gee, est_gee)
  
}


colStdevs(params_wlsmv, na.rm = T)
colStdevs(params_gee, na.rm = T)


