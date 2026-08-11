setwd("C:\\Users\\classe\\Desktop\\Diss\\GEE_estimation")

############################################################
#### GEE Function
Rcpp::sourceCpp("Rcpp/gee_rcpp_support.cpp")

# Simplified fit_GEE function - error handling moved to loop
fit_GEE <- function(model, Data){
  ###empty model
  fit0 <- lavaan::sem(model, data = Data, do.fit = FALSE, estimator = "ULS", ordered = T)
  
  # shortcuts
  lavdata        <- fit0@Data
  lavmodel       <- fit0@Model
  lavsamplestats <- fit0@SampleStats
  lavoptions     <- fit0@Options
  
  #Data and relevant info about data
  X <- lavdata@X[[1]]
  ntab <- unlist(lavdata@norig)
  ntot <- sum(ntab)
  npar <- sum(fit0@ParTable$free > 0L & !duplicated(fit0@ParTable$free))
  nvar <- ncol(lavsamplestats@cov[[1]])
  lv = lavdata@ov[["nlev"]]
  catvals = get_unique_values_per_column(X) 
  Xd = createDummies(X,lv)
  
  #model context for C++ computations
  model.context = list()
  model.context[["data"]] = X 
  model.context[["data_dummies"]] = Xd 
  model.context[["m.free.idx"]] <- lavmodel@m.free.idx
  model.context[["x.free.idx"]] <- lavmodel@x.free.idx
  model.context[["GLIST.template"]] <- lavmodel@GLIST
  model.context[["isSymmetric"]] <- lavmodel@isSymmetric
  model.context[["lv"]] = lv
  model.context[["nvar"]] = nvar
  model.context[["ntot"]] = ntot
  model.context[["catvals"]] = catvals
  
  ################### estimate parameters with C++ function
  ### also record estimation time
  gc()
  start_time <- Sys.time()
  
  
  idx <- which(fit0@ParTable$free > 0L)
  est <- fit0@Fit@est
  start.x <- est[idx]
  # This is where the Rcpp function is called
  results <- estimate_parameters_gee(start.x, model.context, verbose = FALSE)
  
  
  end_time <- Sys.time()
  est_time = end_time - start_time
  
  ###name estimates within result list
  param_names = lavaan::lav_partable_labels(fit0@ParTable, type = "free")
  colnames(results[["matrices"]][["Scores"]]) = param_names
  results[["estimates"]] = lapply(results[["estimates"]], function(y){
    y = as.vector(y)
    names(y) = param_names
    return(y)
  })
  
  # Add est time to results
  results[["fitting_process"]][["est_time"]] = est_time
  
  return(results)
}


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
datasets <- simulate_datasets(
  model_type = "multidimensional",
  ID = 3000,
  schwellen = 4,
  times = 10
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
  
  wls_result <- tryCatch({
    withCallingHandlers({
      model_fit <- lavaan::sem(datasets$model, data = Data, estimator = "WLS", 
                               ordered = TRUE, std.lv = FALSE)
      model_fit
    }, warning = function(w) {
      warn_msg <- conditionMessage(w)
      wls_warnings <<- c(wls_warnings, warn_msg)
      comparison_results$wls$warnings <<- comparison_results$wls$warnings + 1
      invokeRestart("muffleWarning")
    })
  }, error = function(e) {
    wls_error <<- conditionMessage(e)
    comparison_results$wls$errors <<- comparison_results$wls$errors + 1
    NULL
  })
  
  wls_end <- Sys.time()
  comparison_results$wls$execution_times[i] <- difftime(wls_end, wls_start, units = "secs")
  
  if (!is.null(wls_result)) {
    comparison_results$wls$success <- comparison_results$wls$success + 1
    comparison_results$wls$results[[i]] <- wls_result
  } else {
    comparison_results$wls$results[[i]] <- NULL
  }
  comparison_results$wls$warnings_per_dataset[[i]] <- wls_warnings
  comparison_results$wls$errors_per_dataset[[i]] <- wls_error

  ## GEE approach - Simplified error handling
  gee_start <- Sys.time()
  gee_error <- NULL
  
  gee_result <- tryCatch({
    withCallingHandlers({
      result <- fit_GEE(model = datasets$model, Data = Data)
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
  comparison_results$gee$errors_per_dataset[[i]] <- gee_error
  
}














############################################################
# get table of parameter estimates




