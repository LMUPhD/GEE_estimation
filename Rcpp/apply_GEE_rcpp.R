Rcpp::sourceCpp("Rcpp/gee_rcpp_support.cpp", cacheDir = "Rcpp/cache")
fit_GEE <- function(model, Data, diagonal_weight = FALSE, std.lv = FALSE, verbose = TRUE){
  ###empty model
  fit0 <- lavaan::sem(model, data = Data, do.fit = FALSE, estimator = "ULS", 
                      ordered = TRUE, std.lv = std.lv, missing = "pairwise") #ULS has less convergence problems...
  
  # shortcuts
  lavdata        <- fit0@Data
  lavmodel       <- fit0@Model
  lavsamplestats <- fit0@SampleStats
  lavoptions     <- fit0@Options
  
  #Data and relevant info about data
  X <- lavdata@X[[1]]
  ntot <- nrow(X)   # lavaan drops rows missing on ALL items -> not norig
  npar <- sum(fit0@ParTable$free > 0L & !duplicated(fit0@ParTable$free))
  nvar <- ncol(lavsamplestats@cov[[1]])
  lv = lavdata@ov[["nlev"]]
  catvals = get_unique_values_per_column(X) 
  Xd = createDummies(X,lv)

  # number of observed cases per moment (thresholds, then item pairs)
  R_item <- !is.na(X)
  n_obs  <- c(colSums(!is.na(Xd)),
              crossprod(R_item)[lower.tri(diag(nvar))])  # same order as vech(.., diagonal = FALSE)

  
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
  model.context[["n_obs"]] = as.numeric(n_obs)
  model.context[["catvals"]] = catvals
  
  
  
  ################### estimate parameters with C++ function
  ### also record estimation time
  gc()
  start_time <- Sys.time()
  #start.x <- coef(fit0)
  idx <- which(fit0@ParTable$free > 0L)
  est <- fit0@Fit@est
  start.x <- est[idx]
  results = estimate_parameters_gee(start.x,model.context, 
                                    diagonal_weight = diagonal_weight, 
                                    verbose = verbose) #!!!!!!!!!!!!!!!!!!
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
  
  # add est time
  results[["fitting_process"]][["est_time"]] = est_time
  
  return(results)
  
}











