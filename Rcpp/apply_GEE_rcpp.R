Rcpp::sourceCpp("Rcpp/gee_rcpp_support.cpp")
fit_GEE <- function(model, Data){
  ###empty model
  fit0 <- lavaan::sem(model, data = Data, do.fit = FALSE, estimator = "ULS",ordered = T) #ULS has less convergence problems...
  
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
  #start.x <- coef(fit0)
  idx <- which(fit0@ParTable$free > 0L)
  est <- fit0@Fit@est
  start.x <- est[idx]
  results = estimate_parameters_gee(start.x,model.context, verbose = T) #!!!!!!!!!!!!!!!!!!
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


################################################################################
########################## Test with simulated data ############################
################################################################################

setwd("C:/Users/classe/Desktop/Diss/GEE_estimation")

### unidimensional model
#source("data_simulation/univ_simu.R") #simulate data (univariate model)
#fits_random <- datagen(schwellen = 6, ID=1000, times=1, items=5) # categories
#real_params = c(fits_random$betas$beta1[-1],as.vector(fits_random$kappas$kappa1),fits_random$vars$var1)
#Data = fits_random[["data"]][["data1"]]
#Data = Data-1
#model = fits_random[["model"]][[1]]


### multidimensional model
source("data_simulation/convergence/multi_conv.R") #simulate data (multivariate model)
model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'
model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 6, ID=90, times=1, items=3,latvar=3, rmsea_cutoff = 0.9) 
Data = fits_random[["data"]][["data1"]]





################################################################################
############################### Estimation #####################################
################################################################################


#compare results
fit_gee = fit_GEE(model = model, Data = Data)
params_gee = fit_gee$estimates$estimates


fit1 = lavaan::sem(model, data = Data, estimator = "WLSMV",ordered = T)
system.time(lavaan::sem(model, data = Data, estimator = "WLSMV",ordered = T))
params_wls = coef(fit1)


