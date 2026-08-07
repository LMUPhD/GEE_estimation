
Rcpp::sourceCpp("Rcpp/gee_rcpp_support.cpp")
estfun.GEE <- function(object){
 
   
  # shortcuts
  lavdata        <- object@Data
  lavmodel       <- object@Model
  lavsamplestats <- object@SampleStats
  lavoptions     <- object@Options
  
  
  ntab <- unlist(lavdata@norig)
  ntot <- sum(ntab)
  npar <- sum(object@ParTable$free > 0L & !duplicated(object@ParTable$free))
  nvar <- ncol(lavsamplestats@cov[[1]])
  
  #params
  idx <- which(object@ParTable$free > 0L)
  est <- object@Fit@est
  params <- est[idx]
  
  #moments <- lavaan::fitted(object)
  X <- lavdata@X[[1]]
  Score.mat <- matrix(NA, ntot, npar) #empty matrix
  
  #levels and values 
  lv = lavdata@ov[["nlev"]]
  catvals = get_unique_values_per_column(X)  
  
  #dummies
  Xd = createDummies(X,lv)
  
  #model context for compute.moments
  model.context = list()
  model.context[["data"]] = X
  model.context[["data_dummies"]] = Xd
  model.context[["m.free.idx"]] <- lavmodel@m.free.idx
  model.context[["x.free.idx"]] <- lavmodel@x.free.idx
  model.context[["GLIST.template"]] <- lavmodel@GLIST
  model.context[["isSymmetric"]] <- lavmodel@isSymmetric
  model.context[["lv"]] = lv
  model.context[["nvar"]] = nvar
  model.context[["catvals"]] = catvals
  
  
  ################################################################################
  ################################# GEE ##########################################
  ################################################################################
  
  #c++ function
  Score_mat = compute_scores(params,model.context)[[1]]

  # provide column names
  colnames(Score_mat) <- lav_partable_labels(object@ParTable, type = "free")
  
  return(Score_mat)
  
}





################################################################################
########################## Test with simulated data###########################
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
source("data_simulation/fitting/multi_simu.R") #simulate data (multivariate model)
model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'
model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 6, ID=1000, times=1, items=3,latvar=3, rmsea_cutoff = 0.9) 
Data = fits_random[["data"]][["data1"]]


################################################################################
############################### Estimation #####################################
################################################################################
fit1 <- lavaan::sem(model, data = Data, estimator = "WLS",ordered = T)
scores_gee_cpp = estfun.GEE(fit1)
system.time(estfun.GEE(fit1))

eponge::erase_functions()
source("R/estfun_GEE.R")
scores_gee_r = estfun.GEE(fit1)
system.time(estfun.GEE(fit1))

diag(cor(scores_gee_cpp,scores_gee_r)) #perfect correlation
