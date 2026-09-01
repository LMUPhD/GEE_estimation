setwd("C:\\Users\\classe\\Desktop\\GEE_estimation")

################################################################################
########################## GEE estimation non-binary ###########################
################################################################################

###uni
source("application/univ_simu.R") #simulate data (unidimensional model)
fits_random <- datagen(schwellen = 1, ID=2000, times=1, items=9)
Data = fits_random[["data"]][["data1"]]
fit.wls <- lavaan::cfa(fits_random[["model"]][["model1"]], data = Data, ordered = TRUE, estimator = "WLS", std.lv=F )


##########  multi
source("application/multi_simu.R") #simulate data (multidimensional model)
model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'
model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 6, ID=2000, times=1, items=3,latvar=3) 
Data = fits_random[["data"]][["data1"]]
fit.wls <- lavaan::cfa(model_lav, data = Data, ordered = TRUE, estimator = "WLS", std.lv=F )


################################################################################

#apply gee  --> estimate time...
source("R/estfun_gee.R")
system.time(
  estfun.GEE(fit.wls)
) #0.36 sec
scores_r = estfun.GEE(fit.wls)

source("Rcpp/estfun_gee_rcpp.R")
system.time(
  estfun.GEE(fit.wls)
) #0.03 sec, ca. ein zehntel
scores_rcpp = estfun.GEE(fit.wls)

#compare
any(  abs(scores_rcpp - scores_r) > 1e-7 ) #accurate enough...

######   microbenchmarking estfun.gee
library(profvis)
profvis({
  estfun.GEE(fit.wls)
})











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