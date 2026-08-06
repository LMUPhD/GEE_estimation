setwd("C:\\Users\\classe\\Desktop\\Diss\\GEE_estimation")

###########   unidimensional model
source("data_simulation/fitting/univ_simu.R") #simulate data (univariate model)
fits_random <-datagen(schwellen = 4, ID=2000, times=1, items=9)
model = fits_random[["model"]][["model1"]]
#model = 'Eta1 =~ 1*simuvar1 + 1*simuvar2 + 1*simuvar3 + 1*simuvar4 + 1*simuvar5 + 1*simuvar6 + 1*simuvar7 + 1*simuvar8 + 1*simuvar9'

###########   multidimensional model
source("data_simulation/fitting/multi_simu.R") #simulate data (multivariate model)
model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'

model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 4, ID=2000, times=1, items=3,latvar=3) 


###########   PIEG model
source("data_simulation/fitting/pieg_simu.R")

model_pieg = '
  Eta1 =~ 1*simuvar1 + 1*simuvar2 + 1*simuvar3 + 1*simuvar4 + 1*simuvar5
  Eta2 =~ 1*simuvar6 + 1*simuvar7 + 1*simuvar8 + 1*simuvar9 +1*simuvar10 
  Eta3 =~ 1*simuvar11 + 1*simuvar12 + 1*simuvar13 + 1*simuvar14 + 1*simuvar15
  Beta2 =~ 1*simuvar2 + 1*simuvar7 + 1*simuvar12
  Beta3 =~ 1*simuvar3 + 1*simuvar8 + 1*simuvar13
  Beta4 =~ 1*simuvar4 + 1*simuvar9 + 1*simuvar14
  Beta5 =~ 1*simuvar5 + 1*simuvar10 + 1*simuvar15'
model = model_pieg
fits_random <- datagen(model_pieg, schwellen = 5, ID=2000, times=1, items=5, timepoints = 3)


## what if taus are fixed?? --> include free_param_idx in tau-functions!!
##what if intercepts of latent variables are estimated?? include alpha-matrix!!

################################################################################
Data = fits_random[["data"]][["data1"]]
object = lavaan::sem(model, data = Data, estimator = "WLS",ordered = T, std.lv=F)
params = coef(object)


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

#matrices
lambda = lavmodel@GLIST[["lambda"]]
Psi = lavmodel@GLIST[["psi"]]
th = as.vector(lavmodel@GLIST[["tau"]])
theta = lavmodel@GLIST[["theta"]]




# !!!!!!!!!!!!!!!!!
eponge::erase_functions()
Rcpp::sourceCpp("Rcpp/gee_rcpp_support.cpp")
sigma_hat = compute_sigma_hat(lambda, Psi, theta)
combs = create_combs(nvar, sigma_hat)
Xd = createDummies(X,lv)
catvals = get_unique_values_per_column(X)  
mus = apply_get_mus(th,lv,nvar,catvals)
model.context = list()
model.context[["m.free.idx"]] <- lavmodel@m.free.idx
model.context[["x.free.idx"]] <- lavmodel@x.free.idx

################################################################################
#######################  compute derivatives with C++  ###########################
################################################################################
Rcpp::sourceCpp("analytical_derivative/computeDelta_GEE.cpp")


################################################################################
##### Delta

Delta_cpp = computeDelta_GEE(th, lv, catvals, nvar, sigma_hat, mus, lambda, Psi, combs, model.context)



################################################################################
###### d_joint_exp_d_sigma_hat
d_joint_exp_d_sigma_hat_vec_cpp = d_joint_exp_d_sigma_hat_vec(combs, th, lv, nvar, catvals) #YES!


################################################################################
###### d_sigma_hat_d_lambda

free_lambda_idx = lavmodel@m.free.idx[[1]]
#free_lambda_par = lavmodel@x.free.idx[[1]]
d_sigma_hat_d_lambda_cpp = d_vech_sigma_hat_d_lambda(lambda, Psi, free_lambda_idx)

################################################################################
##### d_sigma_hat_d_psi

free_Psi_idx_raw = cbind(lavmodel@m.free.idx[[3]],lavmodel@x.free.idx[[3]])
d_sigma_hat_d_Psi_cpp = d_vech_sigma_hat_d_Psi(lambda, free_Psi_idx_raw)


################################################################################
##### d_joint_exp_d_tau
d_joint_exp_d_tau_cpp <- d_vech_joint_exp_d_tau(th, lv, catvals, nvar, sigma_hat)


################################################################################
##### d_sigma_d_tau
d_sigma_d_tau_cpp <- d_sigma_d_tau_vec(th, lv, catvals, nvar, sigma_hat, mus)

