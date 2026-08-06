setwd("C:\\Users\\classe\\Desktop\\Diss\\GEE_estimation")
#get object and data in teststuff_cpp file

#!!!!!!!!!!!!!!!!
eponge::erase_functions()
source("R/support.R")
params = coef(object)

lavmodel       <- object@Model
lavsamplestats <- object@SampleStats
lavdata        <- object@Data
npar <- lav_object_inspect_npar(object)
nvar <- ncol(lavsamplestats@cov[[1]])


lv = lavdata@ov[["nlev"]]
X <- lavdata@X[[1]]

catvals = lapply(1:nvar, function(x)  as.numeric(names(table(X[,x]))) )

lambda = lavmodel@GLIST[["lambda"]]
Psi = lavmodel@GLIST[["psi"]]
th = as.vector(lavmodel@GLIST[["tau"]])
th.pr = pnorm(th*-1)
sigma_hat = object@Fit@Sigma.hat[[1]]

mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)   ))
combs = rbind(  combn(1:nvar,2), lavaan::lav_matrix_vech(sigma_hat,diagonal=FALSE) )           



################################################################################
#######################  compute derivatives with R  ###########################
################################################################################
source("analytical_derivative/computeDelta_GEE.R")


################################################################################
##### Delta
Delta_R = computeDelta_GEE(th, lv, catvals, nvar, sigma_hat, mus, lavmodel)
identical(round(Delta_R,digits=10),round(Delta_cpp,digits=10)) #not exactly equal  but up to 10th decimal place











################################################################################
############################### Sandbox ########################################
################################################################################


###### d_sigma_d_sigma_hat
d_joint_exp_d_sigma_hat_vec_R = apply(combs, 2L, function(x) 
  d_joint_exp_d_sigma_hat_single(x, th, lv, nvar, catvals)  )



################################################################################
###### d_sigma_hat_d_lambda

free_lambda_idx = lavmodel@m.free.idx[[1]]
free_lambda_par = lavmodel@x.free.idx[[1]]
d_sigma_hat_d_lambda_R = d_vech_sigma_hat_d_lambda(lambda, Psi, free_lambda_idx)
#d_sigma_d_lambda = d_sigma_d_sigma_hat  %*% d_sigma_hat_d_lambda 



################################################################################
##### d_sigma_hat_d_psi
free_Psi_idx = cbind(lavmodel@m.free.idx[[3]],lavmodel@x.free.idx[[3]])
if(nrow(free_Psi_idx) > 1){
  free_Psi_idx <- free_Psi_idx[!duplicated(free_Psi_idx[,2]),]
  free_Psi_par <- free_Psi_idx[order(free_Psi_idx[,2]), 2]
  free_Psi_idx <- free_Psi_idx[order(free_Psi_idx[,2]), 1]
} else {
  free_Psi_par <- free_Psi_idx[, 2]
  free_Psi_idx <- free_Psi_idx[, 1] 
}

d_sigma_hat_d_Psi_R = d_vech_sigma_hat_d_Psi(lambda, free_Psi_idx)
#d_sigma_d_Psi = d_sigma_d_sigma_hat  %*% d_sigma_hat_d_Psi


################################################################################
##### d_joint_exp_d_tau

d_joint_exp_d_tau_R <- d_vech_joint_exp_d_tau(th, lv, catvals, nvar, sigma_hat)

################################################################################
##### d_sigma_d_tau
d_sigma_d_tau_R <- d_sigma_d_tau_vec(th, lv, catvals, nvar, sigma_hat, mus)


################################################################################
############################## CHECK ###########################################
################################################################################
identical(round(d_joint_exp_d_sigma_hat_vec_R,digits=10), round(d_joint_exp_d_sigma_hat_vec_cpp, digits = 10)) #not exactly equal but up to 10th decimal place
identical(d_sigma_hat_d_lambda_R,d_sigma_hat_d_lambda_cpp)
identical(d_sigma_hat_d_Psi_R,d_sigma_hat_d_Psi_cpp)
identical(d_joint_exp_d_tau_R,d_joint_exp_d_tau_cpp)
identical(round(d_sigma_d_tau_R,digits=10),round(d_sigma_d_tau_cpp,digits=10)) #not exactly equal for PIEG but up to 10th decimal place
