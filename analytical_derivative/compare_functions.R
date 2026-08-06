setwd("C:\\Users\\classe\\Desktop\\Diss\\GEE_estimation")

############################################################
#####   unidimensional model
source("data_simulation/fitting/univ_simu.R") #simulate data (univariate model)
fits_random <-datagen(schwellen = 4, ID=2000, times=1, items=9)
model = fits_random[["model"]][["model1"]]
#model = 'Eta1 =~ 1*simuvar1 + 1*simuvar2 + 1*simuvar3 + 1*simuvar4 + 1*simuvar5 + 1*simuvar6 + 1*simuvar7 + 1*simuvar8 + 1*simuvar9'

############################################################
#####   multidimensional model
source("data_simulation/fitting/multi_simu.R") #simulate data (multivariate model)
model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'

model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 1, ID=2000, times=1, items=3,latvar=3) 

############################################################
#####   PIEG model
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
fits_random <- datagen(model_pieg, schwellen = 1, ID=2000, times=1, items=5, timepoints = 3)

#############################################################
#################### Get data and fit model
Data = fits_random[["data"]][["data1"]]
object = lavaan::sem(model, data = Data, estimator = "WLS",ordered = T, std.lv=F)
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


################################################################################
################################## C++ #########################################
################################################################################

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
Rcpp::sourceCpp("analytical_derivative/computeDelta_GEE.cpp")

start.time = Sys.time()
Delta_cpp = computeDelta_GEE(th, lv, catvals, nvar, sigma_hat, mus, lambda, Psi, combs, model.context)
end.time = Sys.time()
print(end.time-start.time)


################################################################################
################################### R ##########################################
################################################################################

eponge::erase_functions()
source("R/support.R")
sigma_hat = object@Fit@Sigma.hat[[1]]
mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)   ))
combs = rbind(  combn(1:nvar,2), lavaan::lav_matrix_vech(sigma_hat,diagonal=FALSE) )           
source("analytical_derivative/computeDelta_GEE.R")

start.time = Sys.time()
Delta_R = computeDelta_GEE(th, lv, catvals, nvar, sigma_hat, mus, lavmodel)
end.time = Sys.time()
print(end.time-start.time)

################################################################################
############################### numDeriv #######################################
################################################################################
compute.moments <- function(params, lavmodel = NULL) {
  GLIST <- lav_model_x2glist(lavmodel = lavmodel, x=params, type="free")
  sigma_hat <- computeSigmaHat(lavmodel = lavmodel, GLIST = GLIST)[[1]]
  th = as.vector(GLIST[["tau"]])
  th.pr = pnorm(th*-1)
  mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)   ))
  combs = rbind(  combn(1:nvar,2), lavaan::lav_matrix_vech(sigma_hat,diagonal=FALSE) )           
  joint_exps = apply(combs, 2L, function(x) get_joint_exp(x, th, lv, nvar, catvals)  ) #E(y1y2) 
  sigma =  joint_exps - t(  lavaan::lav_matrix_vech(tcrossprod(mus) ,diagonal=FALSE) )  #E(y1y2)-mu1mu2
  return(c(th.pr,sigma))
}


start.time = Sys.time()
Delta_jacobian <- numDeriv::jacobian(func=compute.moments, x = params, lavmodel = lavmodel) 
end.time = Sys.time()
print(end.time-start.time)



################################################################################
############################### numDeriv #######################################
################################################################################


find_first_diff_precision <- function(A, B, C, tolerance = 1e-10) {
  stopifnot(all(dim(A) == dim(B)), all(dim(B) == dim(C)))
  
  result <- matrix(NA, nrow = nrow(A), ncol = ncol(A))
  
  for (i in 1:nrow(A)) {
    for (j in 1:ncol(A)) {
      vals <- c(A[i,j], B[i,j], C[i,j])
      
      if (length(unique(vals)) == 1) {
        result[i,j] <- Inf
        next
      }
      
      # Find first decimal where differences appear
      max_diff <- max(abs(vals - vals[1]))
      if (max_diff == 0) {
        result[i,j] <- Inf
      } else {
        # Number of decimal places of precision
        result[i,j] <- floor(-log10(max_diff))
      }
    }
  }
  return(result)
}

# Usage
diff_matrix2 <- find_first_diff_precision(Delta_cpp, Delta_R, Delta_jacobian)
View(diff_matrix2)
min(diff_matrix2)
