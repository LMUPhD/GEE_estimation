setwd("C:\\Users\\classe\\Desktop\\Diss\\GEE_estimation")
source("application/multi_simu.R") #simulate data (multivariate model)
model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'
model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 4, ID=2000, times=1, items=3,latvar=3) 
Data = fits_random[["data"]][["data1"]]

#estimate parmeters
fit.wls <- lavaan::cfa(model_lav, data = Data, ordered = TRUE, estimator = "WLS", std.lv=F )
object = fit.wls



################################################################################
################################################################################
Rcpp::sourceCpp("Rcpp/test_stuff.cpp") 

#### context
lavdata        <- object@Data
lavmodel  <- object@Model
lavsamplestats <- object@SampleStats
nvar <- ncol(lavsamplestats@cov[[1]])
lv = lavdata@ov[["nlev"]]
X <- lavdata@X[[1]]
Xd = createDummies(X,lv)
catvals = lapply(1:nvar, function(x)  as.numeric(names(table(X[,x]))) )
#model context for compute.moments
model.context = list()
model.context[["m.free.idx"]] <- lavmodel@m.free.idx
model.context[["x.free.idx"]] <- lavmodel@x.free.idx
model.context[["GLIST.template"]] <- lavmodel@GLIST
model.context[["isSymmetric"]] <- lavmodel@isSymmetric
model.context[["lv"]] = lv
model.context[["nvar"]] = nvar
model.context[["catvals"]] = catvals
model.context[["data"]] = X
model.context[["data_dummies"]] = Xd


#params
idx <- which(object@ParTable$free > 0L)
est <- object@Fit@est
params <- est[idx]

############################# compute.scores ###################################
scores_rcpp = compute_scores(params,model.context)






############################### Jacobinian #####################################



#R
source("support.R")
compute.moments <- function(params, lavmodel = NULL) {
  GLIST <- lav_model_x2GLIST(lavmodel = lavmodel, x=params, type="free")
  Sigma.hat <- computeSigmaHat(lavmodel = lavmodel, GLIST = GLIST)
  polychors = Sigma.hat[[1]]
  th = as.vector(GLIST[["tau"]])
  th.pr = pnorm(th*-1)
  mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)   ))
  combs = rbind(  combn(1:nvar,2), lavaan::lav_matrix_vech(polychors,diagonal=FALSE) )           
  joint_exps = apply(combs, 2L, function(x) get_joint_exp(x, th, lv, nvar, catvals)  ) #E(y1y2) 
  sigma =  joint_exps - t(  lavaan::lav_matrix_vech(tcrossprod(mus) ,diagonal=FALSE) )  #E(y1y2)-mu1mu2
  return(c(th.pr,sigma))
}
jaco_r = numDeriv::jacobian(func=compute.moments, x = params, 
                            lavmodel=lavmodel)
system.time(numDeriv::jacobian(func=compute.moments, x = params, lavmodel=lavmodel))


#C++
Rcpp::sourceCpp("Rcpp/test_stuff.cpp") 
jaco_c1 = compute_jacobian(params,model.context)
jaco_c2 = compute_jacobian_fast(params,model.context)
jaco_c3 = compute_jacobian_simple(params,model.context)
jaco_c4 = numDeriv::jacobian(func=compute_moments, x = params, model_contex=model.context)

system.time(compute_jacobian(params,model.context))
system.time(compute_jacobian_fast(params,model.context))
system.time(compute_jacobian_simple(params,model.context))
system.time(numDeriv::jacobian(func=compute_moments, x = params, model_contex=model.context))
identical(jaco_r,jaco_c1,jaco_c2,jaco_c3,jaco_c4)

#test
any(abs(jaco_c2 - jaco_c3) > 1e-8 )

