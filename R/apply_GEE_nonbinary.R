#source("data_simulation/convergence/univ_conv.R") #simulate data (univariate model)
source("data_simulation/convergence/multi_conv.R") #simulate data (multivariate model)


################################################################################
########################## GEE estimation non-binary ###########################
################################################################################


fits_random <- datagen(schwellen = 4, ID=2000, times=1, items=3,latvar=3) 
Data = fits_random[["data"]][["data1"]]



#fits_random <- datagen(schwellen = 4, ID=1000, times=1, items=5) # categories
#real_params = c(fits_random$betas$beta1[-1],as.vector(fits_random$kappas$kappa1),fits_random$vars$var1)
#Data = fits_random[["data"]][["data1"]]




################################################################ My Code

#write your own function to get starting values etc!
model = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'

fit0 <- lavaan::sem(model, data = Data, do.fit = FALSE, estimator = "ULS",ordered = T) #ULS so that it computes starting values...
idx <- which(fit0@ParTable$free > 0L)
est <- fit0@Fit@est
start.x <- est[idx]

source("R/support.R")

# estimate parameters using GEE
max_iter <- 200L

#starting values 
old.x <- start.x

# shortcuts
lavdata        <- fit0@Data
lavmodel       <- fit0@Model
lavsamplestats <- fit0@SampleStats

ntab <- unlist(lavdata@norig)
ntot <- sum(ntab)
npar <- lav_object_inspect_npar(fit0)
nvar <- ncol(lavsamplestats@cov[[1]])

#data
X <- lavdata@X[[1]]
lv = lavdata@ov[["nlev"]]
Xd = do.call(cbind, lapply(1:nvar, function(i) doDummySingleVar(X,lv,ntot,i)  ))
catvals = lapply(1:nvar, function(x)  as.numeric(names(table(X[,x]))) )

##for the monte carlo simulation, starting values and model context only have to be computed once! --> convergence simulation should easily be possible
for(iter in seq_len(max_iter)) {
  
  # verbose
  cat("iter = ", iter, "\n")

  GLIST = lav_model_x2glist(lavmodel, old.x)
  
  #sigma_hat
  sigma_hat = lavaan:::computeSigmaHat(lavmodel, GLIST)[[1]]

  th = GLIST[["tau"]]
  th.pr = pnorm( th*-1)                                                        
  
  
  ###e1
  e1 = t( apply(Xd, 1L, function(x) x-th.pr) )                     
  
  ###e2 
  mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)   ))
  y_minus_mu = t( apply(X, 1L, function(x) x - mus ) ) 
  
  combs = rbind(  combn(1:nvar,2), lavaan::lav_matrix_vech(sigma_hat,diagonal=FALSE) ) 
  joint_exps = apply(combs, 2L, function(x) get_joint_exp(x, th, lv, nvar, catvals)  ) #E(y1y2)
  sigma =  joint_exps - t(  lavaan::lav_matrix_vech(tcrossprod(mus) ,diagonal=FALSE) )  #E(y1y2)-mu1mu2
  
  s_vech = t(apply(y_minus_mu, 1L, function(i){    lavaan::lav_matrix_vech(tcrossprod(i) ,diagonal=FALSE) })) #s=c( (y1-mu1)(y2-mu2)....
  
  e2 = t( apply(s_vech, 1L, function(x) x - sigma ) ) 
  
  ###e
  e = cbind(e1,e2)
  
  ###weigthing matrix
  #get sigma_indi
  seqnc <- list()
  for(l in seq(nvar)) {seqnc[[l]] <- cbind(rep(l, lv[l] - 1), 1:(lv[l] - 1))}
  seqnc <- do.call(rbind, seqnc)
  combs_indi <- matrix(NA, nrow = choose(nrow(seqnc), 2), ncol = 4)
  k <- 1
  for(i in 1:(nrow(seqnc) - 1)) {
    for(j in (i + 1):nrow(seqnc)) {
      combs_indi[k, ] <- c(seqnc[i, 1], seqnc[i, 2], seqnc[j, 1], seqnc[j, 2])
      k <- k + 1
    }
  }
  
  sigma_indi <- apply(combs_indi, 1, function(x) {
    get_sigmas_indi(item1 = x[1], item2 = x[3], 
                    cat1 = x[2], cat2 = x[4],
                    th, lv, nvar, sigma_hat)
  })
  
  mat1 <- matrix(0, ncol = length(th), nrow = length(th))
  mat1[lower.tri(mat1)] <- sigma_indi
  mat1[upper.tri(mat1)] <- t(mat1)[upper.tri(t(mat1))] # 
  diag(mat1) = th.pr*(1-th.pr)        #mus for indicators in diagonal                                           
  
  diag2 = colMeans(s_vech^2) - sigma^2
  mat2 = matrix(diag(c(diag2)),ncol=length(diag2) )
  
  W = lav_matrix_bdiag(mat1,mat2)
  W.inv = solve(W)
  
  
  #Delta
  Delta <- computeDelta_GEE(th, lv, catvals, nvar, sigma_hat, mus, lavmodel, GLIST)    #!!!!!!!!!!!!!!!!!!!!!

  # Scores
  SCORES <- t( t(Delta) %*% W.inv %*% t(e)  ) 
  sum.SCORES <- colSums(SCORES)
  
  DBiD <- ntot * (t(Delta) %*% W.inv %*% Delta)
  
  # update parameters
  step <- 0.6
  for(nstep in 1:200L) {
    if(nstep > 1L) {
      cat("\n")
      cat("step halving: stepsize = ", step / 2, "\n")
    }
    step <- step / 2
    new.x <- old.x + step * drop( solve(DBiD) %*% sum.SCORES )
    # check
    tmp.model <- lav_model_set_parameters(lavmodel = fit0@Model, x = new.x)
    Sigma.star <- lavaan:::computeSigmaHat(lavmodel = tmp.model)[[1]]
    if(all(abs(lav_matrix_vech(Sigma.star, diagonal = FALSE)) < 0.99)) {
      # good, proceed
      break
    }
  }
  if(nstep == 200L) {
    cat("step halving failed; bailing out...\n")
    break
  }
  
  # check for convergence
  diff <- abs(new.x - old.x)
  max.diff <- max(diff)
  if(max.diff < 1e-08) {
    cat("\n")
    cat("CONVERGED!\n")
    cat("final estimates:\n")
    print(new.x)
    break
  } else {
    cat("max diff = ", max.diff, "\n")
  }
  
  old.x <- new.x
}


names(new.x) = names(coef(fit0))





################################################################################
############################### Evaluate #######################################
################################################################################

#### compare GEE scores
fit.wls <- lavaan::cfa(model, data = Data, ordered = TRUE, estimator = "WLS", std.lv=F )
coef(fit.wls) - new.x 

model_mirt <- mirt::mirt.model('
  Eta1 = 1-3
  Eta2 = 4-6
  Eta3 = 7-9
  COV=Eta1*Eta2*Eta3')
fit.mirt <- mirt::mirt(Data, model=model_mirt, itemtype="graded",method="MHRM" )  



SC_GEE = SCORES; colSums(SC_GEE)
SC_WLS = lavaan::lavScores(fit.wls); colSums(SC_WLS)
round(diag(cor(SC_GEE, SC_WLS)), 5)   





