setwd("C:\\Users\\classe\\Desktop\\Diss\\GEE_estimation")

###########   unidimensional model
source("data_simulation/univ_simu.R") #simulate data (univariate model)
fits_random <-datagen(schwellen = 4, ID=2000, times=1, items=9)
#model = fits_random[["model"]][["model1"]]
model = 'Eta1 =~ 1*simuvar1 + 1*simuvar2 + 1*simuvar3 + 1*simuvar4 + 1*simuvar5 + 1*simuvar6 + 1*simuvar7 + 1*simuvar8 + 1*simuvar9'

###########   multidimensional model

source("data_simulation/multi_simu.R") #simulate data (multivariate model)
model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'

model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 4, ID=2000, times=1, items=3,latvar=3) 


###########   PIEG model
source("data_simulation/pieg_simu.R")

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
object = lavaan::sem(model, data = Data, estimator = "WLS",ordered = T, std.lv=T)
################################################################################
#################### compute derivatives iteratively ###########################
################################################################################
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


compute.moments <- function(params, lavmodel = NULL) {
  GLIST <- lav_model_x2GLIST(lavmodel = lavmodel, x=params, type="free")
  sigma_hat <- computeSigmaHat(lavmodel = lavmodel, GLIST = GLIST)[[1]]
  th = as.vector(GLIST[["tau"]])
  th.pr = pnorm(th*-1)
  mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)   ))
  combs = rbind(  combn(1:nvar,2), lavaan::lav_matrix_vech(sigma_hat,diagonal=FALSE) )           
  joint_exps = apply(combs, 2L, function(x) get_joint_exp(x, th, lv, nvar, catvals)  ) #E(y1y2) 
  sigma =  joint_exps - t(  lavaan::lav_matrix_vech(tcrossprod(mus) ,diagonal=FALSE) )  #E(y1y2)-mu1mu2
  return(c(th.pr,sigma))
}

#9.5sec...
start.time = Sys.time()
Delta_jacobian <- numDeriv::jacobian(func=compute.moments, x = params, lavmodel = lavmodel) 
end.time = Sys.time()
print(end.time-start.time)



################################################################################
####################  compute derivatives analytically  ########################
################################################################################


###### d_sigma_d_sigma_hat
dbivnorm_wls <- function(x, y, rho) {
  # Derivative of Phi2(x, y, rho) with respect to rho
  # Formula: dPhi2/drho = phi2(x, y, rho) where phi2 is bivariate normal PDF
  if (x == Inf | y == Inf | x == -Inf | y == -Inf) {
    return(0)
  } else {
    return(pbv::dbvnorm(x, y, rho))
  }
}

d_joint_exp_d_sigma_hat_single <- function(c, th, lv, nvar, catvals){
  
  selcols = getCols(lv,nvar)
  
  #-> Ebene: Item zu Item
  cat_combs = expand.grid(1:lv[c[1]],1:lv[c[2]])
  
  vals_var1 = unlist(catvals[c[1]])
  vals_var2 = unlist(catvals[c[2]])
  
  wth1=selcols[c[1],1]:selcols[c[1],2]
  wth2=selcols[c[2],1]:selcols[c[2],2]
  th_var1 = c(-Inf,th[wth1],Inf)
  th_var2 = c(-Inf,th[wth2],Inf)
  
  #--> Ebene Kategorie-zu-Kategorie
  
  d_mu_joint = sum( apply(cat_combs, 1L, function(x){
    s = unlist(x+1)
    x = unlist(x)
    d_p_katkat = sum(dbivnorm_wls(x = th_var1[s[1]], y =th_var2[s[2]], rho = c[3]), 
                   dbivnorm_wls(x = th_var1[s[1]-1], y =th_var2[s[2]], rho = c[3])*-1,
                   dbivnorm_wls(x = th_var1[s[1]], y =th_var2[s[2]-1], rho = c[3])*-1,
                   dbivnorm_wls(x = th_var1[s[1]-1], y =th_var2[s[2]-1], rho = c[3]))
    #print(p_katkat)
    vals_var1[x[1]]*vals_var2[x[2]]*d_p_katkat
  }) )
  
  return(d_mu_joint)
}
d_joint_exp_d_sigma_hat_vec = apply(combs, 2L, function(x) 
  d_joint_exp_d_sigma_hat_single(x, th, lv, nvar, catvals)  )
d_sigma_d_sigma_hat = diag(d_joint_exp_d_sigma_hat_vec)


################################################################################
###### d_sigma_hat_d_lambda
#must be computed element-wise

free_lambda_idx = lavmodel@m.free.idx[[1]]
free_lambda_par = lavmodel@x.free.idx[[1]]

d_vech_sigma_hat_d_lambda <- function(lambda, Psi, free_indices) {
  p <- nrow(lambda)
  m <- ncol(lambda)
  
  # Number of unique off-diagonal elements
  n_sigma <- p * (p - 1) / 2
  n_free <- length(free_indices)
  
  # Initialize Jacobian
  J <- matrix(0, nrow = n_sigma, ncol = n_free)
  if(n_free == 0){return(J)}
  
  # Get off-diagonal indices
  offdiag_idx <- which(lower.tri(matrix(0, p, p), diag = FALSE), arr.ind = TRUE)
  
  for (param_idx in 1:n_free) {
    vec_idx <- free_indices[param_idx]
    a <- ((vec_idx - 1) %% p) + 1
    b <- floor((vec_idx - 1) / p) + 1
    
    # Compute derivative matrix more efficiently
    # d(sigma_hat)/d(lambda_ab) = e_a * (Psi[b, ] %*% t(lambda)) + (lambda %*% Psi[, b]) %*% t(e_a)
    
    # Row a of derivative: Psi[b, ] %*% t(lambda) 
    # This is a row vector of length p
    row_a <- as.vector(Psi[b, ] %*% t(lambda))  # 1 x p
    
    # Column a of derivative: lambda %*% Psi[, b]
    # This is a column vector of length p
    col_a <- as.vector(lambda %*% Psi[, b])  # p x 1
    
    # Build derivative matrix
    deriv_mat <- matrix(0, p, p)
    deriv_mat[a, ] <- deriv_mat[a, ] + row_a
    deriv_mat[, a] <- deriv_mat[, a] + col_a
    
    # Extract off-diagonal elements
    for (row_idx in 1:n_sigma) {
      j <- offdiag_idx[row_idx, 1]
      s <- offdiag_idx[row_idx, 2]
      J[row_idx, param_idx] <- deriv_mat[j, s]
    }
  }
  
  return(J)
}
d_sigma_hat_d_lambda = d_vech_sigma_hat_d_lambda(lambda, Psi, free_lambda_idx)
###
d_sigma_d_lambda = d_sigma_d_sigma_hat  %*% d_sigma_hat_d_lambda 
#compare_d_sigma_d_lambda = Delta[(length(th)+1):nrow(Delta),lavmodel@x.free.idx[[1]]]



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

d_vech_sigma_hat_d_Psi <- function(lambda, free_Psi_idx) {
  p <- nrow(lambda)
  m <- ncol(lambda)
  
  # Number of unique off-diagonal elements in sigma_hat
  n_sigma <- p * (p - 1) / 2  # = 36 for p=9
  
  # Number of free Psi parameters
  n_free <- length(free_Psi_idx)
  
  # Get all vech indices for Psi (lower triangle including diagonal)
  all_vech_idx <- which(lower.tri(matrix(0, m, m), diag = TRUE), arr.ind = TRUE)
  
  # Convert vech indices to vector indices in as.vector(Psi)
  all_vector_idx <- (all_vech_idx[, 2] - 1) * m + all_vech_idx[, 1]
  
  # Create mapping from vector index to vech index for symmetric Psi
  vector_to_vech_map <- rep(NA, m * m)
  for (idx in 1:nrow(all_vech_idx)) {
    a <- all_vech_idx[idx, 1]
    b <- all_vech_idx[idx, 2]
    # Lower triangle: (a,b) with a >= b
    vector_to_vech_map[(b - 1) * m + a] <- idx
    # Upper triangle: (b,a) maps to same vech index
    if (a != b) {
      vector_to_vech_map[(a - 1) * m + b] <- idx
    }
  }
  
  # Map the provided vector indices to vech indices
  vech_indices <- vector_to_vech_map[free_Psi_idx]
  
  # Initialize Jacobian
  J <- matrix(0, nrow = n_sigma, ncol = n_free)
  if(n_free == 0){return(J)}
  
  # Get off-diagonal indices for sigma_hat (j > s, lower triangle)
  offdiag_idx <- which(lower.tri(matrix(0, p, p), diag = FALSE), arr.ind = TRUE)
  
  # Pre-compute lambda columns for efficiency
  lambda_cols <- lapply(1:m, function(i) lambda[, i])
  
  # For each free Psi parameter (in the order provided)
  for (param_idx in 1:n_free) {
    # Get the vech index
    vech_idx <- vech_indices[param_idx]
    
    # Convert vech index to matrix indices (a, b)
    a <- all_vech_idx[vech_idx, 1]  # row index in Psi
    b <- all_vech_idx[vech_idx, 2]  # column index in Psi
    
    # Get lambda columns
    lambda_a <- lambda_cols[[a]]
    lambda_b <- lambda_cols[[b]]
    
    # Compute derivative matrix elements
    if (a == b) {
      # Diagonal element: d(sigma_js)/d(Psi_aa) = lambda_ja * lambda_sa
      # Vectorized computation for all off-diagonal elements
      for (row_idx in 1:n_sigma) {
        j <- offdiag_idx[row_idx, 1]
        s <- offdiag_idx[row_idx, 2]
        J[row_idx, param_idx] <- lambda_a[j] * lambda_a[s]
      }
    } else {
      # Off-diagonal element: d(sigma_js)/d(Psi_ab) = lambda_ja*lambda_sb + lambda_jb*lambda_sa
      for (row_idx in 1:n_sigma) {
        j <- offdiag_idx[row_idx, 1]
        s <- offdiag_idx[row_idx, 2]
        J[row_idx, param_idx] <- lambda_a[j] * lambda_b[s] + lambda_b[j] * lambda_a[s]
      }
    }
  }
  
  return(J)
}

d_sigma_hat_d_Psi = d_vech_sigma_hat_d_Psi(lambda, free_Psi_idx)
d_sigma_d_Psi = d_sigma_d_sigma_hat  %*% d_sigma_hat_d_Psi
#compare_d_sigma_d_Psi = as.matrix(Delta[(length(th)+1):nrow(Delta),
#                                        free_Psi_par])




################################################################################
##### d_joint_exp_d_tau
free_tau_idx = lavmodel@m.free.idx[[6]]
free_tau_par = lavmodel@x.free.idx[[6]]

d_vech_joint_exp_d_tau <- function(th, lv, catvals, nvar, sigma_hat) {
  # Get all item pairs
  pairs <- combn(1:nvar, 2)
  n_pairs <- ncol(pairs)
  
  # Total number of thresholds
  n_th <- length(th)
  
  # Get column indices for each item's thresholds
  selcols <- getCols(lv, nvar)
  
  # Convert to correlation
  corr_matrix <- cov2cor(sigma_hat)
  
  # Initialize Jacobian
  J <- matrix(0, nrow = n_pairs, ncol = n_th)
  
  # For each pair of items
  for (pair_idx in 1:n_pairs) {
    j <- pairs[1, pair_idx]
    s <- pairs[2, pair_idx]
    
    rho <- corr_matrix[j, s]
    denom <- sqrt(1 - rho^2)
    
    # Get thresholds
    th_j_idx <- selcols[j, 1]:selcols[j, 2]
    th_j <- c(-Inf, th[th_j_idx], Inf)
    
    th_s_idx <- selcols[s, 1]:selcols[s, 2]
    th_s <- c(-Inf, th[th_s_idx], Inf)
    
    cat_j <- unlist(catvals[j])
    cat_s <- unlist(catvals[s])
    l_j <- lv[j]
    l_s <- lv[s]
    
    # Derivative w.r.t. thresholds of item j
    for (a in 1:(l_j - 1)) {
      tau_idx <- th_j_idx[a]
      tau_ja <- th[tau_idx]
      
      # Derivative of E(Y_jY_s) w.r.t. tau_ja
      # Only categories k = a and k = a+1 contribute
      
      # Compute contribution from category k = a
      sum_a <- 0
      for (h in 1:l_s) {
        z_upper <- (th_s[h + 1] - rho * tau_ja) / denom
        z_lower <- (th_s[h] - rho * tau_ja) / denom
        cond_prob <- pnorm(z_upper) - pnorm(z_lower)
        sum_a <- sum_a + cat_s[h] * cond_prob
      }
      
      # Compute contribution from category k = a+1 (if it exists)
      if (a < l_j) {
        sum_a1 <- 0
        for (h in 1:l_s) {
          z_upper <- (th_s[h + 1] - rho * tau_ja) / denom
          z_lower <- (th_s[h] - rho * tau_ja) / denom
          cond_prob <- pnorm(z_upper) - pnorm(z_lower)
          sum_a1 <- sum_a1 + cat_s[h] * cond_prob
        }
      }
    
      # Compute the conditional expectation
      cond_exp <- 0
      for (h in 1:l_s) {
        z_upper <- (th_s[h + 1] - rho * tau_ja) / denom
        z_lower <- (th_s[h] - rho * tau_ja) / denom
        cond_prob <- pnorm(z_upper) - pnorm(z_lower)
        cond_exp <- cond_exp + cat_s[h] * cond_prob
      }
      
      # Apply the sign pattern
      J[pair_idx, tau_idx] <- -dnorm(tau_ja) * cond_exp
    }
    
    # Derivative w.r.t. thresholds of item s (by symmetry)
    for (a in 1:(lv[s] - 1)) {
      tau_idx <- th_s_idx[a]
      tau_sa <- th[tau_idx]
      
      # Compute conditional expectation E[Y_j | Y_s^* = tau_sa]
      cond_exp <- 0
      for (k in 1:l_j) {
        z_upper <- (th_j[k + 1] - rho * tau_sa) / denom
        z_lower <- (th_j[k] - rho * tau_sa) / denom
        cond_prob <- pnorm(z_upper) - pnorm(z_lower)
        cond_exp <- cond_exp + cat_j[k] * cond_prob
      }
      
      J[pair_idx, tau_idx] <- -dnorm(tau_sa) * cond_exp
    }
  }
  
  return(J)
}
#d_joint_exp_d_tau <- d_vech_joint_exp_d_tau(th, lv, catvals, nvar, sigma_hat)


##### d_mu_d_tau
#achtung! die response variables muessen gleich große numerische Abstaende zwischendrin haben 
#(sonst ist Ableiung nicht immer d_mu_x_d_tau_xx = -dnorm(tau_xx))
d_mu_d_tau_all <- function(th, lv, nvar) {
  n_th <- length(th)
  selcols <- getCols(lv, nvar)
  J <- matrix(0, nrow = nvar, ncol = n_th)
  phi <- dnorm(th)
  
  for (j in 1:nvar) {
    idx_start <- selcols[j, 1]
    idx_end <- selcols[j, 2]
    n_cat <- lv[j]
    
    if (n_cat > 1) {
      for (a in 1:(n_cat - 1)) {
        tau_idx <- idx_start + a - 1
        J[j, tau_idx] <- -phi[tau_idx]
      }
    }
  }
  
  return(J)
}

# Fully vectorized version
d_sigma_d_tau_vec <- function(th, lv, catvals, nvar, sigma_hat, mu) {
  # Get all item pairs
  pairs <- combn(1:nvar, 2)
  n_pairs <- ncol(pairs)
  
  # Total number of thresholds
  n_th <- length(th)
  
  # Get column indices for each item's thresholds
  selcols <- getCols(lv, nvar)
  
  # Compute d(mu)/d(tau) - matrix of size [nvar × n_th]
  dmu_dtau <- d_mu_d_tau_all(th, lv, nvar)
  
  # Compute d(E(Y_jY_s))/d(tau) - matrix of size [n_pairs × n_th]
  djoint_dtau <- d_vech_joint_exp_d_tau(th, lv, catvals, nvar, sigma_hat)
  
  # Initialize d(sigma)/d(tau)
  J <- matrix(0, nrow = n_pairs, ncol = n_th)
  
  # Vectorized computation for all pairs
  for (pair_idx in 1:n_pairs) {
    j <- pairs[1, pair_idx]
    s <- pairs[2, pair_idx]
    
    # d(sigma_js)/d(tau) = d(joint)/d(tau) - d(mu_j)/d(tau)*mu_s - mu_j*d(mu_s)/d(tau)
    J[pair_idx, ] <- djoint_dtau[pair_idx, ] - 
      dmu_dtau[j, ] * mu[s] - 
      mu[j] * dmu_dtau[s, ]
  }
  
  return(J)
}

d_sigma_d_tau <- d_sigma_d_tau_vec(th, lv, catvals, nvar, sigma_hat, mus)
#compare_d_sigma_d_tau = Delta[(length(th)+1):nrow(Delta),
#                              (length(free_lambda_idx)+1):
#                                (length(free_lambda_idx)+length(th))]



################################################################################
##### Delta zusammenbauen
nth = length(th.pr)
nsigma <- (nvar**2 - nvar)/2
nsat = nth + nsigma

#tau derivatives
d_tau_d_lambda = matrix(0, nrow = nth, ncol = length(free_lambda_par))
d_tau_d_Psi = matrix(0, nrow = nth, ncol = length(free_Psi_par))
d_tau_d_tau = matrix(0, nrow = nth, ncol = length(free_tau_par))                 
diag(d_tau_d_tau) =  -dnorm(th)                                         #CAREFUL! This does not work if threshold parameters are fixed!

#build Delta
Delta = rbind(
cbind(d_tau_d_lambda,d_tau_d_tau,d_tau_d_Psi),
cbind(d_sigma_d_lambda,d_sigma_d_tau,d_sigma_d_Psi)
)
  

#check
Deltadiff = abs(Delta - Delta_jacobian)
all(Deltadiff < 1.0e-6)
#Deltadiff[which(Deltadiff > 1.0e-6)]
















################################################################################
############################### Sandbox ########################################
################################################################################


d_sigma_hat_d_theta <- computeDelta(lavmodel = lavmodel)[[1]] 
#this is just equal to d_sigma_hat_d_theta


################ Numederiv for d_joint_exp_d_tau

compute.moments <- function(th, lavmodel = NULL) {
  mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)   ))
  combs = rbind(  combn(1:nvar,2), lavaan::lav_matrix_vech(sigma_hat,diagonal=FALSE) )           
  joint_exps = apply(combs, 2L, function(x) get_joint_exp(x, th, lv, nvar, catvals)  ) #E(y1y2) 
  return(joint_exps)
}
numderiv_d_sigma_d_tau <- numDeriv::jacobian(func=compute.moments, x = th, lavmodel = lavmodel) 


################ manual computation


#### derivative for dichotomous case
##### d_sigma_12_d_tau_11
#d_E(Y1,Y2)
#d_P(Y1=1,Y2=1)
z = dnorm(th[1]) * pnorm((th[2] - sigma_hat[1,2] * th[1])/sqrt(1-sigma_hat[1,2]**2))
e = z +
#d_P(Y1=1,Y2=2)
2* (dnorm(th[1]) - z) +
#d_P(Y1=2,Y2=1)
2*  -z +
#d_P(Y1=2,Y2=2)
4* (-dnorm(th[1]) + z)

#d_mu1
#d_P(Y1=1), d_P(Y1=2)
dnorm(th[1])
de1 = 1*dnorm(th[1]) + 2*-1*dnorm(th[1])
##d_P(Y2=1)=0, d_P(Y2=2) = 0
de2=0

#d_sigma
d_sigma_d_tau11 = e - de1*mus[2] - mus[1]*de2


##### d_sigma_12_d_tau_21
#d_E(Y1,Y2)
#d_P(Y1=1,Y2=1)
z = dnorm(th[2]) * pnorm((th[1] - sigma_hat[1,2] * th[2])/sqrt(1-sigma_hat[1,2]**2))
e = z +
  #d_P(Y1=1,Y2=2)
  2*  -z +
  #d_P(Y1=2,Y2=1)
  2*   (dnorm(th[2]) - z) +
  #d_P(Y1=2,Y2=2)
  4* (-dnorm(th[2]) + z)

#d_mu1
#d_P(Y1=1), d_P(Y1=2)
dnorm(th[1])
de1 = 0
##d_P(Y2=1)=0, d_P(Y2=2) = 0
de2= 1*dnorm(th[2]) + 2*-1*dnorm(th[2])

#d_sigma
d_sigma_d_tau21 = e - de1*mus[2] - mus[1]*de2



#### derivative for 3 category case
#tau11!!
z1= dnorm(th[1]) * pnorm((th[3] - sigma_hat[1,2] * th[1])/sqrt(1-sigma_hat[1,2]**2)) #11,21
z2= dnorm(th[1]) * pnorm((th[4] - sigma_hat[1,2] * th[1])/sqrt(1-sigma_hat[1,2]**2)) #11,22

e= 
  #d_P(Y1=1,Y2=1)
  1*1*(z1) +
  #d_P(Y1=2,Y2=1)
  2*1*(-z1) +
  #d_P(Y1=3,Y2=1)
  3*1*0 +
  #d_P(Y1=1,Y2=2)
  1*2*(z2 - z1) +
  #d_P(Y1=1,Y2=3)
  1*3*(dnorm(th[1])-z2) +
  #d_P(Y1=2,Y2=2)
  2*2*(-z2 + z1) +
  #d_P(Y1=2,Y2=3)
  2*3*(-dnorm(th[1]) + z2) +
  #d_P(Y1=3,Y2=3)
  3*3*0

#d_mu1
de1 = 1*dnorm(th[1]) + 2*-1*dnorm(th[1]) + 3*0

#d_sigma
d_sigma_d_tau11 = e - de1*mus[2] 



#### derivative for 4 category case!!!




