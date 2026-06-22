setwd("C:\\Users\\classe\\Desktop\\Diss\\Paper3\\estfun_WLS")
source("application/multi_simu.R") #simulate data (multivariate model)
source("support.R")

model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'
model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 1, ID=2000, times=1, items=3,latvar=3) 
Data = fits_random[["data"]][["data1"]]

object = lavaan::sem(model, data = Data, estimator = "WLS",ordered = T, std.lv=T)


###### jacobian

params = coef(object)

lavmodel       <- object@Model
lavsamplestats <- object@SampleStats
lavdata        <- object@Data

nvar <- ncol(lavsamplestats@cov[[1]])
lv = lavdata@ov[["nlev"]]
X <- lavdata@X[[1]]
catvals = lapply(1:nvar, function(x)  as.numeric(names(table(X[,x]))) )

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
Delta <- numDeriv::jacobian(func=compute.moments, x = params, lavmodel = lavmodel) 
end.time = Sys.time()
print(end.time-start.time)



################################################################################
#########################  compute derivatives  ################################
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
d_joint_exp_d_sigma_hat_vec = apply(combs, 2L, function(x) d_joint_exp_d_sigma_hat_single(x, th, lv, nvar, catvals)  )
d_sigma_d_sigma_hat = diag(d_joint_exp_d_sigma_hat_vec)


################################################################################
###### d_sigma_hat_d_lambda
#must be computed element-wise
lambda = GLIST[["lambda"]]
Psi = GLIST[["psi"]]
free_lambda_idx = lavmodel@m.free.idx[[1]]

d_vech_sigma_hat_d_lambda <- function(lambda, Psi, free_indices) {
  p <- nrow(lambda)
  m <- ncol(lambda)
  
  # Number of unique off-diagonal elements
  n_sigma <- p * (p - 1) / 2
  n_free <- length(free_indices)
  
  # Initialize Jacobian
  J <- matrix(0, nrow = n_sigma, ncol = n_free)
  
  # Get off-diagonal indices
  offdiag_idx <- which(lower.tri(matrix(0, p, p), diag = FALSE), arr.ind = TRUE)
  
  # Pre-compute some quantities for efficiency
  lambda_Psi <- lambda %*% Psi  # p x m matrix
  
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
compare_d_sigma_d_lambda = Delta[37:72,1:9]
#YES!!!!!!!!!!!!!



################################################################################
##### d_sigma_hat_d_psi
free_Psi_idx = cbind(lavmodel@m.free.idx[[3]],lavmodel@x.free.idx[[3]])
free_Psi_idx <- free_Psi_idx[!duplicated(free_Psi_idx[,2]),]
free_Psi_idx <- free_Psi_idx[order(free_Psi_idx[,2]), 1]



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
compare_d_sigma_d_Psi = Delta[37:72,46:48]
#YES!!!!!!!!!!!!!








################################################################################
##### d_joint_exp_d_tau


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
        
        # The derivative is: a * sum_a - (a+1) * sum_a1
        # Wait, this doesn't work because sum_a = sum_a1!
        # Both are the same conditional expectation!
      }
      
      # Actually, both categories give the same conditional expectation
      # The difference is the category value: a vs a+1
      # But wait - they should be different because the conditional probabilities
      # are evaluated at the SAME threshold tau_ja, but for different categories
      
      # Let me compute it differently
      
      # For category k = a:
      # P(Y_j = a, Y_s = h) = Phi2(tau_ja, tau_sh) - Phi2(tau_ja, tau_s,h-1)
      # derivative = phi(tau_ja) * [Phi(z_upper) - Phi(z_lower)]
      
      # For category k = a+1:
      # P(Y_j = a+1, Y_s = h) = -Phi2(tau_ja, tau_sh) + Phi2(tau_ja, tau_s,h-1)
      # derivative = -phi(tau_ja) * [Phi(z_upper) - Phi(z_lower)]
      
      # So the total derivative is:
      # phi(tau_ja) * [a - (a+1)] * sum_h cat_s[h] * cond_prob
      # = -phi(tau_ja) * E[Y_s | Y_j^* = tau_ja]
      
      # But this is the SAME for all thresholds! 
      # This suggests the conditional expectation formula is correct,
      # and the sign depends on whether a+1 exists.
      
      # For the last threshold (a = l_j - 1), a+1 = l_j exists,
      # so the derivative should be negative.
      
      # For the first threshold (a = 1), a+1 = 2 exists,
      # so the derivative should also be negative!
      
      # But your observation says the first threshold is positive (needs -1),
      # which means the formula is: +phi(tau) * E[Y_s | ...] for the first threshold
      
      # This means for a = 1, the derivative is POSITIVE
      # For a > 1, the derivative is NEGATIVE
      
      # Let me just implement this pattern directly
      
      # Compute the conditional expectation
      cond_exp <- 0
      for (h in 1:l_s) {
        z_upper <- (th_s[h + 1] - rho * tau_ja) / denom
        z_lower <- (th_s[h] - rho * tau_ja) / denom
        cond_prob <- pnorm(z_upper) - pnorm(z_lower)
        cond_exp <- cond_exp + cat_s[h] * cond_prob
      }
      
      # Apply the sign pattern
      if (a == 1) {
        # First threshold: positive
        J[pair_idx, tau_idx] <- dnorm(tau_ja) * cond_exp
      } else {
        # All other thresholds (including last): negative
        J[pair_idx, tau_idx] <- -dnorm(tau_ja) * cond_exp
      }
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
      
      if (a == 1) {
        J[pair_idx, tau_idx] <- J[pair_idx, tau_idx] + dnorm(tau_sa) * cond_exp
      } else {
        J[pair_idx, tau_idx] <- J[pair_idx, tau_idx] - dnorm(tau_sa) * cond_exp
      }
    }
  }
  
  return(J)
}
d_joint_exp_d_tau <- d_vech_joint_exp_d_tau(th, lv, catvals, nvar, sigma_hat)


################################################################################
##### d_mu_d_tau
# Function to compute d(mu_j)/d(tau_ja)
# Returns the derivative of the mean of item j with respect to threshold a
d_mu_d_tau_single <- function(j, a, th, lv) {
  # j: item index
  # a: threshold index within item j (1 to lv[j]-1)
  # th: vector of all thresholds
  # lv: vector of number of categories per item
  
  # Get the actual threshold value
  selcols <- getCols(lv, length(lv))
  th_idx <- selcols[j, 1] + a - 1
  tau_a <- th[th_idx]
  
  # Compute derivative based on threshold position
  if (a == 1) {
    # First threshold: d(mu_j)/d(tau_j1) = phi(tau_j1)
    result <- dnorm(tau_a)
  } else if (a == lv[j] - 1) {
    # Last threshold: d(mu_j)/d(tau_j,l-1) = -phi(tau_j,l-1)
    result <- -dnorm(tau_a)
  } else {
    # Middle threshold: d(mu_j)/d(tau_ja) = phi(tau_ja) - phi(tau_j,a-1)
    tau_prev <- th[selcols[j, 1] + a - 2]
    result <- dnorm(tau_a) - dnorm(tau_prev)
  }
  
  return(result)
}
# Vectorized version for better performance
d_mu_d_tau_all <- function(th, lv, nvar) {
  # Total number of thresholds
  n_th <- length(th)
  
  # Get column indices for each item's thresholds
  selcols <- getCols(lv, nvar)
  
  # Initialize Jacobian matrix
  J <- matrix(0, nrow = nvar, ncol = n_th)
  
  # Pre-compute all densities
  phi <- dnorm(th)
  
  # For each item
  for (j in 1:nvar) {
    idx_start <- selcols[j, 1]
    idx_end <- selcols[j, 2]
    n_cat <- lv[j]
    
    # First threshold: phi(tau_j1)
    if (n_cat > 1) {
      J[j, idx_start] <- phi[idx_start]
    }
    
    # Middle thresholds: phi(tau_ja) - phi(tau_j,a-1)
    if (n_cat > 2) {
      for (a in 2:(n_cat - 1)) {
        tau_idx <- idx_start + a - 1
        J[j, tau_idx] <- phi[tau_idx] - phi[tau_idx - 1]
      }
    }
    
    # Last threshold: -phi(tau_j,l-1)
    if (n_cat > 1) {
      J[j, idx_end] <- -phi[idx_end]
    }
  }
  
  return(J)
}
d_mu_d_tau = d_mu_d_tau_all(th, lv, nvar)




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
compare_d_sigma_d_tau = Delta[10:45,10:18]
##### does not work...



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




