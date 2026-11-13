
################################ my code

library(lavaan)


getCols <- function(lv,nvar){
  maxcols = mincols = c()
  maxcol = mincol = 0
  for(i in 1:nvar){
    mincol = maxcol+1
    maxcol = maxcol + lv[i]-1
    mincols = c(mincols,mincol)
    maxcols = c(maxcols,maxcol)
  }
  return(cbind(mincols,maxcols))
}


get_mus <- function(var, th, lv, nvar,  catvals){  
  
  selcols = getCols(lv,nvar)
  cols = selcols[var,1]:selcols[var,2]
  p.item = th[cols] 
  catprobs.item = sapply(1:lv[var], function(x){
    if(x==1) {
      prob_cat = pnorm(p.item[1])
    }
    else if(x==lv[var]) {
      prob_cat = pnorm(tail(p.item, n=1)*-1)
    } else{ 
      prob_cat = pnorm(p.item[x]) - 
        pnorm(p.item[x-1])   
    }
    return(prob_cat)
  }) 
  
  
  
  mu = sum(sapply(1:lv[var], function(y){
    catvals[[var]][y] * catprobs.item[y]
  }))
  
  
  return(mu)
}


pbivnorm_wls <- function(x,y,rho){
  if(x==Inf & y==Inf){return(1)}
  else if(x==-Inf | y==-Inf){return(0)}
  else if(x==Inf){return(   pnorm(y)    )}
  else if(y==Inf){return(   pnorm(x)    )}
  else {return(  pbv::pbvnorm(x = x, y = y, rho = rho)   )} 
}


get_joint_exp <- function(c, th, lv, nvar, catvals){
  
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
  
  mu_joint = sum( apply(cat_combs, 1L, function(x){
    s = unlist(x+1)
    x = unlist(x)
    p_katkat = sum(pbivnorm_wls(x = th_var1[s[1]], y =th_var2[s[2]], rho = c[3]), 
                   pbivnorm_wls(x = th_var1[s[1]-1], y =th_var2[s[2]], rho = c[3])*-1,
                   pbivnorm_wls(x = th_var1[s[1]], y =th_var2[s[2]-1], rho = c[3])*-1,
                   pbivnorm_wls(x = th_var1[s[1]-1], y =th_var2[s[2]-1], rho = c[3]))
    #print(p_katkat)
    vals_var1[x[1]]*vals_var2[x[2]]*p_katkat
  }) )
  
  return(mu_joint)
}



get_sigmas_indi <- function(item1, item2, cat1, cat2, th, lv, nvar, sigma_hat){
  # Get the correlation between the two items from sigma_hat
  rho <- sigma_hat[item1, item2]
  
  # Get column indices for each item's thresholds
  selcols <- getCols(lv, nvar)
  wth1_start <- selcols[item1, 1]
  wth1_end <- selcols[item1, 2]
  wth2_start <- selcols[item2, 1]
  wth2_end <- selcols[item2, 2]
  
  # Extract thresholds as vectors
  th1 <- th[wth1_start:wth1_end]
  th2 <- th[wth2_start:wth2_end]
  
  # Calculate bivariate probability P(y_jk, y_sh)
  p_katkat <- pbv::pbvnorm(x = -th1[cat1], y = -th2[cat2], rho = rho)
  
  # Calculate sigma_indi = P(y_jk, y_sh) - mu_jk * mu_sh
  sigma_indi <- p_katkat - pnorm(-th1[cat1]) * pnorm(-th2[cat2])
  
  return(sigma_indi)
}

# Cumulative dummies I(x > k) for item `num`.
# A missing response gives NA in ALL dummies of that item.
doDummySingleVar <- function(X, lv, ntot, num){
  x    <- X[, num]
  minx <- min(x, na.rm = TRUE)                 # was min(x) -> NA with missings
  cuts <- minx:(minx + lv[num] - 2)            # same cut points as before
  Xd   <- vapply(cuts, function(k) as.numeric(x > k), numeric(length(x)))  # NA > k -> NA
  matrix(Xd, nrow = ntot, ncol = lv[num] - 1)
}





#################### analytical derivative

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



computeDelta_GEE <- function(th, lv, catvals, nvar, sigma_hat, mus, combs, lavmodel, GLIST){
  
  #matrices
  lambda = GLIST[["lambda"]]
  Psi = GLIST[["psi"]]
  th = as.vector(GLIST[["tau"]])
  
  #parameter indices
  free_tau_idx = lavmodel@m.free.idx[[6]]
  free_tau_par = lavmodel@x.free.idx[[6]]
  free_lambda_idx = lavmodel@m.free.idx[[1]]
  free_lambda_par = lavmodel@x.free.idx[[1]]
  free_Psi_idx = cbind(lavmodel@m.free.idx[[3]],lavmodel@x.free.idx[[3]])
  if(nrow(free_Psi_idx) > 1){
    free_Psi_idx <- free_Psi_idx[!duplicated(free_Psi_idx[,2]),]
    free_Psi_par <- free_Psi_idx[order(free_Psi_idx[,2]), 2]
    free_Psi_idx <- free_Psi_idx[order(free_Psi_idx[,2]), 1]
  } else {
    free_Psi_par <- free_Psi_idx[, 2]
    free_Psi_idx <- free_Psi_idx[, 1] 
  }
  
  #compute derivative matrices
  # sigma derivatives
  
  d_joint_exp_d_sigma_hat_vec = apply(combs, 2L, function(x) 
    d_joint_exp_d_sigma_hat_single(x, th, lv, nvar, catvals)  )
  d_sigma_d_sigma_hat = diag(d_joint_exp_d_sigma_hat_vec)
  
  d_sigma_hat_d_lambda = d_vech_sigma_hat_d_lambda(lambda, Psi, free_lambda_idx)
  d_sigma_d_lambda = d_sigma_d_sigma_hat  %*% d_sigma_hat_d_lambda 
  
  d_sigma_hat_d_Psi = d_vech_sigma_hat_d_Psi(lambda, free_Psi_idx)
  d_sigma_d_Psi = d_sigma_d_sigma_hat  %*% d_sigma_hat_d_Psi
  d_sigma_d_tau = d_sigma_d_tau_vec(th, lv, catvals, nvar, sigma_hat, mus)      #CAREFUL! This does not work if threshold parameters are fixed! 
  
  #tau derivatives
  d_tau_d_lambda = matrix(0, nrow = length(th), ncol = length(free_lambda_par))
  d_tau_d_Psi = matrix(0, nrow = length(th), ncol = length(free_Psi_par))
  d_tau_d_tau = matrix(0, nrow = length(th), ncol = length(free_tau_par))       #CAREFUL! This does not work if threshold parameters are fixed!                
  diag(d_tau_d_tau) =  -dnorm(th) 
  
  #build Delta
  Delta = rbind(
    cbind(d_tau_d_lambda,d_tau_d_tau,d_tau_d_Psi),
    cbind(d_sigma_d_lambda,d_sigma_d_tau,d_sigma_d_Psi)
  )
  
  return(Delta)
  
  
}



















################################################################################
################################ lavaan code
lav_object_inspect_npar <- function(object, type = "free") {
  
  if(type == "free") {
    npar <- sum(object@ParTable$free > 0L &
                  !duplicated(object@ParTable$free))
  } else {
    npar <- length(object@ParTable$lhs)
  }
  
  npar
}

inv.chol <- function(S, logdet=FALSE) {
  cS <- chol(S)
  #if( inherits(cS, "try-error") ) {
  #    print(S)
  #    warning("lavaan WARNING: symmetric matrix is not positive symmetric!")
  #}
  S.inv <- chol2inv( cS )
  if(logdet) {
    diag.cS <- diag(cS)
    attr(S.inv, "logdet") <- sum(log(diag.cS*diag.cS))
  }
  S.inv
}


lav_object_inspect_coef <- function(object, type = "free",
                                    add.labels = FALSE, add.class = FALSE) {
  
  if(type == "user" || type == "all") {
    type <- "user"
    idx <- 1:length( object@ParTable$lhs )
  } else if(type == "free") {
    #idx <- which(object@ParTable$free > 0L & !duplicated(object@ParTable$free))
    idx <- which(object@ParTable$free > 0L)
  } else {
    stop("lavaan ERROR: argument `type' must be one of free or user")
  }
  EST <- lav_object_inspect_est(object)
  cof <- EST[idx]
  
  # labels?
  if(add.labels) {
    names(cof) <- lav_partable_labels(object@ParTable, type = type)
  }
  
  # class
  if(add.class) {
    class(cof) <- c("lavaan.vector", "numeric")
  }
  
  cof
}


lav_object_inspect_est <- function(object, unrotated = FALSE) {
  
  if(inherits(object, "lavaan")) {
    # from 0.5-19, they are in the partable
    if(!is.null(object@ParTable$est)) {
      if(unrotated) {
        OUT <- object@ParTable$est.unrotated
      } else {
        OUT <- object@ParTable$est
      }
    } else if(.hasSlot(object, "Fit")) {
      # in < 0.5-19, we should look in @Fit@est
      OUT <- object@Fit@est
    } else {
      PT <- parTable(object)
      OUT <- rep(as.numeric(NA), length(PT$lhs))
    }
  } else {
    # try generic coef()
    OUT <- coef(object, type = "user")
    if(is.matrix(OUT)) {
      # lavaanList?
      OUT <- rowMeans(OUT)
    }
  }
  
  OUT
}

computeSigmaHat <- function(lavmodel = NULL, GLIST = NULL, extra = FALSE,
                            delta = TRUE, debug = FALSE) {
  # state or final?
  if (is.null(GLIST)) GLIST <- lavmodel@GLIST
  
  nmat <- lavmodel@nmat
  nvar <- lavmodel@nvar
  nblocks <- lavmodel@nblocks
  representation <- lavmodel@representation
  
  # return a list
  Sigma.hat <- vector("list", length = nblocks)
  
  for (g in 1:nblocks) {
    # which mm belong to group g?
    mm.in.group <- 1:nmat[g] + cumsum(c(0, nmat))[g]
    MLIST <- GLIST[mm.in.group]
    
    if (representation == "LISREL") {
      Sigma.hat[[g]] <- computeSigmaHat.LISREL(
        MLIST = MLIST,
        delta = delta
      )
    } else if (representation == "RAM") {
      Sigma.hat[[g]] <- lav_ram_sigmahat(MLIST = MLIST, delta = delta)
    } else {
      stop("only LISREL and RAM representation has been implemented for now")
    }
    if (debug) print(Sigma.hat[[g]])
    
    if (extra) {
      # check if matrix is positive definite
      ev <- eigen(Sigma.hat[[g]], symmetric = TRUE, only.values = TRUE)$values
      if (any(ev < sqrt(.Machine$double.eps)) || sum(ev) == 0) {
        Sigma.hat.inv <- MASS::ginv(Sigma.hat[[g]])
        Sigma.hat.log.det <- log(.Machine$double.eps)
        attr(Sigma.hat[[g]], "po") <- FALSE
        attr(Sigma.hat[[g]], "inv") <- Sigma.hat.inv
        attr(Sigma.hat[[g]], "log.det") <- Sigma.hat.log.det
      } else {
        ## since we already do an 'eigen' decomposition, we should
        ## 'reuse' that information, instead of doing a new cholesky?
        # EV <- eigen(Sigma.hat[[g]], symmetric = TRUE)
        # Sigma.hat.inv <- tcrossprod(EV$vectors / rep(EV$values,
        #        each = length(EV$values)), EV$vectors)
        # Sigma.hat.log.det <- sum(log(EV$values))
        
        ## --> No, chol() is much (x2) times faster
        Sigma.hat.inv <- inv.chol(Sigma.hat[[g]], logdet = TRUE)
        Sigma.hat.log.det <- attr(Sigma.hat.inv, "logdet")
        
        attr(Sigma.hat[[g]], "po") <- TRUE
        attr(Sigma.hat[[g]], "inv") <- Sigma.hat.inv
        attr(Sigma.hat[[g]], "log.det") <- Sigma.hat.log.det
      }
    }
  } # nblocks
  
  Sigma.hat
}


setResidualElements.LISREL <- function(MLIST = NULL,
                                       num.idx = NULL,
                                       ov.y.dummy.ov.idx = NULL,
                                       ov.y.dummy.lv.idx = NULL) {
  # remove num.idx from ov.y.dummy.*
  if (length(num.idx) > 0L && length(ov.y.dummy.ov.idx) > 0L) {
    n.idx <- which(ov.y.dummy.ov.idx %in% num.idx)
    if (length(n.idx) > 0L) {
      ov.y.dummy.ov.idx <- ov.y.dummy.ov.idx[-n.idx]
      ov.y.dummy.lv.idx <- ov.y.dummy.lv.idx[-n.idx]
    }
  }
  
  # force non-numeric theta elements to be zero
  if (length(num.idx) > 0L) {
    diag(MLIST$theta)[-num.idx] <- 0.0
  } else {
    diag(MLIST$theta) <- 0.0
  }
  if (length(ov.y.dummy.ov.idx) > 0L) {
    MLIST$psi[cbind(ov.y.dummy.lv.idx, ov.y.dummy.lv.idx)] <- 0.0
  }
  
  # special case: PSI=0, and lambda=I (eg ex3.12)
  if (ncol(MLIST$psi) > 0L &&
      sum(diag(MLIST$psi)) == 0.0 && all(diag(MLIST$lambda) == 1)) {
    ### FIXME: more elegant/general solution??
    diag(MLIST$psi) <- 1
    Sigma.hat <- computeSigmaHat.LISREL(MLIST = MLIST, delta = FALSE)
    diag.Sigma <- diag(Sigma.hat) - 1.0
  } else if (ncol(MLIST$psi) == 0L) {
    diag.Sigma <- rep(0, ncol(MLIST$theta))
  } else {
    Sigma.hat <- computeSigmaHat.LISREL(MLIST = MLIST, delta = FALSE)
    diag.Sigma <- diag(Sigma.hat)
  }
  
  if (is.null(MLIST$delta)) {
    delta <- rep(1, length(diag.Sigma))
  } else {
    delta <- MLIST$delta
  }
  # theta = DELTA^(-2) - diag( LAMBDA (I-B)^-1 PSI (I-B)^-T t(LAMBDA) )
  RESIDUAL <- as.vector(1 / (delta * delta) - diag.Sigma)
  if (length(num.idx) > 0L) {
    diag(MLIST$theta)[-num.idx] <- RESIDUAL[-num.idx]
  } else {
    diag(MLIST$theta) <- RESIDUAL
  }
  
  # move ov.y.dummy 'RESIDUAL' elements from THETA to PSI
  if (length(ov.y.dummy.ov.idx) > 0L) {
    MLIST$psi[cbind(ov.y.dummy.lv.idx, ov.y.dummy.lv.idx)] <-
      MLIST$theta[cbind(ov.y.dummy.ov.idx, ov.y.dummy.ov.idx)]
    MLIST$theta[cbind(ov.y.dummy.ov.idx, ov.y.dummy.ov.idx)] <- 0.0
  }
  
  MLIST
}


computeSigmaHat.LISREL <- function(MLIST = NULL,
                                   delta = TRUE) {
  LAMBDA <- MLIST$lambda
  nvar <- nrow(LAMBDA)
  PSI <- MLIST$psi
  THETA <- MLIST$theta
  BETA <- MLIST$beta
  
  # beta?
  if (is.null(BETA)) {
    LAMBDA..IB.inv <- LAMBDA
  } else {
    IB.inv <- .internal_get_IB.inv(MLIST = MLIST)
    LAMBDA..IB.inv <- LAMBDA %*% IB.inv
  }
  
  # compute V(Y*|x_i)
  VYx <- tcrossprod(LAMBDA..IB.inv %*% PSI, LAMBDA..IB.inv) + THETA
  
  # if delta, scale
  if (delta && !is.null(MLIST$delta)) {
    DELTA <- diag(MLIST$delta[, 1L], nrow = nvar, ncol = nvar)
    VYx <- DELTA %*% VYx %*% DELTA
  }
  
  VYx
}

# 6) VYetax
# V(Y | eta_i, x_i) = THETA
computeVYetax.LISREL <- function(MLIST = NULL, delta = TRUE) {
  VYetax <- MLIST$theta
  nvar <- nrow(MLIST$theta)
  
  # if delta, scale
  if (delta && !is.null(MLIST$delta)) {
    DELTA <- diag(MLIST$delta[, 1L], nrow = nvar, ncol = nvar)
    VYetax <- DELTA %*% VYetax %*% DELTA
  }
  
  VYetax
}

# (avoiding a copy of lavmodel)
lav_model_x2glist <- function(lavmodel = NULL, x = NULL,
                              type = "free", set_delta = TRUE,
                              m_el_idx = NULL, x_el_idx = NULL) {
  correlation <- lavmodel@correlation
  
  glist <- lavmodel@GLIST
  for (mm in seq_along(glist)) {
    # skip empty matrix
    if (nrow(glist[[mm]]) == 0L) {
      next
    }
    if (type == "free") {
      m_el_idx_1 <- lavmodel@m.free.idx[[mm]]
      x_el_idx_1 <- lavmodel@x.free.idx[[mm]]
    } else if (type == "unco") {
      m_el_idx_1 <- lavmodel@m.free.idx[[mm]]
      x_el_idx_1 <- lavmodel@x.unco.idx[[mm]]
    } else if (type == "full") {
      if (lavmodel@isSymmetric[mm]) {
        n <- ncol(glist[[mm]])
        m_el_idx_1 <- lav_mat_vech_idx(n)
      } else {
        m_el_idx_1 <- seq_along(glist[[mm]])
      }
      x_el_idx_1 <- seq_along(m_el_idx)
      if (mm > 1) x_el_idx_1 <- x_el_idx_1 + sum(lavmodel@mmSize[1:(mm - 1)])
    } else if (type == "custom") {
      # nothing to do, m.el.idx and x.el.idx should be given
      m_el_idx_1 <- m_el_idx[[mm]]
      x_el_idx_1 <- x_el_idx[[mm]]
    }
    
    # assign
    glist[[mm]][m_el_idx_1] <- x[x_el_idx_1]
    
    # make symmetric (if full)
    if (type == "full" && lavmodel@isSymmetric[mm]) {
      t_1 <- t(glist[[mm]])
      glist[[mm]][upper.tri(glist[[mm]])] <- t_1[upper.tri(t_1)]
    }
  }
  
  #    # theta parameterization: delta must be reset!
  #    if((lavmodel@categorical || correlation) && setDelta &&
  #       lavmodel@parameterization == "theta") {
  #        nmat <- lavmodel@nmat
  #        for(g in 1:lavmodel@nblocks) {
  #            # which mm belong to group g?
  #            mm.in.group <- 1:nmat[g] + cumsum(c(0L,nmat))[g]
  #            GLIST[mm.in.group] <-
  #                lav_lisrel_delta(MLIST = GLIST[mm.in.group],
  #                    num.idx = lavmodel@num.idx[[g]])
  #        }
  #    }
  

  
  # in 0.6-13: we always set theta/delta
  if ((lavmodel@categorical || correlation) && set_delta) {
    nmat <- lavmodel@nmat
    if (lavmodel@representation == "LISREL") {
      for (g in 1:lavmodel@nblocks) {
        # which mm belong to group g?
        mm_in_group <- 1:nmat[g] + cumsum(c(0L, nmat))[g]
        
        if (lavmodel@parameterization == "delta") {
          glist[mm_in_group] <-
            lav_lisrel_residual_variances(
              mlist = glist[mm_in_group],
              num_idx = lavmodel@num.idx[[g]],
              ov_y_dummy_ov_idx = lavmodel@ov.y.dummy.ov.idx[[g]],
              ov_y_dummy_lv_idx = lavmodel@ov.y.dummy.lv.idx[[g]],
              marginal = correlation && lavmodel@conditional.x,
              unit_target = correlation && lav_model_delta_free(lavmodel)
            )
        } else if (lavmodel@parameterization == "theta") {
          glist[mm_in_group] <-
            lav_lisrel_delta(
              mlist = glist[mm_in_group],
              num_idx = lavmodel@num.idx[[g]]
            )
        }
      } # blocks
    } else {
      cat("FIXME: deal with theta elements in the categorical case (RAM)")
    }
  }
  
  glist
}

#             YR 01 Nov 2024: for non-acyclic models: use optimization
lav_lisrel_residual_variances <- function(mlist = NULL,
                                          num_idx = NULL,
                                          ov_y_dummy_ov_idx = NULL,
                                          ov_y_dummy_lv_idx = NULL,
                                          ov_only = TRUE,
                                          tol = .Machine$double.eps,
                                          debug = FALSE,
                                          marginal = FALSE,
                                          unit_target = FALSE) {
  # continuous correlation structure + conditional.x: the unit-variance
  # constraint applies to the MARGINAL (joint) variances, so the exogenous
  # contribution GAMMA cov.x GAMMA' must be included when completing the
  # residual variances: fold it into PSI, run the usual completion, and
  # take it out again (the completion only modifies diagonal elements)
  if (marginal && !is.null(mlist$gamma) && !is.null(mlist$cov.x) &&
      ncol(mlist$gamma) > 0L) {
    add <- mlist$gamma %*% mlist$cov.x %*% t(mlist$gamma)
    mlist$psi <- mlist$psi + add
    mlist <- lav_lisrel_residual_variances(
      mlist = mlist, num_idx = num_idx,
      ov_y_dummy_ov_idx = ov_y_dummy_ov_idx,
      ov_y_dummy_lv_idx = ov_y_dummy_lv_idx,
      ov_only = ov_only, tol = tol, debug = debug,
      marginal = FALSE, unit_target = unit_target
    )
    mlist$psi <- mlist$psi - add
    return(mlist)
  }
  
  mm_beta <- mlist$beta
  mm_psi <- mlist$psi
  if (is.null(mlist$delta)) {
    delta <- rep(1, nrow(mlist$lambda))
  } else {
    delta <- mlist$delta
  }
  
  # remove num.idx from ov.y.dummy.*
  if (length(num_idx) > 0L && length(ov_y_dummy_ov_idx) > 0L) {
    n_idx <- which(ov_y_dummy_ov_idx %in% num_idx)
    if (length(n_idx) > 0L) {
      ov_y_dummy_ov_idx <- ov_y_dummy_ov_idx[-n_idx]
      ov_y_dummy_lv_idx <- ov_y_dummy_lv_idx[-n_idx]
    }
  }
  
  # if delta, the target may not be unity, but DELTA^(-2); in the
  # D-augmented ML mode (unit_target = TRUE) the target IS unity:
  # Sigma* = P is the correlation matrix and the FREE delta parameters
  # carry the scales (Sigma_obs = Delta P Delta)
  if (unit_target) {
    target_all <- rep(1, length(delta))
  } else {
    target_all <- 1 / (delta * delta) # often the unit vector
  }
  target_psi <- rep(1, nrow(mm_psi))
  if (length(ov_y_dummy_ov_idx) > 0L) {
    target_psi[ov_y_dummy_lv_idx] <- target_all[ov_y_dummy_ov_idx]
  }
  
  # phase 1: set (residual) variances in psi
  if (is.null(mm_beta) && length(ov_y_dummy_ov_idx) > 0L) {
    # no BETA matrix, but dummy-y variances in PSI (e.g. conditional.x
    # path models, where the slopes live in GAMMA): with no regressions
    # among the (dummy) lv's, the dummy-y variance simply equals its
    # target value
    y_idx <- ov_y_dummy_lv_idx
    mm_psi[cbind(y_idx, y_idx)] <- target_psi[y_idx]
  } else if (!is.null(mm_beta) && length(ov_y_dummy_ov_idx) > 0L) {
    abs_beta <- abs(mlist$beta)
    x_idx <- which(apply(abs_beta, 1L, sum) == 0)
    if (ov_only) {
      y_idx <- ov_y_dummy_lv_idx
      # remove x.idx elements (fixed.x = FALSE)
      if (any(y_idx %in% x_idx)) {
        y_idx <- y_idx[-which(y_idx %in% x_idx)]
      }
    } else {
      y_idx <- which(apply(abs_beta, 1L, sum) != 0)
    }
    
    nr <- nrow(mm_beta)
    ib <- -mm_beta
    ib[lav_mat_diag_idx(nr)] <- 1
    ib_inv <- solve(ib)
    
    
    # check if BETA is acyclic
    if (!lav_graph_is_acyclic(mm_beta)) {
      # damn, we have a cyclic model; use nlminb()
      mm_psi <- lav_mlist_target_psi(
        ib_inv = ib_inv, mm_psi = mm_psi,
        target_psi = target_psi, y_idx = y_idx
      )
    } else {
      # for an acyclic model, we should be able to find the
      # residual analytically; simply by computing the model-based
      # total variances of the RHS of each regression, and set the
      # residual of the y variable so that it is exactly equal to unity
      # (yes, this will result in negative residual variances if needed)
      
      # ideally, we first sort the variables 'in topological order'; then
      # we need only one run; but here we are somewhat lazy, and we
      # use a few runs, each time setting more variables right
      
      # get ancestors list for each node/variable
      ancestors <- lav_graph_get_ancestors(mm_beta)
      
      # for each y variable, compute IB.inv %*% psi %*% t(IB.inv), without y
      ny <- length(y_idx)
      max_rep <- ny * 4
      for (rep in seq_len(max_rep)) {
        if (debug) {
          cat("rep = ", rep, "\n")
        }
        # check current diagonal
        current_diag <- diag(ib_inv %*% mm_psi %*% t(ib_inv))
        if (debug) {
          cat("target.psi   = ", target_psi[y_idx], "\n")
          cat("current.diag = ", current_diag[y_idx], "\n")
        }
        if (all(abs(current_diag[y_idx] - target_psi[y_idx]) < tol)) {
          # we are done, bail out
          break
        }
        for (i in seq_len(ny)) {
          this_y_idx <- y_idx[i]
          this_x_idx <- ancestors[[this_y_idx]]
          ib_inv_y <- ib_inv[this_y_idx, this_x_idx, drop = FALSE]
          psi_x <- mm_psi[this_x_idx, this_x_idx, drop = FALSE]
          var_y <- drop(ib_inv_y %*% psi_x %*% t(ib_inv_y))
          mm_psi[this_y_idx, this_y_idx] <- target_psi[this_y_idx] - var_y
        }
      }
      
      # final check?
      current_diag <- diag(ib_inv %*% mm_psi %*% t(ib_inv))
      if (debug) {
        cat("final current.diag = ", current_diag[y_idx], "\n")
      }
      # don't be too strict here
      if (any(abs(current_diag[y_idx] - target_psi[y_idx]) > sqrt(tol))) {
        # as a last resort, use optimization
        mm_psi <- lav_mlist_target_psi(
          ib_inv = ib_inv, mm_psi = mm_psi,
          target_psi = target_psi, y_idx = y_idx
        )
      }
    } # acyclic
  } # phase 1
  
  # store PSI
  mlist$psi <- mm_psi
  
  # phase 2: set residual variances in theta
  
  # force non-numeric theta elements to be zero
  if (length(num_idx) > 0L) {
    diag(mlist$theta)[-num_idx] <- 0.0
  } else {
    diag(mlist$theta) <- 0.0
  }
  
  sigma_hat <- lav_lisrel_sigma(mlist = mlist, delta = FALSE)
  diag_sigma <- diag(sigma_hat)
  # theta = DELTA^(-2) - diag( LAMBDA (I-B)^-1 PSI (I-B)^-T t(LAMBDA) )
  theta_diag <- target_all - diag_sigma
  not_idx <- unique(c(num_idx, ov_y_dummy_ov_idx))
  if (length(not_idx) > 0L) {
    diag(mlist$theta)[-not_idx] <- theta_diag[-not_idx]
  } else {
    diag(mlist$theta) <- theta_diag
  }
  
  mlist
}


lav_lisrel_sigma <- function(mlist = NULL, delta = TRUE) {
  mm_lambda <- mlist$lambda
  nvar <- nrow(mm_lambda)
  mm_psi <- mlist$psi
  mm_theta <- mlist$theta
  mm_beta <- mlist$beta
  mm_wmat <- mlist$wmat
  
  # standard: no composites
  if (is.null(mm_wmat)) {
    # beta?
    if (is.null(mm_beta)) {
      lambda__ib_inv <- mm_lambda
    } else {
      ib_inv <- lav_lisrel_ibinv(mlist = mlist)
      lambda__ib_inv <- mm_lambda %*% ib_inv
    }
    # compute V(Y*|x_i)
    vyx <- tcrossprod(lambda__ib_inv %*% mm_psi, lambda__ib_inv) + mm_theta
    
    # composites, or mix of composites and latent variables
  } else {
    # - first join LAMBDA and WMAT
    # - create 'T' matrix: - identity for regular lv's,
    #                      - THETA block-diagonal for composites
    # - create C_0: VETA, but zero diagonal elements for composites
    # composite indicators (rows) and composite latent variables (columns) are
    # identified from WMAT (which holds the composite weights), NOT from empty
    # rows/columns of LAMBDA: a higher-order common factor whose only indicators
    # are latent variables (e.g. a growth factor measured by composites) also
    # has an empty LAMBDA column and must not be treated as a composite.
    cov_idx <- which(rowSums(mm_wmat != 0) > 0L)
    clv_idx <- which(colSums(mm_wmat != 0) > 0L)
    # regular latent variables
    # rlv_idx <- seq_len(ncol(mm_lambda))[-clv_idx]
    
    # combine LAMBDA and WMAT
    lw <- mm_lambda + mm_wmat
    
    tmat <- diag(nrow(mm_lambda))
    tmat[cov_idx, cov_idx] <- mm_theta[cov_idx, cov_idx]
    wtw <- t(lw[, clv_idx, drop = FALSE]) %*% tmat %*%
      lw[, clv_idx, drop = FALSE]
    wtw_inv <- solve(wtw)
    wtw_inv_1 <- diag(ncol(mm_lambda))
    wtw_inv_1[clv_idx, clv_idx] <- wtw_inv
    
    if (is.null(mm_beta)) {
      ib_inv <- diag(nrow(mm_psi))
    } else {
      ib_inv <- lav_lisrel_ibinv(mlist = mlist)
    }
    veta <- ib_inv %*% mm_psi %*% t(ib_inv)
    c0 <- veta
    diag(c0)[clv_idx] <- 0
    
    vyx <- tmat %*% lw %*% wtw_inv_1 %*% c0 %*%
      t(wtw_inv_1) %*% t(lw) %*% tmat + mm_theta
  }
  
  # if delta, scale
  if (delta && !is.null(mlist$delta)) {
    mm_delta <- diag(mlist$delta[, 1L], nrow = nvar, ncol = nvar)
    vyx <- mm_delta %*% vyx %*% mm_delta
  }
  
  vyx
}
