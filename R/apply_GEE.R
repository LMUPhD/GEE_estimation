source("R/support.R")
fit_GEE <- function(model, Data, diagonal_weight = TRUE, std.lv = FALSE, verbose = TRUE){
  ###empty model
  fit0 <- lavaan::sem(model, data = Data, do.fit = FALSE, estimator = "ULS", ordered = TRUE, std.lv = std.lv,
                       missing = "pairwise") # default for ordered is listwise -> rows would be dropped! #ULS has less convergence problems...
  idx <- which(fit0@ParTable$free > 0L)
  est <- fit0@Fit@est
  start.x <- est[idx]
  
  # estimate parameters using GEE
  max_iter <- 200L
  tol <- 1e-8
  initial_step <- 0.6
  max_step_halving <- 200L
  # verbose <- TRUE   # overrode the function argument
  
  #starting values 
  old.x <- start.x
  n_params <- length(old.x)
  
  # shortcuts
  lavdata        <- fit0@Data
  lavmodel       <- fit0@Model
  lavsamplestats <- fit0@SampleStats
  
  npar <- lav_object_inspect_npar(fit0)
  nvar <- ncol(lavsamplestats@cov[[1]])

  #data
  X <- lavdata@X[[1]]
  ntot <- nrow(X)   # lavaan drops rows that are missing on ALL items -> use nrow(X), not norig
  lv = lavdata@ov[["nlev"]]
  Xd = do.call(cbind, lapply(1:nvar, function(i) doDummySingleVar(X,lv,ntot,i)))
  catvals = lapply(1:nvar, function(x) as.numeric(names(table(X[,x]))))

  # observation indicators R_i and number of observed cases per moment
  R_item <- !is.na(X)
  R2     <- t(apply(R_item, 1L, function(r)
              lavaan::lav_matrix_vech(tcrossprod(r), diagonal = FALSE)))
  n_obs  <- c(colSums(!is.na(Xd)),   # threshold moments: n observed on item j
              colSums(R2))           # covariance moments: n observed on pair (j,s)
  
  # Storage for convergence monitoring
  diff_vec <- numeric(n_params)
  max_diff <- 0.0
  iter <- 0
  converged <- FALSE
  step_halving_failed <- FALSE
  
  # Store final matrices
  Delta <- NULL
  W_inv <- NULL
  e <- NULL
  Scores <- NULL
  D <- NULL
  Sigma_star <- NULL
  
  # Start timing
  start_time <- Sys.time()
  
  # Main iteration loop
  for(iter in seq_len(max_iter)) {
    
    # verbose
    if(verbose) {
      cat("iter = ", iter, "\n")
    }
    
    GLIST = lav_model_x2glist(lavmodel, old.x)
    
    #sigma_hat
    sigma_hat = computeSigmaHat(lavmodel, GLIST)[[1]]
    
    th = GLIST[["tau"]]
    th.pr = pnorm( th*-1)                                                        
    
    
    ###e1
    e1 = t( apply(Xd, 1L, function(x) x-th.pr) )                     
    
    ###e2 
    mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)))
    y_minus_mu = t( apply(X, 1L, function(x) x - mus ) ) 
    
    combs = rbind(combn(1:nvar,2), lavaan::lav_matrix_vech(sigma_hat,diagonal=FALSE)) 
    joint_exps = apply(combs, 2L, function(x) get_joint_exp(x, th, lv, nvar, catvals))
    sigma = joint_exps - t(lavaan::lav_matrix_vech(tcrossprod(mus), diagonal=FALSE))
    
    s_vech = t(apply(y_minus_mu, 1L, function(i){ 
      lavaan::lav_matrix_vech(tcrossprod(i), diagonal=FALSE) 
    }))
    
    e2 = t(apply(s_vech, 1L, function(x) x - sigma))

    ###e  -- missing residuals contribute nothing: R_i * e_i
    e = cbind(e1,e2)
    e[is.na(e)] <- 0
    
    ###weighting matrix
    mat1 <- matrix(0, ncol = length(th), nrow = length(th))
    diag(mat1) = th.pr*(1-th.pr)                                            
    
    if(!diagonal_weight){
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
      
      mat1[lower.tri(mat1)] <- sigma_indi
      mat1[upper.tri(mat1)] <- t(mat1)[upper.tri(t(mat1))] 
    }
    
    diag2 = colMeans(s_vech^2, na.rm = TRUE) - sigma^2   # mean over available pairs only
    mat2 = matrix(diag(c(diag2)), ncol=length(diag2))
    
    W = lav_matrix_bdiag(mat1,mat2)
    W.inv = solve(W)
    
    #Delta
    Delta <- computeDelta_GEE(th, lv, catvals, nvar, sigma_hat, mus, combs, lavmodel, GLIST)
    
    # Scores
    Scores <- t(t(Delta) %*% W.inv %*% t(e))
    sum.Scores <- colSums(Scores)
    
    # D = sum_i Delta' W^-1 R_i Delta = Delta' W^-1 diag(n_obs) Delta
    # (identical to ntot * Delta' W^-1 Delta when there are no missings)
    D <- t(Delta) %*% W.inv %*% (n_obs * Delta)
    
    # update parameters
    step <- initial_step
    step_accepted <- FALSE
    nstep <- 0
    
    for(nstep in 1:max_step_halving) {
      if(nstep > 1L & verbose) {
        cat("\n")
        cat("step halving: stepsize = ", step / 2, "\n")
      }
      step <- step / 2
      new.x <- old.x + step * drop(solve(D) %*% sum.Scores)
      
      # check constraints
      tmp.model <- lav_model_set_parameters(lavmodel = fit0@Model, x = new.x)
      Sigma.star <- computeSigmaHat(lavmodel = tmp.model)[[1]]
      
      if(all(abs(lav_matrix_vech(Sigma.star, diagonal = FALSE)) < 0.99)) {
        step_accepted <- TRUE
        break
      }
    }
    
    if(!step_accepted) {
      if(verbose) {
        cat("step halving failed; bailing out...\n")
      }
      step_halving_failed <- TRUE
      break
    }
    
    # Store Sigma_star for final output
    Sigma_star <- sigma_hat
    
    # check for convergence
    diff_vec <- abs(new.x - old.x)
    max_diff <- max(diff_vec)
    
    if(verbose) {
      cat("max diff = ", max_diff, "\n")
    }
    
    if(max_diff < tol) {
      converged <- TRUE
      if(verbose) {
        cat("\n")
        cat("CONVERGED!\n")
        cat("final estimates:\n")
        print(new.x)
      }
      break
    }
    
    old.x <- new.x
  }
  
  # End timing
  end_time <- Sys.time()
  est_time <- end_time - start_time
  
  # Compute standard errors and variance-covariance matrix
  se <- rep(NA, n_params)
  var_cov <- matrix(NA, n_params, n_params)
  z_values <- rep(NA, n_params)
  p_values <- rep(NA, n_params)
  
  if(converged) {
    # Compute D_inv
    D_inv <- solve(D)
    
    # Compute Meat = Delta' * W_inv * (e' * e) * W_inv * Delta
    meat <- t(Delta) %*% W.inv %*% t(e) %*% e %*% W.inv %*% Delta
    
    # Sandwich variance estimator: var_cov = D_inv * meat * D_inv
    var_cov <- D_inv %*% meat %*% D_inv
    
    # Extract standard errors
    se <- sqrt(diag(var_cov))
    
    # Compute z-values and p-values (Wald tests)
    z_values <- new.x / se
    p_values <- 2 * (1 - pnorm(abs(z_values)))
  }
  
  # Name the estimates
  param_names <- lavaan::lav_partable_labels(fit0@ParTable, type = "free")
  names(new.x) <- param_names
  names(se) <- param_names
  names(z_values) <- param_names
  names(p_values) <- param_names
  colnames(Scores) <- param_names
  
  # Prepare return list
  estimates <- list(
    estimates = new.x,
    starting_values = start.x,
    se = se,
    z_value = z_values,
    p_value = p_values
  )
  
  fitting_process <- list(
    iterations = iter,
    converged = converged,
    max_diff = max_diff,
    step_halving_failed = step_halving_failed,
    est_time = est_time
  )
  
  matrices <- list(
    Scores = Scores,
    Delta = Delta,
    W_inv = W.inv,   # was W_inv, which is always NULL
    Sigma_star = Sigma_star,
    var_cov = var_cov,
    e = e,
    D = D
  )
  
  result <- list(
    estimates = estimates,
    fitting_process = fitting_process,
    matrices = matrices
  )
  
  return(result)
}




