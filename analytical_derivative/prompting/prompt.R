

> sigma_hat
           [,1]       [,2]      [,3]       [,4]       [,5]       [,6]      [,7]      [,8]      [,9]
 [1,] 1.0000000 0.27008755 0.5532858 0.14131226 0.16594386 0.16892467 0.2436921 0.2847720 0.2258088
 [2,] 0.2700875 1.00000000 0.2561998 0.06543485 0.07684055 0.07822082 0.1128420 0.1318641 0.1045611
 [3,] 0.5532858 0.25619978 1.0000000 0.13404605 0.15741111 0.16023865 0.2311616 0.2701292 0.2141978
 [4,] 0.1413123 0.06543485 0.1340461 1.00000000 0.49114897 0.49997136 0.1317080 0.1539104 0.1220426
 [5,] 0.1659439 0.07684055 0.1574111 0.49114897 1.00000000 0.58711946 0.1546655 0.1807380 0.1433154
 [6,] 0.1689247 0.07822082 0.1602386 0.49997136 0.58711946 1.00000000 0.1574438 0.1839845 0.1458898
 [7,] 0.2436921 0.11284198 0.2311616 0.13170802 0.15466555 0.15744377 1.0000000 0.6375288 0.5055258
 [8,] 0.2847720 0.13186410 0.2701292 0.15391045 0.18073799 0.18398455 0.6375288 1.0000000 0.5907438
 [9,] 0.2258088 0.10456108 0.2141978 0.12204264 0.14331543 0.14588977 0.5055258 0.5907438 1.0000000
> catvals
[[1]]
[1] 1 2 3

[[2]]
[1] 1 2 3

[[3]]
[1] 1 2 3

[[4]]
[1] 1 2 3

[[5]]
[1] 1 2 3

[[6]]
[1] 1 2 3

[[7]]
[1] 1 2 3

[[8]]
[1] 1 2 3

[[9]]
[1] 1 2 3

> lv
[1] 3 3 3 3 3 3 3 3 3
> mus
[1] 1.934976 2.169230 1.745824 1.455114 1.297851 1.863985 1.676611 1.818323 2.009098
> nvar
[1] 9
> th
 [1] -0.29109313  0.46639709 -0.39337162 -0.04075140 -0.07394754  0.78457838  0.42203486  1.18194094  0.77489666  1.41420533 -0.23863128
[12]  0.61377851  0.06800277  0.82840892 -0.18810606  0.69438823 -0.35421290  0.33003368

##############################################################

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