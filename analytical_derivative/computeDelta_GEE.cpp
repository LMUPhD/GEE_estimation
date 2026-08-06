// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include <vector>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <limits>
#include <unordered_set>  
// [[Rcpp::interfaces(r, cpp)]]

using namespace Rcpp;
using namespace arma;

const double pi = 3.1415926535897;

double pbv_rcpp_pnorm0( double z)
{
  double y = ::Rf_pnorm5(z, 0.0, 1.0, 1, 0);
  //--- OUTPUT
  return y;
}

Rcpp::NumericVector pbv_rcpp_pnorm( Rcpp::NumericVector x)
{
  int N = x.size();
  Rcpp::NumericVector y(N);
  for (int nn=0; nn<N; nn++){
    y[nn] = pbv_rcpp_pnorm0( x[nn] );
  }
  //--- OUTPUT
  return y;
}

double pbv_rcpp_pbvnorm0( double h1, double hk, double r)
{
  int NX=5;
  Rcpp::NumericVector X(NX);
  Rcpp::NumericVector W(NX);
  // data
  X[0]=.04691008;
  X[1]=.23076534;
  X[2]=.5;
  X[3]=.76923466;
  X[4]=.95308992;
  W[0]=.018854042;
  W[1]=.038088059;
  W[2]=.0452707394;
  W[3]=.038088059;
  W[4]=.018854042;
  // declarations
  double bv = 0;
  double r1, r2, rr, rr2, r3, h3, h5, h6, h7, aa, ab, h11;
  double cor_max = 0.7;
  double bv_fac1 = 0.13298076;
  double bv_fac2 = 0.053051647;
  
  // computation
  double h2 = hk;
  double h12 = (h1*h1+h2*h2)/2;
  double r_abs = std::abs(r);
  if (r_abs > cor_max){
    r2 = 1.0 - r*r;
    r3 = std::sqrt(r2);
    if (r<0){
      h2 = -h2;
    }
    h3 = h1*h2;
    h7 = std::exp( -h3 / 2.0);
    if ( r_abs < 1){
      h6 = std::abs(h1-h2);
      h5 = h6*h6 / 2.0;
      h6 = h6 / r3;
      aa = 0.5 - h3 / 8.0;
      ab = 3.0 - 2.0 * aa * h5;
      bv = bv_fac1*h6*ab*(1-pbv_rcpp_pnorm0(h6))-std::exp(-h5/r2)*(ab + aa*r2)*bv_fac2;
      for (int ii=0; ii<NX; ii++){
        r1 = r3*X[ii];
        rr = r1*r1;
        r2 = std::sqrt( 1.0 - rr);
        bv += - W[ii]*std::exp(- h5/rr)*(std::exp(-h3/(1.0+r2))/r2/h7 - 1.0 - aa*rr);
      }
    }
    h11 = std::min(h1,h2);
    bv = bv*r3*h7 + pbv_rcpp_pnorm0(h11);
    if (r < 0){
      bv = pbv_rcpp_pnorm0(h1) - bv;
    }
    
  } else {
    h3=h1*h2;
    for (int ii=0; ii<NX; ii++){
      r1 = r*X[ii];
      rr2 = 1.0 - r1*r1;
      bv += W[ii] * std::exp(( r1*h3 - h12)/rr2)/ std::sqrt(rr2);
    }
    bv = pbv_rcpp_pnorm0(h1)*pbv_rcpp_pnorm0(h2) + r*bv;
  }
  //--- OUTPUT
  return bv;
}

///** pbv_rcpp_pbvnorm
Rcpp::NumericVector pbv_rcpp_pbvnorm( Rcpp::NumericVector x, Rcpp::NumericVector y,
                                      Rcpp::NumericVector rho)
{
  int N = x.size();
  Rcpp::NumericVector res(N);
  for (int ii=0; ii<N; ii++){
    res[ii] = pbv_rcpp_pbvnorm0(x[ii], y[ii], rho[ii]);
  }
  //--- OUTPUT
  return res;
}


double pbv_rcpp_dbvnorm0( double x, double y, double rho, bool use_log)
{
  double pi2 = 2*pi;
  double r2 = 1-rho*rho;
  double r3 = std::sqrt(r2);
  double z = x*x - 2*rho*x*y + y*y;
  z = - z / r2 / 2.0;
  if ( ! use_log ){
    z = std::exp(z) / pi2 / r3;
  } else {
    z += - std::log(r3*pi2);
  }
  //--- OUTPUT
  return z;
}

// Helper function for bivariate normal density with infinite handling
double dbivnorm_wls(double x, double y, double rho) {
  const double pos_inf = std::numeric_limits<double>::infinity();
  const double neg_inf = -std::numeric_limits<double>::infinity();
  
  // Check for infinite cases - derivative with respect to rho is 0
  if (x == pos_inf || y == pos_inf || x == neg_inf || y == neg_inf) {
    return 0.0;
  }
  
  // Use pbv_rcpp_dbvnorm0 from the existing code
  return pbv_rcpp_dbvnorm0(x, y, rho, false);
}

// [[Rcpp::export]]
Rcpp::NumericVector d_joint_exp_d_sigma_hat_vec(
    Rcpp::List combs,
    Rcpp::NumericVector th,
    Rcpp::IntegerVector lv,
    int nvar,
    Rcpp::List catvals) {
  
  // Extract combs components (these are 0-indexed from C++ create_combs)
  Rcpp::IntegerVector var1_vec = combs["var1"];
  Rcpp::IntegerVector var2_vec = combs["var2"];
  Rcpp::NumericVector corr_vec = combs["correlation"];
  
  int ncols = var1_vec.size();
  
  if (var2_vec.size() != ncols || corr_vec.size() != ncols) {
    stop("All elements in combs list must have the same length");
  }
  
  // Precompute column ranges for thresholds
  std::vector<std::pair<int, int>> col_ranges(nvar);
  int maxcol = -1;
  
  for (int var = 0; var < nvar; var++) {
    int mincol = maxcol + 1;
    maxcol = maxcol + lv[var] - 1;
    col_ranges[var] = std::make_pair(mincol, maxcol);
  }
  
  // Precompute threshold vectors for each variable with -Inf and Inf
  std::vector<std::vector<double>> th_vectors(nvar);
  for (int var = 0; var < nvar; var++) {
    std::vector<double> th_var;
    th_var.push_back(-std::numeric_limits<double>::infinity());
    
    int start = col_ranges[var].first;
    int end = col_ranges[var].second;
    for (int i = start; i <= end; i++) {
      th_var.push_back(th[i]);
    }
    
    th_var.push_back(std::numeric_limits<double>::infinity());
    th_vectors[var] = th_var;
  }
  
  // Precompute category values
  std::vector<std::vector<int>> catvals_vec(nvar);
  for (int var = 0; var < nvar; var++) {
    Rcpp::IntegerVector temp_catvals = catvals[var];
    catvals_vec[var] = as<std::vector<int>>(temp_catvals);
  }
  
  // Convert lv to std::vector for easier access
  std::vector<int> lv_vec = as<std::vector<int>>(lv);
  
  Rcpp::NumericVector results(ncols);
  
  // Process each pair
  for (int col = 0; col < ncols; col++) {
    int var1_idx = var1_vec[col];  // Already 0-indexed from C++ create_combs
    int var2_idx = var2_vec[col];  // Already 0-indexed from C++ create_combs
    double correlation = corr_vec[col];
    
    // Get threshold vectors
    const std::vector<double>& th_var1 = th_vectors[var1_idx];
    const std::vector<double>& th_var2 = th_vectors[var2_idx];
    
    // Get category values
    const std::vector<int>& vals_var1 = catvals_vec[var1_idx];
    const std::vector<int>& vals_var2 = catvals_vec[var2_idx];
    
    int n_cats1 = lv_vec[var1_idx];
    int n_cats2 = lv_vec[var2_idx];
    
    double d_mu_joint = 0.0;
    
    // Process all category combinations
    // Note: th_var1 indices: 0 = -Inf, 1..n_cats1 = thresholds, n_cats1+1 = Inf
    for (int i = 1; i <= n_cats1; i++) {
      double th1_i = th_var1[i];
      double th1_im1 = th_var1[i-1];
      int val1 = vals_var1[i-1];
      
      for (int j = 1; j <= n_cats2; j++) {
        double th2_j = th_var2[j];
        double th2_jm1 = th_var2[j-1];
        int val2 = vals_var2[j-1];
        
        // Calculate derivative of probability for this category combination w.r.t. rho
        // Using the same pattern as in the R code:
        // d_p_katkat = dbivnorm(th1_i, th2_j, rho) - dbivnorm(th1_im1, th2_j, rho) 
        //              - dbivnorm(th1_i, th2_jm1, rho) + dbivnorm(th1_im1, th2_jm1, rho)
        double term1 = dbivnorm_wls(th1_i, th2_j, correlation);
        double term2 = -dbivnorm_wls(th1_im1, th2_j, correlation);
        double term3 = -dbivnorm_wls(th1_i, th2_jm1, correlation);
        double term4 = dbivnorm_wls(th1_im1, th2_jm1, correlation);
        
        double d_p_katkat = term1 + term2 + term3 + term4;
        
        // Add weighted contribution
        d_mu_joint += static_cast<double>(val1 * val2) * d_p_katkat;
      }
    }
    
    results[col] = d_mu_joint;
  }
  
  return results;
}

// [[Rcpp::export]]
arma::mat d_vech_sigma_hat_d_lambda(
    const arma::mat& lambda,
    const arma::mat& Psi,
    const Rcpp::IntegerVector& free_indices) {
  
  int p = lambda.n_rows;

  // Number of unique off-diagonal elements in sigma_hat
  int n_sigma = p * (p - 1) / 2;
  int n_free = free_indices.size();
  
  // Initialize Jacobian
  arma::mat J(n_sigma, n_free, arma::fill::zeros);
  if (n_free == 0) {
    return J;
  }
  
  // Get off-diagonal indices for sigma_hat (j > s, lower triangle)
  arma::umat offdiag_idx(n_sigma, 2);
  int idx = 0;
  for (int j = 0; j < p; j++) {
    for (int s = j + 1; s < p; s++) {
      offdiag_idx(idx, 0) = s;  // row index (j > s in R, but s > j in C++ because we iterate j then s)
      offdiag_idx(idx, 1) = j;  // col index
      idx++;
    }
  }
  
  // For each free parameter in Lambda
  for (int param_idx = 0; param_idx < n_free; param_idx++) {
    int vec_idx = free_indices[param_idx] - 1;  // Convert to 0-based
    
    // Get row and column indices in Lambda
    // Armadillo uses column-major order like R
    int a = vec_idx % p;      // row index in Lambda
    int b = vec_idx / p;      // col index in Lambda
    
    // Compute derivative matrix: d(sigma_hat)/d(lambda_ab)
    // = e_a * (Psi[b, ] %*% t(lambda)) + (lambda %*% Psi[, b]) %*% t(e_a)
    arma::mat deriv_mat(p, p, arma::fill::zeros);
    
    // Row a of derivative: Psi[b, ] %*% t(lambda) 
    arma::rowvec row_a = Psi.row(b) * lambda.t();  // 1 x p
    
    // Column a of derivative: lambda %*% Psi[, b]
    arma::colvec col_a = lambda * Psi.col(b);      // p x 1
    
    // Build derivative matrix
    deriv_mat.row(a) += row_a;        // Add to row a
    deriv_mat.col(a) += col_a;        // Add to column a
    
    // Extract off-diagonal elements (lower triangle, j > s)
    for (int row_idx = 0; row_idx < n_sigma; row_idx++) {
      int s = offdiag_idx(row_idx, 0);  // row index (larger)
      int j = offdiag_idx(row_idx, 1);  // col index (smaller)
      J(row_idx, param_idx) = deriv_mat(s, j);
    }
  }
  
  return J;
}


// [[Rcpp::export]]
arma::mat d_vech_sigma_hat_d_Psi(
    const arma::mat& lambda,
    const Rcpp::IntegerMatrix& free_Psi_idx_raw) {
  
  int p = lambda.n_rows;
  int m = lambda.n_cols;
  
  // Process free_Psi_idx_raw
  int n_rows = free_Psi_idx_raw.nrow();
  
  if (n_rows == 0) {
    int n_sigma = p * (p - 1) / 2;
    return arma::mat(n_sigma, 0, arma::fill::zeros);
  }
  
  // Extract and process unique indices
  Rcpp::IntegerVector m_free = free_Psi_idx_raw(_, 0);
  Rcpp::IntegerVector x_free = free_Psi_idx_raw(_, 1);
  
  std::unordered_set<int> seen_x;
  std::map<int, int> x_to_m_map;
  
  for (int i = 0; i < n_rows; i++) {
    int x_val = x_free[i];
    if (seen_x.find(x_val) == seen_x.end()) {
      seen_x.insert(x_val);
      x_to_m_map[x_val] = m_free[i];
    }
  }
  
  std::vector<int> free_Psi_idx;
  std::vector<int> free_Psi_par;
  for (const auto& pair : x_to_m_map) {
    free_Psi_par.push_back(pair.first);
    free_Psi_idx.push_back(pair.second);
  }
  
  int n_free = free_Psi_idx.size();
  int n_sigma = p * (p - 1) / 2;
  
  arma::mat J(n_sigma, n_free, arma::fill::zeros);
  if (n_free == 0) return J;
  
  // Get off-diagonal indices for sigma_hat (lower triangle)
  arma::umat offdiag_idx(n_sigma, 2);
  int idx = 0;
  for (int s = 0; s < p; s++) {
    for (int j = s + 1; j < p; j++) {
      offdiag_idx(idx, 0) = j;
      offdiag_idx(idx, 1) = s;
      idx++;
    }
  }
  
  // For each free Psi parameter
  for (int param_idx = 0; param_idx < n_free; param_idx++) {
    int vec_idx = free_Psi_idx[param_idx] - 1;
    int a = vec_idx / m;  // row in Psi
    int b = vec_idx % m;  // col in Psi
    
    // Ensure a >= b (lower triangle)
    if (a < b) std::swap(a, b);
    
    arma::colvec lambda_a = lambda.col(a);
    arma::colvec lambda_b = lambda.col(b);
    
    if (a == b) {
      // Diagonal: d(sigma_js)/d(Psi_aa) = lambda_ja * lambda_sa
      for (int row_idx = 0; row_idx < n_sigma; row_idx++) {
        int j = offdiag_idx(row_idx, 0);
        int s = offdiag_idx(row_idx, 1);
        J(row_idx, param_idx) = lambda_a[j] * lambda_a[s];
      }
    } else {
      // Off-diagonal: d(sigma_js)/d(Psi_ab) = lambda_ja*lambda_sb + lambda_jb*lambda_sa
      for (int row_idx = 0; row_idx < n_sigma; row_idx++) {
        int j = offdiag_idx(row_idx, 0);
        int s = offdiag_idx(row_idx, 1);
        J(row_idx, param_idx) = lambda_a[j] * lambda_b[s] + lambda_b[j] * lambda_a[s];
      }
    }
  }
  
  return J;
}


// Helper function for bivariate normal with infinite handling
double pbivnorm_wls_rcpp(double x, double y, double rho) {
  const double pos_inf = std::numeric_limits<double>::infinity();
  const double neg_inf = -std::numeric_limits<double>::infinity();
  
  if (x == pos_inf && y == pos_inf) {
    return 1.0;
  } else if (x == neg_inf || y == neg_inf) {
    return 0.0;
  } else if (x == pos_inf) {
    return pbv_rcpp_pnorm0(y);
  } else if (y == pos_inf) {
    return pbv_rcpp_pnorm0(x);
  } else {
    return pbv_rcpp_pbvnorm0(x, y, rho);
  }
}

// [[Rcpp::export]]
arma::mat d_vech_joint_exp_d_tau(
    const Rcpp::NumericVector& th,
    const Rcpp::IntegerVector& lv,
    const Rcpp::List& catvals,
    int nvar,
    const arma::mat& sigma_hat) {
  
  // Get all item pairs
  int n_pairs = nvar * (nvar - 1) / 2;
  int n_th = th.size();
  
  // Get column indices for each item's thresholds
  std::vector<std::pair<int, int>> selcols(nvar);
  int maxcol = -1;
  for (int var = 0; var < nvar; var++) {
    int mincol = maxcol + 1;
    maxcol = maxcol + lv[var] - 1;
    selcols[var] = std::make_pair(mincol, maxcol);
  }
  
  // Convert to correlation matrix
  arma::mat corr_matrix = sigma_hat;
  
  // Initialize Jacobian
  arma::mat J(n_pairs, n_th, arma::fill::zeros);
  
  // Pre-compute category values
  std::vector<std::vector<double>> catvals_vec(nvar);
  for (int var = 0; var < nvar; var++) {
    Rcpp::NumericVector temp_catvals = catvals[var];
    catvals_vec[var] = as<std::vector<double>>(temp_catvals);
  }
  
  std::vector<int> lv_vec = as<std::vector<int>>(lv);
  
  // Pre-compute threshold vectors with -Inf and Inf
  std::vector<std::vector<double>> th_vectors(nvar);
  for (int var = 0; var < nvar; var++) {
    std::vector<double> th_var;
    th_var.push_back(-std::numeric_limits<double>::infinity());
    
    int start = selcols[var].first;
    int end = selcols[var].second;
    for (int i = start; i <= end; i++) {
      th_var.push_back(th[i]);
    }
    
    th_var.push_back(std::numeric_limits<double>::infinity());
    th_vectors[var] = th_var;
  }
  
  // For each pair of items
  int pair_idx = 0;
  for (int j = 0; j < nvar; j++) {
    for (int s = j + 1; s < nvar; s++) {
      
      double rho = corr_matrix(j, s);
      double denom = std::sqrt(1.0 - rho * rho);
      
      const std::vector<double>& th_j = th_vectors[j];
      const std::vector<double>& th_s = th_vectors[s];
      const std::vector<double>& cat_j = catvals_vec[j];
      const std::vector<double>& cat_s = catvals_vec[s];
      
      int l_j = lv_vec[j];
      int l_s = lv_vec[s];
      
      int th_j_start = selcols[j].first;
      int th_s_start = selcols[s].first;
      
      // Derivative w.r.t. thresholds of item j
      for (int a = 0; a < (l_j - 1); a++) {
        int tau_idx = th_j_start + a;
        double tau_ja = th[tau_idx];
        
        // Compute conditional expectation E[Y_s | Y_j^* = tau_ja]
        double cond_exp = 0.0;
        for (int h = 0; h < l_s; h++) {
          // Using conditional distribution: Y_s^* | Y_j^* = tau_ja ~ N(rho*tau_ja, 1-rho^2)
          double z_upper = (th_s[h + 1] - rho * tau_ja) / denom;
          double z_lower = (th_s[h] - rho * tau_ja) / denom;
          double cond_prob = pbv_rcpp_pnorm0(z_upper) - pbv_rcpp_pnorm0(z_lower);
          cond_exp += cat_s[h] * cond_prob;
        }
        
        J(pair_idx, tau_idx) = -R::dnorm(tau_ja, 0.0, 1.0, 0) * cond_exp;
      }
      
      // Derivative w.r.t. thresholds of item s
      for (int a = 0; a < (l_s - 1); a++) {
        int tau_idx = th_s_start + a;
        double tau_sa = th[tau_idx];
        
        // Compute conditional expectation E[Y_j | Y_s^* = tau_sa]
        double cond_exp = 0.0;
        for (int k = 0; k < l_j; k++) {
          double z_upper = (th_j[k + 1] - rho * tau_sa) / denom;
          double z_lower = (th_j[k] - rho * tau_sa) / denom;
          double cond_prob = pbv_rcpp_pnorm0(z_upper) - pbv_rcpp_pnorm0(z_lower);
          cond_exp += cat_j[k] * cond_prob;
        }
        
        J(pair_idx, tau_idx) = -R::dnorm(tau_sa, 0.0, 1.0, 0) * cond_exp;
      }
      
      pair_idx++;
    }
  }
  
  return J;
}

// [[Rcpp::export]]
arma::mat d_mu_d_tau_all(
    const Rcpp::NumericVector& th,
    const Rcpp::IntegerVector& lv,
    int nvar) {
  
  int n_th = th.size();
  
  // Get column indices for each item's thresholds
  std::vector<std::pair<int, int>> selcols(nvar);
  int maxcol = -1;
  for (int var = 0; var < nvar; var++) {
    int mincol = maxcol + 1;
    maxcol = maxcol + lv[var] - 1;
    selcols[var] = std::make_pair(mincol, maxcol);
  }
  
  // Initialize Jacobian
  arma::mat J(nvar, n_th, arma::fill::zeros);
  
  for (int j = 0; j < nvar; j++) {
    int n_cat = lv[j];
    if (n_cat > 1) {
      int start = selcols[j].first;
      for (int a = 0; a < (n_cat - 1); a++) {
        int tau_idx = start + a;
        J(j, tau_idx) = -R::dnorm(th[tau_idx], 0.0, 1.0, 0);
      }
    }
  }
  
  return J;
}

// [[Rcpp::export]]
arma::mat d_sigma_d_tau_vec(
    const Rcpp::NumericVector& th,
    const Rcpp::IntegerVector& lv,
    const Rcpp::List& catvals,
    int nvar,
    const arma::mat& sigma_hat,
    const Rcpp::NumericVector& mus) {
  
  // Get all item pairs
  int n_pairs = nvar * (nvar - 1) / 2;
  int n_th = th.size();
  
  // Compute d(mu)/d(tau) - matrix of size [nvar x n_th]
  arma::mat dmu_dtau = d_mu_d_tau_all(th, lv, nvar);
  
  // Compute d(E(Y_jY_s))/d(tau) - matrix of size [n_pairs x n_th]
  arma::mat djoint_dtau = d_vech_joint_exp_d_tau(th, lv, catvals, nvar, sigma_hat);
  
  // Initialize d(sigma)/d(tau)
  arma::mat J(n_pairs, n_th, arma::fill::zeros);
  
  // Convert mus to Armadillo vector
  arma::vec mu_vec = as<arma::vec>(mus);
  
  // For each pair of items
  int pair_idx = 0;
  for (int j = 0; j < nvar; j++) {
    for (int s = j + 1; s < nvar; s++) {
      
      // d(sigma_js)/d(tau) = d(joint)/d(tau) - d(mu_j)/d(tau)*mu_s - mu_j*d(mu_s)/d(tau)
      J.row(pair_idx) = djoint_dtau.row(pair_idx) - 
        mu_vec[s] * dmu_dtau.row(j) - 
        mu_vec[j] * dmu_dtau.row(s);
      
      pair_idx++;
    }
  }
  
  return J;
}


// [[Rcpp::export]]
arma::mat computeDelta_GEE(
    const Rcpp::NumericVector& tau,
    const Rcpp::IntegerVector& lv,
    const Rcpp::List& catvals,
    int nvar,
    const arma::mat& sigma_hat,
    const Rcpp::NumericVector& mus,
    const arma::mat& lambda,
    const arma::mat& psi,
    const Rcpp::List& combs,
    const Rcpp::List& model_context) {
  
  // Get parameter indices from model_context
  Rcpp::List m_free_idx = model_context["m.free.idx"];
  Rcpp::List x_free_idx = model_context["x.free.idx"];
  
  // Get free indices
  Rcpp::IntegerVector free_tau_idx = m_free_idx[5];     // tau is 6th matrix (index 5)
  Rcpp::IntegerVector free_tau_par = x_free_idx[5];
  
  Rcpp::IntegerVector free_lambda_idx = m_free_idx[0];  // lambda is 1st matrix (index 0)
  Rcpp::IntegerVector free_lambda_par = x_free_idx[0];
  
  // psi is 3rd matrix (index 2)
  Rcpp::IntegerVector m_free_psi = m_free_idx[2];
  Rcpp::IntegerVector x_free_psi = x_free_idx[2];
  
  // Process free_Psi_idx_raw similar to R
  int n_rows = m_free_psi.size();
  Rcpp::IntegerMatrix free_Psi_idx_raw(n_rows, 2);
  for (int i = 0; i < n_rows; i++) {
    free_Psi_idx_raw(i, 0) = m_free_psi[i];
    free_Psi_idx_raw(i, 1) = x_free_psi[i];
  }
  
  std::vector<int> free_Psi_idx;
  std::vector<int> free_Psi_par;
  
  if (n_rows > 1) {
    // Find unique x.free.idx values
    std::unordered_set<int> seen_x;
    std::map<int, int> x_to_m_map;
    
    for (int i = 0; i < n_rows; i++) {
      int x_val = free_Psi_idx_raw(i, 1);
      if (seen_x.find(x_val) == seen_x.end()) {
        seen_x.insert(x_val);
        x_to_m_map[x_val] = free_Psi_idx_raw(i, 0);
      }
    }
    
    // Extract sorted values
    for (const auto& pair : x_to_m_map) {
      free_Psi_par.push_back(pair.first);
      free_Psi_idx.push_back(pair.second);
    }
  } else if (n_rows == 1) {
    free_Psi_par.push_back(free_Psi_idx_raw(0, 1));
    free_Psi_idx.push_back(free_Psi_idx_raw(0, 0));
  }
  
  // Get parameter counts
  int n_free_tau = free_tau_par.size();
  int n_free_lambda = free_lambda_par.size();
  int n_free_Psi = free_Psi_par.size();
  
  // Number of pairs and thresholds
  int n_th = tau.size();
  
  // Compute d_joint_exp_d_sigma_hat_vec using the provided combs
  Rcpp::NumericVector d_joint_exp_d_sigma_hat_vec_result = 
    d_joint_exp_d_sigma_hat_vec(combs, tau, lv, nvar, catvals);
  
  arma::vec d_joint_exp_d_sigma_hat_vec_arma = as<arma::vec>(d_joint_exp_d_sigma_hat_vec_result);
  
  // d_sigma_d_sigma_hat = diag(d_joint_exp_d_sigma_hat_vec)
  arma::mat d_sigma_d_sigma_hat = arma::diagmat(d_joint_exp_d_sigma_hat_vec_arma);
  
  // Compute derivative matrices
  arma::mat d_sigma_hat_d_lambda = d_vech_sigma_hat_d_lambda(lambda, psi, free_lambda_idx);
  arma::mat d_sigma_d_lambda = d_sigma_d_sigma_hat * d_sigma_hat_d_lambda;
  
  arma::mat d_sigma_hat_d_Psi = d_vech_sigma_hat_d_Psi(lambda, free_Psi_idx_raw);
  arma::mat d_sigma_d_Psi = d_sigma_d_sigma_hat * d_sigma_hat_d_Psi;
  
  // d_sigma_d_tau - all thresholds are free, so use full matrix
  arma::mat d_sigma_d_tau = d_sigma_d_tau_vec(tau, lv, catvals, nvar, sigma_hat, mus);
  
  // Tau derivatives
  arma::mat d_tau_d_lambda = arma::mat(n_th, n_free_lambda, arma::fill::zeros);
  arma::mat d_tau_d_Psi = arma::mat(n_th, n_free_Psi, arma::fill::zeros);
  
  // d_tau_d_tau: diagonal matrix with -dnorm(th)
  // Since all thresholds are free, this is an n_th x n_th diagonal matrix
  arma::mat d_tau_d_tau = arma::mat(n_th, n_free_tau, arma::fill::zeros);
  for (int i = 0; i < n_free_tau; i++) {
    int tau_idx = free_tau_idx[i] - 1;  // Convert to 0-based
    d_tau_d_tau(tau_idx, i) = -R::dnorm(tau[tau_idx], 0.0, 1.0, 0);
  }
  
  // Build Delta matrix
  // Top row: [d_tau_d_lambda, d_tau_d_tau, d_tau_d_Psi]
  arma::mat top = arma::join_rows(
    arma::join_rows(d_tau_d_lambda, d_tau_d_tau),
    d_tau_d_Psi
  );
  
  // Bottom row: [d_sigma_d_lambda, d_sigma_d_tau, d_sigma_d_Psi]
  arma::mat bottom = arma::join_rows(
    arma::join_rows(d_sigma_d_lambda, d_sigma_d_tau),
    d_sigma_d_Psi
  );
  
  // Full Delta
  arma::mat Delta = arma::join_vert(top, bottom);
  
  return Delta;
}





