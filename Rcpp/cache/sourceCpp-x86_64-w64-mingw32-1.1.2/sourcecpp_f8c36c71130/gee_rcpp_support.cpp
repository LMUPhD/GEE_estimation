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

// [[Rcpp::interfaces(r, cpp)]]



const double pi = 3.1415926535897;

///********************************************************************
///** pbv_rcpp_pnorm0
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

///** Drezner & Wesolowksy, 1990, JCSC
///** pbv_rcpp_pbvnorm0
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

///** pbv_rcpp_dbvnorm
// [[Rcpp::export]]
Rcpp::NumericVector pbv_rcpp_dbvnorm( Rcpp::NumericVector x, Rcpp::NumericVector y,
        Rcpp::NumericVector rho, bool use_log)
{
    int N = x.size();
    Rcpp::NumericVector res(N);
    for (int ii=0; ii<N; ii++){
        res[ii] = pbv_rcpp_dbvnorm0(x[ii], y[ii], rho[ii], use_log);
    }
    //--- OUTPUT
    return res;
}
///********************************************************************
///********************************************************************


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



////** own function pvivnorm_wls
double pbivnorm_rcpp_wls0(double x, double y, double rho) {
  // Define infinity constants
  const double pos_inf = std::numeric_limits<double>::infinity();
  const double neg_inf = -std::numeric_limits<double>::infinity();
  
  // Check for infinite cases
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

Rcpp::NumericVector pbivnorm_rcpp_wls( Rcpp::NumericVector x, Rcpp::NumericVector y,
                                        Rcpp::NumericVector rho)
{
  int N = x.size();
  Rcpp::NumericVector res(N);
  for (int ii=0; ii<N; ii++){
    res[ii] = pbivnorm_rcpp_wls0(x[ii], y[ii], rho[ii]);
  }
  //--- OUTPUT
  return res;
}

////** inner functions
Rcpp::NumericVector concat_two(Rcpp::NumericVector A, Rcpp::NumericVector B) {
  int nA = A.length();
  int nB = B.length();
  Rcpp::NumericVector C(nA + nB);
  
  // Copy A
  for(int i = 0; i < nA; i++) {
    C[i] = A[i];
  }
  
  // Copy B
  for(int j = 0; j < nB; j++) {
    C[nA + j] = B[j];
  }
  
  return C;
}

std::vector<std::vector<int>> getCols(const Rcpp::IntegerVector& lv, int nvar) {
  std::vector<std::vector<int>> result(nvar, std::vector<int>(2));
  int maxcol = -1;
  
  for (int i = 0; i < nvar; i++) {
    int mincol = maxcol + 1;
    maxcol = maxcol + lv[i] - 1;
    result[i][0] = mincol;
    result[i][1] = maxcol;
  }
  
  return result;
}

arma::mat minus_mat(const arma::mat& X, const NumericVector& Y) {
  int nrow = X.n_rows;
  int ncol = X.n_cols;
  
  // Create output matrix
  arma::mat result(nrow, ncol);
  
  // Subtract Y from each row of X
  for (int i = 0; i < nrow; i++) {
    for (int j = 0; j < ncol; j++) {
      result(i, j) = X(i, j) - Y[j];
    }
  }
  
  return result;
}

arma::mat block_diag_two(arma::mat mat1, arma::mat mat2) {
  // Get dimensions
  int nrows1 = mat1.n_rows;
  int ncols1 = mat1.n_cols;
  int nrows2 = mat2.n_rows;
  int ncols2 = mat2.n_cols;
  
  // Total dimensions
  int trows = nrows1 + nrows2;
  int tcols = ncols1 + ncols2;
  
  // Create result matrix filled with zeros
  arma::mat result(trows, tcols, arma::fill::zeros);
  
  // Place first matrix in top-left corner
  result.submat(0, 0, nrows1 - 1, ncols1 - 1) = mat1;
  
  // Place second matrix in bottom-right corner
  result.submat(nrows1, ncols1, trows - 1, tcols - 1) = mat2;
  
  return result;
}



////** functions to export to used outside of function estfun_GEE
// [[Rcpp::export]]
arma::mat createDummies(const arma::mat& X, const Rcpp::IntegerVector& lv) {
  
  int ntot = X.n_rows;  // Number of observations
  int nvar = X.n_cols;  // Number of variables
  
  // Calculate total number of dummy variables
  int total_dummy_cols = 0;
  for (int var = 0; var < nvar; var++) {
    total_dummy_cols += lv[var] - 1;  // One less dummy than categories
  }
  
  // Create output matrix
  arma::mat Xd(ntot, total_dummy_cols, fill::zeros);
  
  int current_col = 0;  // Track current column in output matrix
  
  // Process each variable
  for (int var = 0; var < nvar; var++) {
    int ncat = lv[var];          // Number of categories for this variable
    int ndummy = ncat - 1;       // Number of dummy variables for this variable
    
    // Get the data for this variable
    vec x = X.col(var);
    
    // Find minimum value (ignoring missings; x.min() is not NaN-safe)
    vec x_obs = x.elem(find_finite(x));
    double minx = x_obs.min();

    // Create dummy variables for this variable
    int categ = minx - 1;  // Start one below the minimum

    for (int d = 0; d < ndummy; d++) {
      categ = categ + 1;  // Increment category

      // Fill this dummy column for all observations
      // NOTE: NaN > categ is FALSE in C++ -> would silently give 0, so test explicitly
      for (int i = 0; i < ntot; i++) {
        Xd(i, current_col + d) = std::isnan(x[i]) ? datum::nan
                                 : ((x[i] > categ) ? 1.0 : 0.0);
      }
    }
    
    // Move to next block of dummy variables
    current_col += ndummy;
  }
  
  return Xd;
}


// [[Rcpp::export]]
Rcpp::List get_unique_values_per_column(const Rcpp::NumericMatrix& X) {
  int ncol = X.ncol();
  Rcpp::List result(ncol);
  
  for (int col = 0; col < ncol; col++) {
    // Extract column
    Rcpp::NumericVector column = X(_, col);
    int nrow = column.size();
    
    // Use unordered_set for O(1) insertion
    std::unordered_set<double> unique_set;
    unique_set.reserve(nrow);
    
    for (int i = 0; i < nrow; i++) {
      if (std::isnan(column[i])) continue;   // skip NA (NaN != NaN would add one entry per NA)
      unique_set.insert(column[i]);
    }
    
    // Convert to vector and sort
    std::vector<double> unique_vec(unique_set.begin(), unique_set.end());
    std::sort(unique_vec.begin(), unique_vec.end());
    
    // Convert to NumericVector
    result[col] = Rcpp::NumericVector(unique_vec.begin(), unique_vec.end());
  }
  
  return result;
}

////** compute_sigma necessary for parameter estimation
// [[Rcpp::export]]
Rcpp::NumericVector compute_sigma(const Rcpp::NumericVector& joint_exps, 
                                  const Rcpp::NumericVector& mus) {
  int n = mus.size();
  
  // Pre-allocate result
  Rcpp::NumericVector sigma = clone(joint_exps);  // Copy joint_exps
  
  // Subtract mu_i * mu_j from each element
  int idx = 0;
  for (int i = 0; i < n; i++) {
    double mu_i = mus[i];
    for (int j = i + 1; j < n; j++) {
      sigma[idx] -= mu_i * mus[j];
      idx++;
    }
  }
  
  return sigma;
}

////** functions to use inside of function estfun_GEE
// [[Rcpp::export]]
Rcpp::List create_combs(int nvar, const arma::mat& sigma_mat) {

  int n_combs = nvar * (nvar - 1) / 2;
  
  // Create vectors for each row
  Rcpp::IntegerVector var1(n_combs);
  Rcpp::IntegerVector var2(n_combs);
  Rcpp::NumericVector corr(n_combs);
  
  int idx = 0;
  for (int i = 0; i < nvar; i++) {
    for (int j = i + 1; j < nvar; j++) {
      var1[idx] = i;
      var2[idx] = j;
      corr[idx] = sigma_mat(i, j);
      idx++;
    }
  }
  
  // Return as a list (like a data frame)
  return Rcpp::List::create(
    Named("var1") = var1,
    Named("var2") = var2,
    Named("correlation") = corr
  );
}

Rcpp::NumericVector apply_get_joint_exp(Rcpp::List combs,
                                  Rcpp::NumericVector th,
                                  Rcpp::IntegerVector lv,
                                  int nvar,
                                  Rcpp::List catvals) {
  
  Rcpp::IntegerVector var1_vec = combs["var1"];
  Rcpp::IntegerVector var2_vec = combs["var2"];
  Rcpp::NumericVector corr_vec = combs["correlation"];
  
  int ncols = var1_vec.size();
  
  if (var2_vec.size() != ncols || corr_vec.size() != ncols) {
    stop("All elements in combs list must have the same length");
  }
  
  // Precompute threshold vectors for each variable
  std::vector<std::vector<double>> th_vectors(nvar);
  std::vector<std::vector<int>> catvals_vec(nvar);
  
  // Precompute column ranges
  std::vector<std::pair<int, int>> col_ranges(nvar);
  int maxcol = -1;
  
  for (int var = 0; var < nvar; var++) {
    int mincol = maxcol + 1;
    maxcol = maxcol + lv[var] - 1;
    col_ranges[var] = std::make_pair(mincol, maxcol);
    
    // Convert catvals for this variable
    Rcpp::IntegerVector temp_catvals = catvals[var];
    catvals_vec[var] = as<std::vector<int>>(temp_catvals);
    
    // Create threshold vector for this variable with -Inf, actual thresholds, Inf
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
  
  // Convert threshold vector once
  std::vector<double> th_vec = as<std::vector<double>>(th);
  std::vector<int> lv_vec = as<std::vector<int>>(lv);
  
  Rcpp::NumericVector results(ncols);
  
  // Process each pair
  for (int col = 0; col < ncols; col++) {
    int var1_idx = var1_vec[col];
    int var2_idx = var2_vec[col];
    double correlation = corr_vec[col];
    
    // Get references to avoid copies
    const std::vector<double>& th_var1 = th_vectors[var1_idx];
    const std::vector<double>& th_var2 = th_vectors[var2_idx];
    const std::vector<int>& vals_var1 = catvals_vec[var1_idx];
    const std::vector<int>& vals_var2 = catvals_vec[var2_idx];
    
    int n_cats1 = lv_vec[var1_idx];
    int n_cats2 = lv_vec[var2_idx];
    
    double mu_joint = 0.0;
    
    // Process all category combinations
    for (int i = 1; i <= n_cats1; i++) {
      double th1_i = th_var1[i];
      double th1_im1 = th_var1[i-1];
      int val1 = vals_var1[i-1];
      
      for (int j = 1; j <= n_cats2; j++) {
        double th2_j = th_var2[j];
        double th2_jm1 = th_var2[j-1];
        int val2 = vals_var2[j-1];
        
        // Calculate probability for this category combination
        double term1 = pbivnorm_rcpp_wls0(th1_i, th2_j, correlation);
        double term2 = pbivnorm_rcpp_wls0(th1_im1, th2_j, correlation) * -1.0;
        double term3 = pbivnorm_rcpp_wls0(th1_i, th2_jm1, correlation) * -1.0;
        double term4 = pbivnorm_rcpp_wls0(th1_im1, th2_jm1, correlation);
        
        double p_katkat = term1 + term2 + term3 + term4;
        
        // Add weighted contribution
        mu_joint += val1 * val2 * p_katkat;
      }
    }
    
    results[col] = mu_joint;
  }
  
  return results;
}

// [[Rcpp::export]]
Rcpp::NumericVector apply_get_mus(const Rcpp::NumericVector& th, 
                                  const Rcpp::IntegerVector& lv, 
                                  int nvar, 
                                  const Rcpp::List& catvals){
  
  
  Rcpp::NumericVector result(nvar);
  
  //get cols
  std::vector<std::vector<int>> selcols = getCols(lv, nvar);
  
  for(int var = 0; var < nvar; var++){
    
    // Get threshold indices
    int wth_start = selcols[var][0];
    int wth_end = selcols[var][1];
    
    //Get thresholds
    std::vector<double> p_item;
    for (int i = wth_start; i <= wth_end; i++){
      p_item.push_back(th[i]);
    }
    
    //get probas over categories
    // Get max category index
    int max_lv_idx = lv[var] - 1; 
    
    double mu = 0.0;
    
    for (int i = 0; i<= max_lv_idx; i++){
      double prob_cat;
      
      Rcpp::IntegerVector catvals_var = catvals[var];
      double cat_val = catvals_var[i];
      
      if (i==0){
        prob_cat = pbv_rcpp_pnorm0(p_item[0]);
      } else if (i == max_lv_idx){
        prob_cat = pbv_rcpp_pnorm0(p_item.back() * -1);
      } else {
        prob_cat = pbv_rcpp_pnorm0(p_item[i]) - pbv_rcpp_pnorm0(p_item[i-1]);
      }
      
      mu += cat_val * prob_cat; 
    }
    
    result[var] = mu;
  }
  
  return result;
}

arma::mat create_upper_weight_matrix(const Rcpp::NumericVector& th,
                                     const Rcpp::IntegerVector& lv,
                                     int nvar,
                                     const arma::mat& sigma_hat,
                                     bool diagonal_weight = false) {
  
  // Convert inputs
  int n_th = th.size();
  
  // Initialize matrix
  arma::mat weight_mat(n_th, n_th, fill::zeros);
  
  // Fill diagonal (always needed)
  for (int i = 0; i < n_th; i++) {
    double th_pr = pbv_rcpp_pnorm0(-th[i]);
    weight_mat(i, i) = th_pr * (1.0 - th_pr);
  }
  
  // If diagonal_weight is true, return early with only diagonal filled
  if (diagonal_weight) {
    return weight_mat;
  }
  
  // Pre-compute selcols
  std::vector<std::vector<int>> selcols = getCols(lv, nvar);
  
  // Create seqnc vector - NOTE: var is now 0-based
  std::vector<std::pair<int, int>> seqnc_pairs;  // Store (variable, category) pairs
  for (int var = 0; var < nvar; var++) {
    for (int cat = 1; cat <= lv[var] - 1; cat++) {
      seqnc_pairs.push_back(std::make_pair(var, cat));
    }
  }
  
  int n_pairs = seqnc_pairs.size();
  
  // Pre-compute threshold indices for each seqnc element
  std::vector<int> th_indices(n_pairs);
  for (int i = 0; i < n_pairs; i++) {
    int var = seqnc_pairs[i].first;
    int cat = seqnc_pairs[i].second;
    th_indices[i] = selcols[var][0] + (cat - 1);  // selcols returns 0-based indices
  }
  
  // Compute all pairwise sigmas and fill matrix
  for (int i = 0; i < n_pairs; i++) {
    int var_i = seqnc_pairs[i].first;
    int cat_i = seqnc_pairs[i].second;
    int th_idx_i = th_indices[i];
    
    // Get threshold for this category
    double th1_val;
    if (cat_i <= lv[var_i] - 1) {
      int th_pos_i = selcols[var_i][0] + (cat_i - 1);  // selcols returns 0-based indices
      th1_val = -th[th_pos_i];
    } else {
      th1_val = R_PosInf;
    }
    
    for (int j = i + 1; j < n_pairs; j++) {
      int var_j = seqnc_pairs[j].first;
      int cat_j = seqnc_pairs[j].second;
      int th_idx_j = th_indices[j];
      
      // Get correlation
      double p;
      if (var_i == var_j) {
        p = 1.0;
      } else {
        p = sigma_hat(var_i, var_j);  // 0-based indexing
      }
      
      // Get second threshold
      double th2_val;
      if (cat_j <= lv[var_j] - 1) {
        int th_pos_j = selcols[var_j][0] + (cat_j - 1);  // selcols returns 0-based indices
        th2_val = -th[th_pos_j];
      } else {
        th2_val = R_PosInf;
      }
      
      // Compute sigma
      double p_katkat = pbv_rcpp_pbvnorm0(th1_val, th2_val, p);
      double pnorm_th1 = pbv_rcpp_pnorm0(th1_val);
      double pnorm_th2 = pbv_rcpp_pnorm0(th2_val);
      double sigma = p_katkat - pnorm_th1 * pnorm_th2;
      
      // Fill matrix (lower triangle)
      if (th_idx_i > th_idx_j) {
        weight_mat(th_idx_i, th_idx_j) = sigma;
      } else {
        weight_mat(th_idx_j, th_idx_i) = sigma;
      }
    }
  }
  
  // Make symmetric
  for (int i = 0; i < n_th; i++) {
    for (int j = i + 1; j < n_th; j++) {
      weight_mat(i, j) = weight_mat(j, i);
    }
  }
  

  
  return weight_mat;
}

arma::mat compute_vech_by_row(const arma::mat& mat) {
  int nrow = mat.n_rows;
  int p = mat.n_cols;
  int n_pairs = p * (p - 1) / 2;
  
  arma::mat output(nrow, n_pairs, fill::zeros);  
  
  for (int i = 0; i < nrow; i++) {
    int idx = 0;
    rowvec row_i = mat.row(i);
    for (int j = 0; j < p; j++) {
      for (int k = j + 1; k < p; k++) {
        output(i, idx) = row_i(j) * row_i(k);
        idx++;
      }
    }
  }
  
  return output;
}

Rcpp::List x2GLIST_withtheta(Rcpp::NumericVector x,
                       Rcpp::List m_free_idx,
                       Rcpp::List x_free_idx,
                       Rcpp::List GLIST_template,
                       Rcpp::LogicalVector isSymmetric) {
  
  Rcpp::List GLIST = clone(GLIST_template);
  int n_matrices = GLIST.size();
  bool do_symmetric = (isSymmetric.size() > 0);
  
  // Step 1: Assign free parameters
  for (int mm = 0; mm < n_matrices; mm++) {
    Rcpp::NumericMatrix mat = GLIST[mm];
    Rcpp::IntegerVector m_idx = m_free_idx[mm];
    Rcpp::IntegerVector x_idx = x_free_idx[mm];
    
    if (m_idx.size() == 0) continue;
    
    for (int i = 0; i < m_idx.size(); i++) {
      int pos = m_idx[i] - 1;
      int nrow = mat.nrow();
      int row = pos % nrow;
      int col = pos / nrow;
      mat(row, col) = x[x_idx[i] - 1];
    }
    
    if (do_symmetric && isSymmetric[mm]) {
      int n = mat.nrow();
      if (n == mat.ncol()) {
        for (int i = 0; i < n; i++) {
          for (int j = i + 1; j < n; j++) {
            mat(i, j) = mat(j, i);
          }
        }
      }
    }
  }
  
  // Step 2: Compute theta for delta parameterization (categorical)
  // Simplified: theta = 1 - diag(lambda %*% psi %*% t(lambda))
  // since delta = 1 for all variables
  
  Rcpp::NumericMatrix lambda = GLIST[0];
  Rcpp::NumericMatrix psi = GLIST[2];
  Rcpp::NumericMatrix theta = GLIST[1];
  
  int nvar = lambda.nrow();
  int nfac = lambda.ncol();
  
  // Compute lambda %*% psi %*% t(lambda)
  for (int i = 0; i < nvar; i++) {
    double diag_sum = 0.0;
    for (int j = 0; j < nfac; j++) {
      for (int k = 0; k < nfac; k++) {
        diag_sum += lambda(i, j) * psi(j, k) * lambda(i, k);
      }
    }
    // delta = 1, so 1/delta^2 = 1
    theta(i, i) = 1.0 - diag_sum;
  }
  
  GLIST[1] = theta;
  
  return GLIST;
}


// [[Rcpp::export]]
arma::mat compute_sigma_hat(const arma::mat& lambda,
                            const arma::mat& psi,
                            const arma::mat& theta) {
  return lambda * psi * lambda.t() + theta;  
}




//// Delta Functions!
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










////** compute scores function!
// [[Rcpp::export]]
Rcpp::List compute_scores(Rcpp::NumericVector params, 
                          Rcpp::List model_context, 
                          bool diagonal_weight = false){
  
  //GLIST
  Rcpp::List m_free_idx = model_context["m.free.idx"];
  Rcpp::List x_free_idx = model_context["x.free.idx"];
  Rcpp::List GLIST_template = model_context["GLIST.template"];
  Rcpp::LogicalVector isSymmetric = model_context["isSymmetric"];
  
  Rcpp::List GLIST = x2GLIST_withtheta(params, m_free_idx, x_free_idx,
                                       GLIST_template, isSymmetric);
  
  //data
  arma::mat X = as<arma::mat>(model_context["data"]);
  arma::mat Xd = as<arma::mat>(model_context["data_dummies"]);
  
  //simga_hat
  arma::mat lambda = as<arma::mat>(GLIST["lambda"]);
  arma::mat psi = as<arma::mat>(GLIST["psi"]);
  arma::mat theta = as<arma::mat>(GLIST["theta"]);
  
  arma::mat sigma_hat = compute_sigma_hat(lambda, psi, theta);
  
  //th.pr
  Rcpp::NumericVector tau = GLIST["tau"];
  Rcpp::NumericVector th_pr = pbv_rcpp_pnorm(tau * -1);
  
  //e1
  arma::mat e1 = minus_mat(Xd, th_pr);
  
  //mus
  Rcpp::IntegerVector lv = model_context["lv"];
  int nvar = model_context["nvar"];
  Rcpp::List catvals = model_context["catvals"];
  Rcpp::NumericVector mus = apply_get_mus(tau, lv, nvar, catvals);
  
  //sigma
  Rcpp::List combs = create_combs(nvar, sigma_hat);
  Rcpp::NumericVector joint_exps = apply_get_joint_exp(combs, tau, lv, nvar, catvals);
  Rcpp::NumericVector sigma = compute_sigma(joint_exps, mus);
  
  //s_vech
  arma::mat y_minus_mu = minus_mat(X, mus); 
  arma::mat s_vech = compute_vech_by_row(y_minus_mu);
  
  //e2
  arma::mat e2 = minus_mat(s_vech, sigma); 
  
  // Combine e1 and e2 horizontally
  arma::mat e = arma::join_horiz(e1, e2);

  // missing residuals contribute nothing: R_i * e_i
  e.elem(find_nonfinite(e)).zeros();

  //weight matrix
  //compute upper left matrix
  arma::mat mat1 = create_upper_weight_matrix(tau, lv, nvar, sigma_hat, diagonal_weight);

  //compute diagonal for lower right matrix
  // mean over available pairs only (mean() would return NaN)
  arma::mat s_vech_squared = arma::square(s_vech);
  arma::mat obs_ind = arma::conv_to<arma::mat>::from(s_vech_squared == s_vech_squared); // 1 if not NaN
  s_vech_squared.elem(find_nonfinite(s_vech_squared)).zeros();
  rowvec col_means = sum(s_vech_squared, 0) / sum(obs_ind, 0);
  vec sigma_arma = as<vec>(sigma);
  vec sigma_squared = square(sigma_arma);
  rowvec sigma_squared_row = sigma_squared.t();
  rowvec diag2 = col_means - sigma_squared_row;
  arma::mat mat2 = diagmat(diag2);
  
  arma::mat W = block_diag_two(mat1, mat2);
  arma::mat W_inv = inv(W);
  
  //Delta - now returns arma::mat directly
  arma::mat Delta = computeDelta_GEE(tau, lv, catvals, nvar, sigma_hat, mus, lambda, psi, combs, model_context);

  
  //Scores - all Armadillo now, no conversions needed
  arma::mat Scores = (Delta.t() * W_inv * e.t()).t();
  
  //return list (convert back to R types only at the very end)
  return Rcpp::List::create(
    Named("Scores") = wrap(Scores),           
    Named("W_inv") = wrap(W_inv),    
    Named("Delta") = wrap(Delta),
    Named("e") = wrap(e),
    Named("sigma_hat") = wrap(sigma_hat)
  );
}

////** estimate parameters function!
// Helper function to extract correlations from covariance matrix
arma::vec extract_correlations(const arma::mat& Sigma) {
  int p = Sigma.n_cols;
  int n_cors = p * (p - 1) / 2;
  arma::vec correlations(n_cors);
  
  int idx = 0;
  for (int j = 0; j < p; j++) {
    double sd_j = sqrt(Sigma(j, j));
    for (int k = j + 1; k < p; k++) {
      double sd_k = sqrt(Sigma(k, k));
      correlations(idx++) = std::abs(Sigma(j, k) / (sd_j * sd_k));
    }
  }
  
  return correlations;
}

// [[Rcpp::export]]
Rcpp::List estimate_parameters_gee(
    Rcpp::NumericVector start_params,
    Rcpp::List model_context,
    int max_iter = 1000,
    double tol = 1e-8,
    double initial_step = 0.6,
    int max_step_halving = 200,
    bool diagonal_weight = false,
    bool verbose = false) {
  
  // number of observed cases per moment (equals ntot everywhere without missings)
  arma::vec n_obs = as<arma::vec>(model_context["n_obs"]);

  // needed to build Sigma_hat for the candidate parameters in the step halving
  Rcpp::List m_free_idx = model_context["m.free.idx"];
  Rcpp::List x_free_idx = model_context["x.free.idx"];
  Rcpp::List GLIST_template = model_context["GLIST.template"];
  Rcpp::LogicalVector isSymmetric = model_context["isSymmetric"];
  
  // Initialize parameters
  arma::vec old_x = as<arma::vec>(start_params);
  int n_params = old_x.n_elem;
  
  // Storage for convergence monitoring
  arma::vec diff_vec(n_params);
  double max_diff = 0.0;
  int iter = 0;
  bool converged = false;
  bool step_halving_failed = false;
  
  
  // We'll store the final matrices here
  arma::mat Delta, W_inv, e, Scores, D, lambda, psi, theta, Sigma_star;
  
  // Main iteration loop
  for (iter = 0; iter < max_iter; iter++) {
    
    if (verbose) {
      Rcout << "iter = " << (iter + 1) << std::endl;
      //old_x.print("current parameters:");
      //Rcout << std::endl; 
    }
    
    // Compute scores and related matrices
    Rcpp::List sc_list = compute_scores(wrap(old_x), model_context, diagonal_weight);
    
    // Extract components
    Scores = as<arma::mat>(sc_list["Scores"]);
    Delta = as<arma::mat>(sc_list["Delta"]);
    W_inv = as<arma::mat>(sc_list["W_inv"]);
    e = as<arma::mat>(sc_list["e"]);
    Sigma_star = as<arma::mat>(sc_list["sigma_hat"]);
    
    // Compute sum of scores across observations
    rowvec sum_Scores = sum(Scores, 0);  // Sum across rows (observations)
    
    // D = Delta' * W_inv * diag(n_obs) * Delta   (= ntot * Delta' W_inv Delta if complete)
    arma::mat Delta_w = Delta.each_col() % n_obs;   // row k of Delta times n_obs[k]
    D = Delta.t() * W_inv * Delta_w;
    
    
    // Solve for parameter update
    arma::vec update = solve(D, sum_Scores.t());  // D \ sum_Scores
    
    // Step halving loop
    double step = initial_step;
    int nstep = 0;
    bool step_accepted = false;
    arma::vec new_x(n_params);
    
    for (nstep = 0; nstep < max_step_halving; nstep++) {
      if (nstep > 0 && verbose) {
        Rcout << "step halving: stepsize = " << step / 2 << std::endl;
      }
      
      step = step / 2;
      new_x = old_x + step * update;
      
      // Check constraints (correlations < 0.99) for the CANDIDATE new_x
      // (Sigma_star belongs to old_x and does not change inside this loop)
      Rcpp::List GLIST_new = x2GLIST_withtheta(wrap(new_x), m_free_idx, x_free_idx,
                                               GLIST_template, isSymmetric);
      arma::mat Sigma_new = compute_sigma_hat(as<arma::mat>(GLIST_new["lambda"]),
                                              as<arma::mat>(GLIST_new["psi"]),
                                              as<arma::mat>(GLIST_new["theta"]));
      arma::vec correlations = extract_correlations(Sigma_new);
      
      // Check if all correlations are < 0.99
      if (all(correlations < 0.99)) {
        step_accepted = true;
        break;
      }
    }
    
    // Check if step halving failed
    if (!step_accepted) {
      if (verbose) {
        Rcout << "step halving failed; bailing out..." << std::endl;
      }
      step_halving_failed = true;
      break;
    }
    
    // Check for convergence
    diff_vec = abs(new_x - old_x);
    max_diff = max(diff_vec);
    
    if (verbose) {
      Rcout << "max diff = " << max_diff << std::endl;
    }
    
    if (max_diff < tol) {
      converged = true;
      if (verbose) {
        Rcout << std::endl;
        Rcout << "CONVERGED!" << std::endl;
        //Rcout << "final estimates:" << std::endl;
        //new_x.print();
      }
      break;
    }
    
    // Update for next iteration
    old_x = new_x;
  }
  
  // Compute standard errors
  arma::vec se(n_params, fill::zeros);
  arma::mat var_cov(n_params, n_params, fill::zeros);
  
  //////////
  //Rcout << "D =" << D << std::endl;
  if (converged) {
    
    // Compute D_inv
    arma::mat D_inv = inv(D);
    
    // Compute Meat = Delta' * W_inv * (e' * e) * W_inv * Delta
    // Note: e is n_obs x n_outputs, so e' * e gives the cross-product
    arma::mat meat = Delta.t() * W_inv * e.t() * e * W_inv * Delta;
    
    // Sandwich variance estimator: var_cov = D_inv * meat * D_inv
    var_cov = D_inv * meat * D_inv;
    
    // Extract standard errors
    se = sqrt(var_cov.diag());
    
  }
  
  
  // Prepare return list
  Rcpp::List est = Rcpp::List::create(
    Named("estimates") = wrap(old_x),
    Named("starting_values") = wrap(start_params)
  );
  Rcpp::List fit_process = Rcpp::List::create(
    Named("iterations") = iter + 1,
    Named("converged") = converged,
    Named("max_diff") = max_diff,
    Named("step_halving_failed") = step_halving_failed
  );
  Rcpp::List matrices = Rcpp::List::create(
    Named("Scores") = wrap(Scores),
    Named("Delta") = wrap(Delta),
    Named("W_inv") = wrap(W_inv),
    Named("lambda") = wrap(lambda),
    Named("psi") = wrap(psi),
    Named("theta") = wrap(theta),
    Named("Sigma_star") = wrap(Sigma_star)
  );
  

  
  // Add standard errors and variance-covariance matrix if computed
  if (converged) {
    est.push_back(wrap(se), "se");
    matrices.push_back(wrap(var_cov), "var_cov");
    
    // Compute z-values and p-values (Wald tests)
    arma::vec z_values = old_x / se;
    arma::vec p_values(z_values.n_elem);
    
    for (uword i = 0; i < z_values.n_elem; i++) {
      // Two-sided p-value: 2 * (1 - pnorm(|z|))
      double z_abs = std::abs(z_values[i]);
      p_values[i] = 2.0 * (1.0 - R::pnorm(z_abs, 0.0, 1.0, 1, 0));
    }
    
    est.push_back(wrap(z_values), "z_value");
    est.push_back(wrap(p_values), "p_value");
  }
  
  Rcpp::List result = Rcpp::List::create(
    Named("estimates") = est,
    Named("fitting_process") = fit_process,
    Named("matrices") = matrices
  );
  
  return result;
}






#include <Rcpp.h>
#ifdef RCPP_USE_GLOBAL_ROSTREAM
Rcpp::Rostream<true>&  Rcpp::Rcout = Rcpp::Rcpp_cout_get();
Rcpp::Rostream<false>& Rcpp::Rcerr = Rcpp::Rcpp_cerr_get();
#endif

// pbv_rcpp_dbvnorm
Rcpp::NumericVector pbv_rcpp_dbvnorm(Rcpp::NumericVector x, Rcpp::NumericVector y, Rcpp::NumericVector rho, bool use_log);
RcppExport SEXP sourceCpp_1_pbv_rcpp_dbvnorm(SEXP xSEXP, SEXP ySEXP, SEXP rhoSEXP, SEXP use_logSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type x(xSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type y(ySEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type rho(rhoSEXP);
    Rcpp::traits::input_parameter< bool >::type use_log(use_logSEXP);
    rcpp_result_gen = Rcpp::wrap(pbv_rcpp_dbvnorm(x, y, rho, use_log));
    return rcpp_result_gen;
END_RCPP
}
// createDummies
arma::mat createDummies(const arma::mat& X, const Rcpp::IntegerVector& lv);
RcppExport SEXP sourceCpp_1_createDummies(SEXP XSEXP, SEXP lvSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const arma::mat& >::type X(XSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type lv(lvSEXP);
    rcpp_result_gen = Rcpp::wrap(createDummies(X, lv));
    return rcpp_result_gen;
END_RCPP
}
// get_unique_values_per_column
Rcpp::List get_unique_values_per_column(const Rcpp::NumericMatrix& X);
RcppExport SEXP sourceCpp_1_get_unique_values_per_column(SEXP XSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type X(XSEXP);
    rcpp_result_gen = Rcpp::wrap(get_unique_values_per_column(X));
    return rcpp_result_gen;
END_RCPP
}
// compute_sigma
Rcpp::NumericVector compute_sigma(const Rcpp::NumericVector& joint_exps, const Rcpp::NumericVector& mus);
RcppExport SEXP sourceCpp_1_compute_sigma(SEXP joint_expsSEXP, SEXP musSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type joint_exps(joint_expsSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type mus(musSEXP);
    rcpp_result_gen = Rcpp::wrap(compute_sigma(joint_exps, mus));
    return rcpp_result_gen;
END_RCPP
}
// create_combs
Rcpp::List create_combs(int nvar, const arma::mat& sigma_mat);
RcppExport SEXP sourceCpp_1_create_combs(SEXP nvarSEXP, SEXP sigma_matSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< int >::type nvar(nvarSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type sigma_mat(sigma_matSEXP);
    rcpp_result_gen = Rcpp::wrap(create_combs(nvar, sigma_mat));
    return rcpp_result_gen;
END_RCPP
}
// apply_get_mus
Rcpp::NumericVector apply_get_mus(const Rcpp::NumericVector& th, const Rcpp::IntegerVector& lv, int nvar, const Rcpp::List& catvals);
RcppExport SEXP sourceCpp_1_apply_get_mus(SEXP thSEXP, SEXP lvSEXP, SEXP nvarSEXP, SEXP catvalsSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type th(thSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type lv(lvSEXP);
    Rcpp::traits::input_parameter< int >::type nvar(nvarSEXP);
    Rcpp::traits::input_parameter< const Rcpp::List& >::type catvals(catvalsSEXP);
    rcpp_result_gen = Rcpp::wrap(apply_get_mus(th, lv, nvar, catvals));
    return rcpp_result_gen;
END_RCPP
}
// compute_sigma_hat
arma::mat compute_sigma_hat(const arma::mat& lambda, const arma::mat& psi, const arma::mat& theta);
RcppExport SEXP sourceCpp_1_compute_sigma_hat(SEXP lambdaSEXP, SEXP psiSEXP, SEXP thetaSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const arma::mat& >::type lambda(lambdaSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type psi(psiSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type theta(thetaSEXP);
    rcpp_result_gen = Rcpp::wrap(compute_sigma_hat(lambda, psi, theta));
    return rcpp_result_gen;
END_RCPP
}
// d_joint_exp_d_sigma_hat_vec
Rcpp::NumericVector d_joint_exp_d_sigma_hat_vec(Rcpp::List combs, Rcpp::NumericVector th, Rcpp::IntegerVector lv, int nvar, Rcpp::List catvals);
RcppExport SEXP sourceCpp_1_d_joint_exp_d_sigma_hat_vec(SEXP combsSEXP, SEXP thSEXP, SEXP lvSEXP, SEXP nvarSEXP, SEXP catvalsSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< Rcpp::List >::type combs(combsSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type th(thSEXP);
    Rcpp::traits::input_parameter< Rcpp::IntegerVector >::type lv(lvSEXP);
    Rcpp::traits::input_parameter< int >::type nvar(nvarSEXP);
    Rcpp::traits::input_parameter< Rcpp::List >::type catvals(catvalsSEXP);
    rcpp_result_gen = Rcpp::wrap(d_joint_exp_d_sigma_hat_vec(combs, th, lv, nvar, catvals));
    return rcpp_result_gen;
END_RCPP
}
// d_vech_sigma_hat_d_lambda
arma::mat d_vech_sigma_hat_d_lambda(const arma::mat& lambda, const arma::mat& Psi, const Rcpp::IntegerVector& free_indices);
RcppExport SEXP sourceCpp_1_d_vech_sigma_hat_d_lambda(SEXP lambdaSEXP, SEXP PsiSEXP, SEXP free_indicesSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const arma::mat& >::type lambda(lambdaSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type Psi(PsiSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type free_indices(free_indicesSEXP);
    rcpp_result_gen = Rcpp::wrap(d_vech_sigma_hat_d_lambda(lambda, Psi, free_indices));
    return rcpp_result_gen;
END_RCPP
}
// d_vech_sigma_hat_d_Psi
arma::mat d_vech_sigma_hat_d_Psi(const arma::mat& lambda, const Rcpp::IntegerMatrix& free_Psi_idx_raw);
RcppExport SEXP sourceCpp_1_d_vech_sigma_hat_d_Psi(SEXP lambdaSEXP, SEXP free_Psi_idx_rawSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const arma::mat& >::type lambda(lambdaSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type free_Psi_idx_raw(free_Psi_idx_rawSEXP);
    rcpp_result_gen = Rcpp::wrap(d_vech_sigma_hat_d_Psi(lambda, free_Psi_idx_raw));
    return rcpp_result_gen;
END_RCPP
}
// d_vech_joint_exp_d_tau
arma::mat d_vech_joint_exp_d_tau(const Rcpp::NumericVector& th, const Rcpp::IntegerVector& lv, const Rcpp::List& catvals, int nvar, const arma::mat& sigma_hat);
RcppExport SEXP sourceCpp_1_d_vech_joint_exp_d_tau(SEXP thSEXP, SEXP lvSEXP, SEXP catvalsSEXP, SEXP nvarSEXP, SEXP sigma_hatSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type th(thSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type lv(lvSEXP);
    Rcpp::traits::input_parameter< const Rcpp::List& >::type catvals(catvalsSEXP);
    Rcpp::traits::input_parameter< int >::type nvar(nvarSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type sigma_hat(sigma_hatSEXP);
    rcpp_result_gen = Rcpp::wrap(d_vech_joint_exp_d_tau(th, lv, catvals, nvar, sigma_hat));
    return rcpp_result_gen;
END_RCPP
}
// d_mu_d_tau_all
arma::mat d_mu_d_tau_all(const Rcpp::NumericVector& th, const Rcpp::IntegerVector& lv, int nvar);
RcppExport SEXP sourceCpp_1_d_mu_d_tau_all(SEXP thSEXP, SEXP lvSEXP, SEXP nvarSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type th(thSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type lv(lvSEXP);
    Rcpp::traits::input_parameter< int >::type nvar(nvarSEXP);
    rcpp_result_gen = Rcpp::wrap(d_mu_d_tau_all(th, lv, nvar));
    return rcpp_result_gen;
END_RCPP
}
// d_sigma_d_tau_vec
arma::mat d_sigma_d_tau_vec(const Rcpp::NumericVector& th, const Rcpp::IntegerVector& lv, const Rcpp::List& catvals, int nvar, const arma::mat& sigma_hat, const Rcpp::NumericVector& mus);
RcppExport SEXP sourceCpp_1_d_sigma_d_tau_vec(SEXP thSEXP, SEXP lvSEXP, SEXP catvalsSEXP, SEXP nvarSEXP, SEXP sigma_hatSEXP, SEXP musSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type th(thSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type lv(lvSEXP);
    Rcpp::traits::input_parameter< const Rcpp::List& >::type catvals(catvalsSEXP);
    Rcpp::traits::input_parameter< int >::type nvar(nvarSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type sigma_hat(sigma_hatSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type mus(musSEXP);
    rcpp_result_gen = Rcpp::wrap(d_sigma_d_tau_vec(th, lv, catvals, nvar, sigma_hat, mus));
    return rcpp_result_gen;
END_RCPP
}
// computeDelta_GEE
arma::mat computeDelta_GEE(const Rcpp::NumericVector& tau, const Rcpp::IntegerVector& lv, const Rcpp::List& catvals, int nvar, const arma::mat& sigma_hat, const Rcpp::NumericVector& mus, const arma::mat& lambda, const arma::mat& psi, const Rcpp::List& combs, const Rcpp::List& model_context);
RcppExport SEXP sourceCpp_1_computeDelta_GEE(SEXP tauSEXP, SEXP lvSEXP, SEXP catvalsSEXP, SEXP nvarSEXP, SEXP sigma_hatSEXP, SEXP musSEXP, SEXP lambdaSEXP, SEXP psiSEXP, SEXP combsSEXP, SEXP model_contextSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type tau(tauSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type lv(lvSEXP);
    Rcpp::traits::input_parameter< const Rcpp::List& >::type catvals(catvalsSEXP);
    Rcpp::traits::input_parameter< int >::type nvar(nvarSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type sigma_hat(sigma_hatSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type mus(musSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type lambda(lambdaSEXP);
    Rcpp::traits::input_parameter< const arma::mat& >::type psi(psiSEXP);
    Rcpp::traits::input_parameter< const Rcpp::List& >::type combs(combsSEXP);
    Rcpp::traits::input_parameter< const Rcpp::List& >::type model_context(model_contextSEXP);
    rcpp_result_gen = Rcpp::wrap(computeDelta_GEE(tau, lv, catvals, nvar, sigma_hat, mus, lambda, psi, combs, model_context));
    return rcpp_result_gen;
END_RCPP
}
// compute_scores
Rcpp::List compute_scores(Rcpp::NumericVector params, Rcpp::List model_context, bool diagonal_weight);
RcppExport SEXP sourceCpp_1_compute_scores(SEXP paramsSEXP, SEXP model_contextSEXP, SEXP diagonal_weightSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type params(paramsSEXP);
    Rcpp::traits::input_parameter< Rcpp::List >::type model_context(model_contextSEXP);
    Rcpp::traits::input_parameter< bool >::type diagonal_weight(diagonal_weightSEXP);
    rcpp_result_gen = Rcpp::wrap(compute_scores(params, model_context, diagonal_weight));
    return rcpp_result_gen;
END_RCPP
}
// estimate_parameters_gee
Rcpp::List estimate_parameters_gee(Rcpp::NumericVector start_params, Rcpp::List model_context, int max_iter, double tol, double initial_step, int max_step_halving, bool diagonal_weight, bool verbose);
RcppExport SEXP sourceCpp_1_estimate_parameters_gee(SEXP start_paramsSEXP, SEXP model_contextSEXP, SEXP max_iterSEXP, SEXP tolSEXP, SEXP initial_stepSEXP, SEXP max_step_halvingSEXP, SEXP diagonal_weightSEXP, SEXP verboseSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type start_params(start_paramsSEXP);
    Rcpp::traits::input_parameter< Rcpp::List >::type model_context(model_contextSEXP);
    Rcpp::traits::input_parameter< int >::type max_iter(max_iterSEXP);
    Rcpp::traits::input_parameter< double >::type tol(tolSEXP);
    Rcpp::traits::input_parameter< double >::type initial_step(initial_stepSEXP);
    Rcpp::traits::input_parameter< int >::type max_step_halving(max_step_halvingSEXP);
    Rcpp::traits::input_parameter< bool >::type diagonal_weight(diagonal_weightSEXP);
    Rcpp::traits::input_parameter< bool >::type verbose(verboseSEXP);
    rcpp_result_gen = Rcpp::wrap(estimate_parameters_gee(start_params, model_context, max_iter, tol, initial_step, max_step_halving, diagonal_weight, verbose));
    return rcpp_result_gen;
END_RCPP
}
