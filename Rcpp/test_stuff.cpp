#include <RcppArmadillo.h>
// [[Rcpp::interfaces(r, cpp)]]
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

const double pi = 3.1415926535897;

///********************************************************************
///** pbv_rcpp_pnorm0
double pbv_rcpp_pnorm0( double z)
{
  double y = ::Rf_pnorm5(z, 0.0, 1.0, 1, 0);
  //--- OUTPUT
  return y;
}
///********************************************************************

///********************************************************************
///** pbv_rcpp_pnorm
// [[Rcpp::export]]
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
///********************************************************************



///********************************************************************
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
///********************************************************************




///********************************************************************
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
///********************************************************************



////** own function pvivnorm_wls
double pbivnorm__rcpp_wls0(double x, double y, double rho) {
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

Rcpp::NumericVector pbivnorm__rcpp_wls( Rcpp::NumericVector x, Rcpp::NumericVector y,
                                        Rcpp::NumericVector rho)
{
  int N = x.size();
  Rcpp::NumericVector res(N);
  for (int ii=0; ii<N; ii++){
    res[ii] = pbivnorm__rcpp_wls0(x[ii], y[ii], rho[ii]);
  }
  //--- OUTPUT
  return res;
}

///********************************************************************

// [[Rcpp::export]]
Rcpp::NumericMatrix minus_mat(const Rcpp::NumericMatrix& X, const NumericVector& Y) {
  int nrow = X.nrow();
  int ncol = X.ncol();
  
  // Create output matrix
  Rcpp::NumericMatrix result(nrow, ncol);
  
  // Subtract mus from each row of X
  for (int i = 0; i < nrow; i++) {
    for (int j = 0; j < ncol; j++) {
      result(i, j) = X(i, j) - Y[j];
    }
  }
  
  return result;
}


// [[Rcpp::export]]
Rcpp::NumericMatrix createDummies(const Rcpp::NumericMatrix& X, 
                                  const Rcpp::IntegerVector& lv) {
  
  int ntot = X.nrow();  // Number of observations
  int nvar = X.ncol();  // Number of variables
  
  // Calculate total number of dummy variables
  int total_dummy_cols = 0;
  for (int var = 0; var < nvar; var++) {
    total_dummy_cols += lv[var] - 1;  // One less dummy than categories
  }
  
  // Create output matrix
  Rcpp::NumericMatrix Xd(ntot, total_dummy_cols);
  
  int current_col = 0;  // Track current column in output matrix
  
  // Process each variable
  for (int var = 0; var < nvar; var++) {
    int ncat = lv[var];          // Number of categories for this variable
    int ndummy = ncat - 1;       // Number of dummy variables for this variable
    
    // Get the data for this variable
    Rcpp::NumericVector x = X(_, var);
    
    // Find minimum value
    double minx = min(x);
    
    // Create dummy variables for this variable
    int categ = minx - 1;  // Start one below the minimum
    
    for (int d = 0; d < ndummy; d++) {
      categ = categ + 1;  // Increment category
      
      // Fill this dummy column for all observations
      for (int i = 0; i < ntot; i++) {
        Xd(i, current_col + d) = (x[i] > categ) ? 1.0 : 0.0;
      }
    }
    
    // Move to next block of dummy variables
    current_col += ndummy;
  }
  
  return Xd;
}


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


// [[Rcpp::export]]
Rcpp::List create_combs(int nvar, const Rcpp::NumericMatrix& sigma_mat) {
  if (sigma_mat.nrow() != nvar || sigma_mat.ncol() != nvar) {
    stop("sigma_mat must be a square matrix of size nvar x nvar");
  }
  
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





// [[Rcpp::export]]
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
        double term1 = pbivnorm__rcpp_wls0(th1_i, th2_j, correlation);
        double term2 = pbivnorm__rcpp_wls0(th1_im1, th2_j, correlation) * -1.0;
        double term3 = pbivnorm__rcpp_wls0(th1_i, th2_jm1, correlation) * -1.0;
        double term4 = pbivnorm__rcpp_wls0(th1_im1, th2_jm1, correlation);
        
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





// [[Rcpp::export]]
Rcpp::NumericMatrix create_upper_weight_matrix(const Rcpp::NumericVector& th,
                                               const Rcpp::IntegerVector& lv,
                                               int nvar,
                                               const Rcpp::NumericMatrix& polychors) {
  
  // Convert inputs
  int n_th = th.size();
  
  // Initialize matrix
  Rcpp::NumericMatrix weight_mat(n_th, n_th);
  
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
        p = polychors(var_i, var_j);  // 0-based indexing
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
  
  // Fill diagonal
  for (int i = 0; i < n_th; i++) {
    double th_pr = pbv_rcpp_pnorm0(-th[i]);
    weight_mat(i, i) = th_pr * (1.0 - th_pr);
  }
  
  return weight_mat;
}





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


// [[Rcpp::export]]
Rcpp::NumericMatrix compute_vech_by_row(const Rcpp::NumericMatrix& mat) {
  int nrow = mat.nrow();
  int p = mat.ncol();
  int n_pairs = p * (p - 1) / 2;
  
  Rcpp::NumericMatrix output(nrow, n_pairs);  
  
  for (int i = 0; i < nrow; i++) {
    int idx = 0;
    for (int j = 0; j < p; j++) {
      for (int k = j + 1; k < p; k++) {
        output(i, idx) = mat(i, j) * mat(i, k);
        idx++;
      }
    }
  }
  
  return output;
}




// [[Rcpp::export]]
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
Rcpp::NumericMatrix compute_sigma_hat(const Rcpp::NumericMatrix& lambda,
                                      const Rcpp::NumericMatrix& psi,
                                      const Rcpp::NumericMatrix& theta) {
  arma::mat lambda_arma = Rcpp::as<arma::mat>(lambda);
  arma::mat psi_arma = Rcpp::as<arma::mat>(psi);	
  arma::mat theta_arma = Rcpp::as<arma::mat>(theta);
  return wrap(lambda_arma * psi_arma * lambda_arma.t() + theta_arma);  
}





// transform so to rcpp (like compute_sigma_hat)
//// [[Rcpp::export]]
//arma::mat compute_scores(const arma::mat& Delta, 
//                         const arma::mat& W_inv, 
//                         const arma::mat& e){
//  
//  arma::mat Scores = (Delta.t() * W_inv * e.t()).t();
//  
//  return(Scores);
//  
//}

///********************************************************************
// [[Rcpp::export]]
Rcpp::NumericVector compute_moments(Rcpp::NumericVector params, Rcpp::List model_context){
  
  //GLIST
  Rcpp::List m_free_idx = model_context["m.free.idx"];
  Rcpp::List x_free_idx = model_context["x.free.idx"];
  Rcpp::List GLIST_template = model_context["GLIST.template"];
  Rcpp::LogicalVector isSymmetric = model_context["isSymmetric"];
  
  
  Rcpp::List GLIST = x2GLIST_withtheta(params,m_free_idx,x_free_idx,
                                       GLIST_template,isSymmetric);
  
  
  //simga_hat
  Rcpp::NumericMatrix lambda = GLIST["lambda"];	
  Rcpp::NumericMatrix psi = GLIST["psi"];
  Rcpp::NumericMatrix theta = GLIST["theta"];
  
  Rcpp::NumericMatrix sigma_hat = compute_sigma_hat(lambda,psi,theta);
  
  //th.pr
  Rcpp::NumericVector tau = GLIST["tau"];
  Rcpp::NumericVector th_pr = pbv_rcpp_pnorm(tau*-1);
  
  //mus
  Rcpp::IntegerVector lv = model_context["lv"];
  int nvar = model_context["nvar"];
  Rcpp::List catvals = model_context["catvals"];
  Rcpp::NumericVector mus = apply_get_mus(tau, lv, nvar,  catvals);
  
  //sigma
  Rcpp::List combs = create_combs(nvar,sigma_hat);
  Rcpp::NumericVector joint_exps = apply_get_joint_exp(combs,tau,lv,nvar,catvals);
  Rcpp::NumericVector sigma = compute_sigma(joint_exps,mus);
  
  //concat
  return(concat_two(th_pr,sigma));
}


// [[Rcpp::export]]
NumericMatrix compute_jacobian_fast(
    Rcpp::NumericVector params, 
    Rcpp::List model_context,
    double eps = 1e-4) {
  
  int n_params = params.size();
  NumericVector f_base = compute_moments(params, model_context);
  int n_outputs = f_base.size();
  
  NumericMatrix J(n_outputs, n_params);
  
  // Pre-allocate working vectors (ONCE)
  NumericVector params_plus = clone(params);
  NumericVector params_minus = clone(params);
  NumericVector f_plus(n_outputs);
  NumericVector f_minus(n_outputs);
  
  for (int j = 0; j < n_params; j++) {
    double original_val = params[j];
    double h = eps * std::max(1.0, std::abs(original_val));
    
    // Reuse vectors instead of reallocating
    params_plus = clone(params);
    params_minus = clone(params);
    
    params_plus[j] = original_val + h;
    params_minus[j] = original_val - h;
    
    f_plus = compute_moments(params_plus, model_context);
    f_minus = compute_moments(params_minus, model_context);
    
    for (int i = 0; i < n_outputs; i++) {
      J(i, j) = (f_plus[i] - f_minus[i]) / (2.0 * h);
    }
    
    // Restore (not strictly needed since we clone each iteration)
    params_plus[j] = original_val;
    params_minus[j] = original_val;
  }
  
  return J;
}



// [[Rcpp::export]]
NumericMatrix compute_jacobian(
    Rcpp::NumericVector params, 
    Rcpp::List model_context,
    double eps = 1e-4) {
  
  int n_params = params.size();
  int n_outputs;
  
  // Get output dimension by calling function once
  NumericVector f_base = compute_moments(params, model_context);
  n_outputs = f_base.size();
  
  NumericMatrix J(n_outputs, n_params);
  
  // Richardson extrapolation (most accurate)
  for (int j = 0; j < n_params; j++) {
    std::vector<double> D(4); // 4-point Richardson
    std::vector<double> steps(4);
    
    for (int k = 0; k < 4; k++) {
      double h = eps * std::max(1.0, std::abs(params[j])) / std::pow(2.0, k);
      steps[k] = h;
      
      NumericVector params_plus = clone(params);
      NumericVector params_minus = clone(params);
      params_plus[j] += h;
      params_minus[j] -= h;
      
      NumericVector f_plus = compute_moments(params_plus, model_context);
      NumericVector f_minus = compute_moments(params_minus, model_context);
      
      // Store central differences for this step size
      std::vector<double> central_diff(n_outputs);
      for (int i = 0; i < n_outputs; i++) {
        central_diff[i] = (f_plus[i] - f_minus[i]) / (2.0 * h);
      }
      
      if (k == 0) {
        for (int i = 0; i < n_outputs; i++) {
          J(i, j) = central_diff[i];
        }
      } else {
        // Richardson extrapolation
        for (int i = 0; i < n_outputs; i++) {
          double current = J(i, j);
          J(i, j) = current + (current - central_diff[i]) / (std::pow(4.0, k) - 1.0);
        }
      }
    }
  }
  
  
  return J;
}




// [[Rcpp::export]]
Rcpp::NumericMatrix compute_jacobian_simple(
    Rcpp::NumericVector params, 
    Rcpp::List model_context,
    double eps = 1e-4) {
  
  // This uses r=2 (similar to R's numDeriv with method="simple")
  int r = 2;  // Two-point Richardson (balance of speed/accuracy)
  int n_params = params.size();
  
  Rcpp::NumericVector f_base = compute_moments(params, model_context);
  int n_outputs = f_base.size();
  
  Rcpp::NumericMatrix J(n_outputs, n_params);
  Rcpp::NumericVector params_perturbed(n_params);
  Rcpp::NumericVector f_plus(n_outputs);
  Rcpp::NumericVector f_minus(n_outputs);
  
  for (int j = 0; j < n_params; j++) {
    double xj = params[j];
    
    // Two step sizes for Richardson r=2
    double h1 = eps * std::max(1.0, std::abs(xj));
    double h2 = h1 / 2.0;
    
    // Results for step size h1
    params_perturbed = Rcpp::clone(params);
    params_perturbed[j] = xj + h1;
    f_plus = compute_moments(params_perturbed, model_context);
    
    params_perturbed = Rcpp::clone(params);
    params_perturbed[j] = xj - h1;
    f_minus = compute_moments(params_perturbed, model_context);
    
    // First approximation (central difference with h1)
    std::vector<double> D1(n_outputs);
    for (int i = 0; i < n_outputs; i++) {
      D1[i] = (f_plus[i] - f_minus[i]) / (2.0 * h1);
    }
    
    // Results for step size h2
    params_perturbed = Rcpp::clone(params);
    params_perturbed[j] = xj + h2;
    f_plus = compute_moments(params_perturbed, model_context);
    
    params_perturbed = Rcpp::clone(params);
    params_perturbed[j] = xj - h2;
    f_minus = compute_moments(params_perturbed, model_context);
    
    // Second approximation (central difference with h2)
    std::vector<double> D2(n_outputs);
    for (int i = 0; i < n_outputs; i++) {
      D2[i] = (f_plus[i] - f_minus[i]) / (2.0 * h2);
    }
    
    // Richardson extrapolation (r=2)
    // D_improved = D2 + (D2 - D1) / (4^1 - 1) = D2 + (D2 - D1)/3
    for (int i = 0; i < n_outputs; i++) {
      J(i, j) = D2[i] + (D2[i] - D1[i]) / 3.0;
    }
  }
  
  return J;
}

















//******************************************************************************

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

// [[Rcpp::export]]
Rcpp::NumericMatrix compute_scores(Rcpp::NumericVector params, Rcpp::List model_context){
  
  //GLIST
  Rcpp::List m_free_idx = model_context["m.free.idx"];
  Rcpp::List x_free_idx = model_context["x.free.idx"];
  Rcpp::List GLIST_template = model_context["GLIST.template"];
  Rcpp::LogicalVector isSymmetric = model_context["isSymmetric"];
  
  Rcpp::List GLIST = x2GLIST_withtheta(params,m_free_idx,x_free_idx,
                                       GLIST_template,isSymmetric);

  //data
  Rcpp::NumericMatrix X = model_context["data"];
  Rcpp::NumericMatrix Xd = model_context["data_dummies"];
  
  //simga_hat
  Rcpp::NumericMatrix lambda = GLIST["lambda"];	
  Rcpp::NumericMatrix psi = GLIST["psi"];
  Rcpp::NumericMatrix theta = GLIST["theta"];
  
  Rcpp::NumericMatrix sigma_hat = compute_sigma_hat(lambda,psi,theta);
  
  //th.pr
  Rcpp::NumericVector tau = GLIST["tau"];
  Rcpp::NumericVector th_pr = pbv_rcpp_pnorm(tau*-1);
  
  //e1
  Rcpp::NumericMatrix e1 = minus_mat(Xd,th_pr);
  
  //mus
  Rcpp::IntegerVector lv = model_context["lv"];
  int nvar = model_context["nvar"];
  Rcpp::List catvals = model_context["catvals"];
  Rcpp::NumericVector mus = apply_get_mus(tau, lv, nvar,  catvals);
  
  //sigma
  Rcpp::List combs = create_combs(nvar,sigma_hat);
  Rcpp::NumericVector joint_exps = apply_get_joint_exp(combs,tau,lv,nvar,catvals);
  Rcpp::NumericVector sigma = compute_sigma(joint_exps,mus);
  
  //s_vech
  Rcpp::NumericMatrix y_minus_mu = minus_mat(X, mus); 
  Rcpp::NumericMatrix s_vech = compute_vech_by_row(y_minus_mu);
  
  //e2
  Rcpp::NumericMatrix e2 = minus_mat(s_vech,sigma); 
  
  //e
  Rcpp::NumericMatrix e = Rcpp::cbind(e1,e2);
  
  //weight matrix
    //compute upper left matrix
  Rcpp::NumericMatrix mat1 = create_upper_weight_matrix(tau, lv, nvar, sigma_hat);
    //convert matrices from before
  arma::vec sigma_arma = as<arma::vec>(sigma);
  arma::mat s_vech_arma = as<arma::mat>(s_vech);
  arma::mat mat1_arma = as<arma::mat>(mat1);
    //compute diagonal for lower right matrix
  int ncol_s_vech = s_vech_arma.n_cols;
  arma::mat s_vech_squared = arma::square(s_vech_arma);
  arma::rowvec col_means = arma::mean(s_vech_squared, 0);
  arma::vec sigma_squared = arma::square(sigma_arma);
  arma::rowvec sigma_squared_row = sigma_squared.t();
  arma::rowvec diag2 = col_means - sigma_squared_row;
  arma::mat mat2 = arma::diagmat(diag2);
  arma::mat W = block_diag_two(mat1_arma, mat2);
  arma::mat W_inv = arma::inv(W);
  
  //Delta
  Rcpp::NumericMatrix Delta = compute_jacobian_fast(params, model_context);
  
  //Scores
  arma::mat Delta_arma = as<arma::mat>(Delta);
  arma::mat e_arma = as<arma::mat>(e);
  arma::mat Scores = (Delta_arma.t() * W_inv * e_arma.t()).t();
  
  //concat
  return(wrap(Scores));
}

