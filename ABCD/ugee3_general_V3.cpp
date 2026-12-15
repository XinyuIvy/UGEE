#include <Rcpp.h>
#include <RcppEigen.h>

using namespace Rcpp;
using namespace Eigen;

// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::export]]
SEXP ugee3_general(Rcpp::List dij_all, // List of t distance matrices (n×n) — one for each modality
                   NumericVector grp_all, // Vector of subject group labels (can be >2 groups).
                   Nullable<NumericMatrix> z = R_NilValue,     // Optional n×p covariate matrix
                   Nullable<NumericMatrix> R_input = R_NilValue, // Optional t×t working correlation matrix between modalities
                   double tol = 1e-5,
                   int maxiter = 1000,
                   std::string interaction_type = "none"         // "none" | "cov_last" | "modality"
) {
  
  // ---------- Groups and Lists ----------
  int t = dij_all.size();
  const int n_tot = grp_all.size();
  
  // Re-code arbitrary group labels to consecutive 1..K and compute K 
  // In case they are character or start from 0
  // ---- stable recode: sort unique labels, smallest -> 1 ----
  std::vector<double> labs;
  labs.reserve(n_tot);
  for (int i = 0; i < n_tot; ++i) {
    double v = grp_all[i];
    if (R_IsNA(v) || R_IsNaN(v)) continue;
    labs.push_back(v);
  }
  std::sort(labs.begin(), labs.end());
  labs.erase(std::unique(labs.begin(), labs.end()), labs.end()); // unique after sort
  
  const int Kx = (int)labs.size();
  std::unordered_map<double,int> lab2id; lab2id.reserve(Kx);
  for (int k = 0; k < Kx; ++k) lab2id[labs[k]] = k + 1;  // labs[0] -> 1 (baseline), labs[1] -> 2, ...
  
  std::vector<int> G(n_tot, 1); // default to baseline 1 for any NA
  for (int i = 0; i < n_tot; ++i) {
    double v = grp_all[i];
    auto it = lab2id.find(v);
    if (it != lab2id.end()) G[i] = it->second;
  }

  // unique group pairs minus baseline
  const int G_eff = (Kx*(Kx+1)/2 - 1); 
  
  // ---------- Use the first modality distance matrix to get n ----------
  NumericMatrix v1 = dij_all[0];
  const int n = v1.nrow();
  
  // ---------- Map dij_all to Eigen once (avoid operator= ambiguity) ----------
  // Y provides Eigen matrix views of the same numeric data as dij_all.
  // Numerically identical to dij_all[[tt]], but faster for linear algebra.
  // Example: dij_all[[1]][i, j] == Y[0](i, j)
  std::vector<NumericMatrix> Y_nm; Y_nm.reserve(t);
  std::vector<Map<MatrixXd>>   Y;   Y.reserve(t);
  for (int tt = 0; tt < t; ++tt) {
    NumericMatrix tmp = dij_all[tt];               // explicit convert from List proxy
    Y_nm.push_back(tmp);                            // store Rcpp matrix (lifetime owner)
    Y.emplace_back(Map<MatrixXd>(Y_nm.back().begin(), n, n)); // Eigen map
  }
  
  // ---------- Covariates (as Euclidean distance matrices) (optional) ----------
  // Conduct the same Eigen mapping as the outcome
  // 
  int n_cov = 0;
  bool has_covariates = !z.isNull();
  
  NumericMatrix z_in;
  Map<MatrixXd> Z(nullptr, 0, 0);
  if (has_covariates) {
    z_in = as<NumericMatrix>(z);
    n_cov = z_in.ncol();
    new (&Z) Map<MatrixXd>(z_in.begin(), n, n_cov);
  }

  
  // ---------- Working correlation ----------
  MatrixXd R(t, t);
  if (R_input.isNotNull()) {
    NumericMatrix R_mat(R_input);
    R = as<Map<MatrixXd>>(R_mat);
  } else {
    R.setIdentity();
  }
  
  // ---------- Parameter count ----------
  int p = 1 + (t - 1) + G_eff + n_cov;
  if (interaction_type == "cov_last") {
    p += G_eff;
  } else if (interaction_type == "modality") {
    p += (t - 1) * G_eff;
  }
  
  // Column block starts
  const int base_m  = 1;                 // modality dummies (t-1)
  const int base_g  = base_m + (t - 1);  // group block
  const int base_x  = base_g + G_eff;    // covariates
  const int base_it = base_x + n_cov;    // interactions
  const bool use_inter_covlast = (interaction_type == "cov_last") && has_covariates && (n_cov > 0);
  const bool use_inter_modal   = (interaction_type == "modality");
  
  
  // ---------- Index for unordered-with-replacement group pairs ----------
  // Order: (2,2),(3,3),...,(K,K) [within, (K-1) items], then cross in lex order
  // (1,2),(1,3),...,(1,K),(2,3),...,(K-1,K). Drop (1,1) => return -1.
  auto pair_index = [&](int a, int b, int K)->int {
    if (a > b) std::swap(a, b);              // enforce a<=b
    if (a == 1 && b == 1) return -1;         // baseline dropped
    
    const int within_count = K - 1;          // (2,2)..(K,K)
    // within first
    if (a == b) {
      if (a == 1) return -1;                 // (1,1) already handled
      return (a - 2);                        // (2,2)->0, (3,3)->1, ...
    }
    // cross: offset after within block
    int offset = within_count;
    
    // count cross pairs before row 'a'
    // for a' = 1..a-1, number of pairs is (K - a')
    long long pairs_before_a = 0;
    for (int ap = 1; ap <= a - 1; ++ap) pairs_before_a += (K - ap);
    
    long long idx_in_row = (b - a - 1);      // in row a: b runs (a+1..K)
    return offset + (int)(pairs_before_a + idx_in_row);
  };
  
  // ---------- State & workspace ----------
  int iter = 0;
  double err = 1.0;
  
  VectorXd theta = 0.2 * VectorXd::Ones(p);
  VectorXd theta_new = theta;
  
  MatrixXd delta = MatrixXd::Zero(t, p);   // design (t x p) per pair
  VectorXd fi_all = VectorXd::Zero(t);     // observed per pair
  VectorXd Xb     = VectorXd::Zero(t);     // linear predictor
  VectorXd h      = VectorXd::Zero(t);     // mean
  
  VectorXd U      = VectorXd::Zero(p);     // score
  MatrixXd U_diff = MatrixXd::Zero(p, p);  // B matrix
  
  // temp buffers (reused)
  MatrixXd A(t, t), A_sqrt(t, t), V(t, t);
  VectorXd r(t), Vsolve_r(t);
  MatrixXd Hdelta(t, p), Vsolve_Hdelta(t, p);
  
  // ================= Main loop =================
  while (err >= tol) {
    U.setZero();
    U_diff.setZero();
    
    for (int i = 0; i < n - 1; ++i) {
      RowVectorXd Zi; if (has_covariates) Zi = Z.row(i);
      // const int gi = static_cast<int>(grp_all[i]);
      const int gi = G[i];
      
      for (int j = i + 1; j < n; ++j) {
        // const int gj = static_cast<int>(grp_all[j]);
        const int gj = G[j];
        
        // (1) observed across t
        for (int tt = 0; tt < t; ++tt) fi_all[tt] = Y[tt](i, j);
        
        // (2) build delta rows
        for (int tt = 0; tt < t; ++tt) {
          delta.row(tt).setZero();
          
          // intercept + modality dummies
          delta(tt, 0) = 1.0;
          for (int mm = 1; mm < t; ++mm)
            delta(tt, base_m + (mm - 1)) = (tt == mm) ? 1.0 : 0.0;
          
          // // group main
          // if (gi == gj && gi == 2)      delta(tt, base_g + 0) = 1.0;
          // else if (gi != gj)            delta(tt, base_g + 1) = 1.0;
          
          /// group main effect: fill column for pair (gi,gj) excluding (1,1)
          int k = pair_index(gi, gj, Kx);
          if (k >= 0) delta(tt, base_g + k) = 1.0;
          
          // cov diffs
          if (has_covariates) {
            for (int c=0; c<n_cov; ++c) {
              double diff = Z(i,c) - Z(j,c);
              double d_c = std::sqrt(diff * diff);
              delta(tt, base_x + c) = d_c;
            }
          }
          
          // // interactions
          if (use_inter_covlast && has_covariates && n_cov>0 && k>=0) {
            double diff_last = Z(i,n_cov-1) - Z(j,n_cov-1);
            double zlast = std::sqrt(diff_last * diff_last);
            delta(tt, base_it + k) = zlast;
          } else if (use_inter_modal && k>=0 && tt>=1) {
            int offset = base_it + (tt-1)*G_eff;
            delta(tt, offset + k) = 1.0;
          }
        }
        
        // (3) mean & V solve  (avoid explicit Vinv)
        Xb = delta * theta;
        Xb = Xb.cwiseMax(-700).cwiseMin(700);
        h  = Xb.array().exp().matrix();
        if (!h.allFinite()) continue;
        
        A.setZero();  A.diagonal() = h;           // A = diag(h)
        A_sqrt = A;  A_sqrt.diagonal() = h.array().sqrt().matrix();
        V.noalias() = A_sqrt * R * A_sqrt;
        
        Eigen::LDLT<MatrixXd> ldlt(V);            // symmetric PD
        if (ldlt.info()!=Success) continue;
        
        r = fi_all - h;                            // residual
        Hdelta.noalias() = A * delta;              // diag(h) * delta
        Vsolve_r      = ldlt.solve(r);
        Vsolve_Hdelta = ldlt.solve(Hdelta);
        
        // U  += (Hdelta)^T * V^{-1} * (fi - h)
        U.noalias()      += Hdelta.transpose() * Vsolve_r;
        
        // B  += (Hdelta)^T * V^{-1} * (Hdelta)
        U_diff.noalias() += Hdelta.transpose() * Vsolve_Hdelta;
      }
    }
    
    // (4) damped solve
    const double lambda = 1e-6;
    MatrixXd B_damped = U_diff;
    B_damped.diagonal().array() += lambda;
    VectorXd dtheta = B_damped.ldlt().solve(U);
    
    // simple step safeguard
    double step = 1.0;
    for (int ls=0; ls<10; ++ls) {
      theta_new = theta + step * dtheta;
      if ((theta_new - theta).lpNorm<Infinity>() <= 2.0) break;
      step *= 0.5;
    }
    
    err = (theta_new - theta).lpNorm<Infinity>();
    theta = theta_new;
    ++iter;
    if (iter > maxiter) {
      Rcerr << "Not converge!\n";
      break;
    }
  }
  
  
  // ================= Sandwich =================
  MatrixXd B = U_diff / (n * (n - 1) / 2.0);
  
  VectorXd v_i = VectorXd::Zero(p);
  MatrixXd Sigma_U = MatrixXd::Zero(p, p);
  
  // reuse buffers
  MatrixXd delta2 = MatrixXd::Zero(t, p);
  VectorXd fi2 = VectorXd::Zero(t);
  VectorXd Xb2 = VectorXd::Zero(t);
  VectorXd h2  = VectorXd::Zero(t);
  MatrixXd Hdelta2(t, p), Vsolve_Hdelta2(t, p);
  VectorXd r2(t), Vsolve_r2(t);
  
  for (int i = 0; i < n; ++i) {
    v_i.setZero();
    RowVectorXd Zi; if (has_covariates) Zi = Z.row(i);
    const int gi = G[i];  /// use recoded group id
    
    for (int j = 0; j < n; ++j) {
      if (j == i) continue;
      const int gj = G[j];  /// use recoded group id
      
      // fi across t
      for (int tt = 0; tt < t; ++tt) fi2[tt] = Y[tt](i, j);
      
      // delta rows
      for (int tt = 0; tt < t; ++tt) {
        delta2.row(tt).setZero();
        
        delta2(tt, 0) = 1.0;
        for (int mm = 1; mm < t; ++mm)
          delta2(tt, base_m + (mm - 1)) = (tt == mm) ? 1.0 : 0.0;
        
        /// group main effect in sandwich: same pair-index logic
        int k = pair_index(gi, gj, Kx);
        if (k >= 0) {
          delta2(tt, base_g + k) = 1.0;
        }
        
        if (has_covariates){
          for (int c=0;c<n_cov;++c){
            double diff=Z(i,c)-Z(j,c);
            double d_c=std::sqrt(diff*diff);
            delta2(tt, base_x+c)=d_c;
          }
        }
        if (use_inter_covlast && has_covariates && n_cov>0 && k>=0){
          double diff_last=Z(i,n_cov-1)-Z(j,n_cov-1);
          double zlast=std::sqrt(diff_last*diff_last);
          delta2(tt, base_it+k)=zlast;
        } else if (use_inter_modal && k>=0 && tt>=1){
          int offset=base_it+(tt-1)*G_eff;
          delta2(tt, offset+k)=1.0;
        }
      }
      
      // mean & V solve
      Xb2 = delta2 * theta;
      Xb2 = Xb2.cwiseMax(-700).cwiseMin(700);
      h2  = Xb2.array().exp().matrix();
      if(!h2.allFinite()) continue;
      
      A.setZero();  A.diagonal() = h2;
      A_sqrt = A;  A_sqrt.diagonal() = h2.array().sqrt().matrix();
      V.noalias() = A_sqrt * R * A_sqrt;
      Eigen::LDLT<MatrixXd> ldlt2(V);
      if(ldlt2.info()!=Success) continue;
      
      r2 = fi2 - h2;
      Hdelta2.noalias() = A * delta2;
      Vsolve_r2 = ldlt2.solve(r2);
      if(!Vsolve_r2.allFinite()) continue;
      
      v_i.noalias() += (Hdelta2.transpose() * Vsolve_r2) / (n - 1);
    }
    
    Sigma_U.noalias() += (4.0 / (n - 1)) * (v_i * v_i.transpose());
  }
  
  MatrixXd B_pinv = B.completeOrthogonalDecomposition().pseudoInverse();
  MatrixXd Sigma_theta = (B_pinv * Sigma_U * B_pinv) / n;
  VectorXd sigma_theta = Sigma_theta.diagonal();
  
  return List::create(
    Named("theta")             = wrap(theta),
    Named("Sigma_theta")       = wrap(Sigma_theta),
    Named("sigma_theta")       = wrap(sigma_theta),
    Named("p")                 = p,
    Named("interaction_type")  = interaction_type
  );
}
