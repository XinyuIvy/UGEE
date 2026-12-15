#include <Rcpp.h>
#include <RcppEigen.h>

using namespace Rcpp;
using namespace Eigen;

// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::export]]
SEXP ugee1_general(NumericMatrix dmat,                     // Single distance matrix (n×n)
                   NumericVector grp_all,                  // Group labels (>2 allowed)
                   Nullable<NumericMatrix> z = R_NilValue,// Optional n×p covariate matrix
                   double tol = 1e-5,
                   int maxiter = 1000,
                   bool include_interaction = false) {
  
  // ---------- Basic setup ----------
  const int n = dmat.nrow();
  
  // ---------- Recode group labels to 1..K ----------
  std::map<double,int> lab2id;
  int next_id = 1;
  std::vector<int> G(n);
  for (int i = 0; i < n; ++i) {
    double lab = grp_all[i];
    auto it = lab2id.find(lab);
    if (it == lab2id.end()) {
      lab2id[lab] = next_id;
      G[i] = next_id++;
    } else {
      G[i] = it->second;
    }
  }
  const int Kx = lab2id.size();
  const int G_eff = Kx * (Kx + 1) / 2 - 1;
  
  // ---------- Map outcome distance matrix ----------
  // Y provides an Eigen view of the same numeric data as dmat.
  // Numerically identical to dmat(i,j), but faster for linear algebra.
  Map<MatrixXd> Y(dmat.begin(), n, n);
  
  // ---------- Covariates (as Euclidean distance matrices) ----------
  int n_cov = 0;
  bool has_covariates = !z.isNull();
  
  NumericMatrix z_in;
  Map<MatrixXd> Z(nullptr, 0, 0);
  
  if (has_covariates) {
    z_in = as<NumericMatrix>(z);
    n_cov = z_in.ncol();
    new (&Z) Map<MatrixXd>(z_in.begin(), n, n_cov);
  }
  
  // ---------- Helper: index for unordered-with-replacement group pairs ----------
  auto pair_index = [&](int a, int b, int K)->int {
    if (a > b) std::swap(a, b);
    if (a == 1 && b == 1) return -1;
    const int within_count = K - 1;
    if (a == b) {
      if (a == 1) return -1;
      return (a - 2);
    }
    long long pairs_before_a = 0;
    for (int ap = 1; ap <= a - 1; ++ap) pairs_before_a += (K - ap);
    long long idx_in_row = (b - a - 1);
    return within_count + (int)(pairs_before_a + idx_in_row);
  };
  
  // ---------- Parameter layout ----------
  int p = 1 + G_eff + n_cov + (include_interaction ? G_eff : 0);
  const int base_g = 1;
  const int base_x = base_g + G_eff;
  const int base_it = base_x + n_cov;
  const bool use_inter = include_interaction && has_covariates && (n_cov > 0);
  
  // ---------- State & workspace ----------
  int iter = 0;
  double err = 1.0;
  
  VectorXd theta = 0.2 * VectorXd::Ones(p);
  VectorXd theta_new = theta;
  VectorXd delta = VectorXd::Zero(p);
  VectorXd U = VectorXd::Zero(p);
  MatrixXd U_diff = MatrixXd::Zero(p, p);
  
  // ================= Main loop =================
  while (err >= tol) {
    U.setZero();
    U_diff.setZero();
    
    for (int i = 0; i < n - 1; ++i) {
      const int gi = G[i];
      for (int j = i + 1; j < n; ++j) {
        const int gj = G[j];
        const int k = pair_index(gi, gj, Kx);
        
        delta.setZero();
        delta[0] = 1.0;
        if (k >= 0) delta[base_g + k] = 1.0;
        
        if (has_covariates) {
          for (int c = 0; c < n_cov; ++c) {
            double diff = Z(i, c) - Z(j, c);
            double d_c = std::sqrt(diff * diff); // Euclidean distance (1D)
            delta[base_x + c] = d_c;
          }
          if (use_inter && k >= 0) {
            double diff_last = Z(i, n_cov - 1) - Z(j, n_cov - 1);
            double zlast = std::sqrt(diff_last * diff_last);
            delta[base_it + k] = zlast;
          }
        }
        
        double Xb = delta.dot(theta);
        Xb = std::max(-700.0, std::min(700.0, Xb));
        double h = std::exp(Xb);
        double resid = Y(i, j) - h;
        if (!std::isfinite(h) || !std::isfinite(resid)) continue;
        
        
        U.noalias() += delta * resid;
        U_diff.selfadjointView<Upper>().rankUpdate(delta, h);
      }
    }
    
    U_diff = U_diff.selfadjointView<Upper>();
    MatrixXd B_damped = U_diff;
    B_damped.diagonal().array() += 1e-6;
    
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
  
  
  // ================= Sandwich variance =================
  MatrixXd B = U_diff / (n * (n - 1) / 2.0);
  VectorXd v_i = VectorXd::Zero(p);
  MatrixXd Sigma_U = MatrixXd::Zero(p, p);
  
  for (int i = 0; i < n; ++i) {
    v_i.setZero();
    const int gi = G[i];
    for (int j = 0; j < n; ++j) {
      if (j == i) continue;
      const int gj = G[j];
      const int k = pair_index(gi, gj, Kx);
      
      delta.setZero();
      delta[0] = 1.0;
      if (k >= 0) delta[base_g + k] = 1.0;
      
      if (has_covariates) {
        for (int c = 0; c < n_cov; ++c) {
          double diff = Z(i, c) - Z(j, c);
          double d_c = std::sqrt(diff * diff);
          delta[base_x + c] = d_c;
        }
        if (use_inter && k >= 0) {
          double diff_last = Z(i, n_cov - 1) - Z(j, n_cov - 1);
          double zlast = std::sqrt(diff_last * diff_last);
          delta[base_it + k] = zlast;
        }
      }
      
      double Xb = delta.dot(theta);
      Xb = std::max(-700.0, std::min(700.0, Xb));
      double h = std::exp(Xb);
      double resid = Y(i, j) - h;
      if (!std::isfinite(h) || !std::isfinite(resid)) continue;
      
      
      v_i.noalias() += (delta * resid) / (n - 1);
    }
    Sigma_U.noalias() += (4.0 / (n - 1)) * (v_i * v_i.transpose());
  }
  
  MatrixXd B_pinv = B.completeOrthogonalDecomposition().pseudoInverse();
  MatrixXd Sigma_theta = (B_pinv * Sigma_U * B_pinv) / n;
  VectorXd sigma_theta = Sigma_theta.diagonal();
  
  // ---------- Extract covariate effects ----------
  int cov_start = base_x;
  NumericVector beta_cov, se_cov;
  if (has_covariates) {
    beta_cov = wrap(theta.segment(cov_start, n_cov));
    se_cov   = wrap(sigma_theta.segment(cov_start, n_cov));
  }
  
  return List::create(
    Named("theta")        = wrap(theta),
    Named("Sigma_theta")  = wrap(Sigma_theta),
    Named("sigma_theta")  = wrap(sigma_theta),
    Named("beta_cov")     = beta_cov,    /// covariate coefficients
    Named("se_cov")       = se_cov,      /// covariate std errors
    Named("p")            = p
  );
}
