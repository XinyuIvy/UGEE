# sim_simmr <- function(dir, N, M, Q, pc, x.shift, rho, 
#                                     cov = "exchangeable", one.modality = FALSE,
#                                     continuous = TRUE, nsim = 1000) {
#   # break if file exists
#   path <- paste0(dir, "/sim_mmdmr")
#   fname <- paste(path, "N", N, "M", M, "Q", Q, "PC", pc, "res.Rdata", sep = "_")
#   if (file.exists(fname)) {
#     break
#   }
#   
#   # PCs to shift, can be selected at "all", "none", "##pct", or a number of PCs
#   if (is.na(as.numeric(pc))) {
#     if (pc == "all") {
#       x.pc <- 1:(M*Q)
#     } else if (pc == "none") {
#       x.pc <-  1
#       x.shift <- 0
#     } else {
#       pc.pct <- gsub("pct", "", pc)
#       x.pc <- 1:(floor(as.numeric(pc.pct)/100*M*Q))
#     }
#   } else {
#     x.pc <- 1:as.numeric(pc)
#   }
#   
#   # choose a correlation structure
#   # if block, rho is a vector of within correlation and between correlation
#   if (cov == "exchangeable") {
#     Sigma <- diag(1-rho, M*Q) + rho
#   } else if (cov == "ar1") {
#     expt <- abs(matrix(1:(M*Q) - 1, nrow = M*Q, ncol = M*Q, byrow = TRUE) - 
#                   (1:(M*Q) - 1))
#     Sigma <- rho^expt
#   } else if (cov == "block") {
#     Sigma <- matrix(rho[2], M*Q, M*Q) # between correlations
#     for (m in 1:M) {
#       Sigma[((m-1)*Q+1):(m*Q), ((m-1)*Q+1):(m*Q)] <- diag(1-rho[1], Q) + rho[1]
#     }
#   }
#   
#   phi <- eigen(Sigma)$vectors[,x.pc, drop = FALSE]
#   pc.shift <- x.shift*rowSums(phi)
#   
#   if (one.modality) {pc.shift[-(1:Q)] <- 0}
#   
#   # store input parameters and initial sim params
#   sim_params <- as.list(environment())
#   
#   sim_out <- NULL
#   mdmr_res <- NULL
#   mdmr_p_all <- NULL
#   mdmr_p <- vector("numeric", nsim)
#   evs <- NULL
#   sim_p <- NULL
#   
#   lm_p <- vector("numeric", nsim)
#   for (s in 1:nsim) {
#     print(paste0("Simulation: ", s))
#     
#     # generate covariate
#     if (continuous) {
#       x <- rnorm(N)
#     } else {
#       x <- rbinom(N, 1, x.prop)
#     }
#     
#     X <- cbind(`Intercept` = 1, x)
#     
#     D <- vector("list", M)
#     
#     # generate correlated sets of features
#     Yall <- rmvnorm(N, sigma = Sigma)
#     Yall <- Yall + x %*% t(pc.shift)
#     Y <- NULL
#     for (m in 1:M) {
#       # split into separate feature sets and get distance matrices
#       Y[[m]] <- Yall[,((m-1)*Q+1):(m*Q)]
#       D[[m]] <- dist(Y[[m]])
#     }
#   
#     # multiple MDMR
#     res <- simmr(D, X, "x", n.perm = 999, 
#                  pc.n = "all")
#     sim_p <- rbind(sim_p, res$perm.p)
#   }
#   c(sim_out, list(params = sim_params, sim.p = sim_p))
#   # if (debug) {
#   #   c(sim_out, list(params = sim_params, sim.p = sim_p))
#   # } else {
#   #   save(sim_p, sim_params,
#   #        file = paste(path, "N", N, "M", M, "Q", Q, "PC", pc, 
#   #                     "res.Rdata", sep = "_"))
#   # }
# }



### Generate group factor and index for each pair
### input: number of subject and probability being unhealthy
### both HC - 00; both Disease - 11; mixed - 10/01

delta_w <- function(nsub, prob = 0.5) {
  
  W <- rbinom(nsub, 1, prob) + 1
  
  delta_W12 <- outer(W, W, function(x, y) ifelse(x + y == 3, 1, 0))  # between-group
  delta_W22 <- outer(W, W, function(x, y) ifelse(x + y == 4, 1, 0))  # within-group
 
  return(list(
    W = W,
    delta_W22 = delta_W22,
    delta_W12 = delta_W12
  ))
}



### Define Gower's centering function
gower_center <- function(X) {
  X = as.matrix(X)
  n = nrow(X)  
  H = diag(n) - (1/n) * matrix(1, n, n)  # Gower's centering matrix
  X_centered = H %*% X  # apply the centered matrix H on X
  return(X_centered)
}


### Generate the correlation matrix among three distance matrices
### within_rho = (rho11, rho22, rho33)
### between_rho = (rho12, rho13, rho23)

mat_res <- function(nsub, mu_d, se_d, within_rho, between_rho, pdim, ndist = 3,
                    n_est = 5000, residual_dist = c("normal", "t"), t_df = 3){
  residual_dist <- match.arg(residual_dist)
  if (residual_dist == "t" && t_df <= 2) {
    stop("t_df must be greater than 2 when residual_dist = 't'.")
  }
  
  # ------------------- (1) Correlation structure -------------------
  mat = matrix(0, nrow = ndist, ncol = ndist)
  diag(mat) = within_rho
  mat[upper.tri(mat)] = mat[lower.tri(mat)] = between_rho
  
  # Expand correlation structure to pdim × ndist block form
  # expanded_mat = lapply(1:ndist, function(i) rep(mat[i, ], times = pdim)) %>%
  #   do.call(rbind, .) %>%
  #   apply(., 2, function(col) rep(col, pdim))
  expanded_mat = kronecker(mat, matrix(1, pdim, pdim))
  diag(expanded_mat) = 1
  # expanded_mat <- make_block_corr(pdim, ndist, within_rho, between_rho)
  
  # ------------------- (2) Covariance structure -------------------
  se_vector = rep(se_d, pdim*ndist)
  covariance_mat = (se_vector %*% t(se_vector)) * expanded_mat

  # ------------------- (3) Generate multivariate data -------------------
  rmv_residual <- function(n) {
    z <- mvrnorm(n, mu = rep(mu_d, pdim*ndist), Sigma = covariance_mat)
    if (residual_dist == "normal") {
      return(z)
    }
    row_scale <- sqrt((t_df - 2) / stats::rchisq(n, df = t_df))
    z * row_scale
  }

  mat_d = rmv_residual(nsub)
  
  # Split into modality-specific submatrices
  split_indices = split(1:ncol(mat_d), rep(1:ndist, pdim))
  
  d_list <- lapply(split_indices, function(idx) dist(mat_d[, idx], diag = TRUE, upper = TRUE))
  d_gower_list <- lapply(d_list, gower_center)
  
  # ------------------- (4) Bias correction constants (vectorized) -------------------
  # For each modality k = 1,...,ndist, compute:
  # c_p^{(k)} = log( Σ_{m=0}^{∞} ((4σ_k²)^(m/2)/m!) * Γ((p+m)/2)/Γ(p/2) )
  if(residual_dist == "normal" && within_rho == 0 && between_rho == 0){
    m_seq <- 0:100
    cp_sum <- sum(( (4 * se_d^2)^(m_seq / 2) / factorial(m_seq) ) *
                    gamma((pdim + m_seq) / 2) / gamma(pdim / 2))
    c_p <- log(cp_sum)
  }else{
    est_mat_d = rmv_residual(n_est)
    est_split_indices = split(1:ncol(est_mat_d), rep(1:ndist, pdim))
    est_d <- dist(est_mat_d[, est_split_indices[[1]]], diag = TRUE, upper = TRUE)
    # c_func <- function(c){mean(exp(est_d - c)) = 1}
    c_p <- log(mean(exp(est_d)) * n_est^2) - log(n_est^2)
  }
  
  # ------------------- (5) Return all -------------------
  return(list(
    correlation = expanded_mat,
    covariance = covariance_mat,
    matrix = mat_d,
    distance_list_ori = d_list,
    distance_list_gower = d_gower_list,
    c_p = c_p  # vector of bias-correction constants, one per modality
  ))
}


## Function to generate contrast matrix C based on the number of betas
## Input: number of distance matrices

generate_contrast_matrix <- function(ndist) {
  C <- matrix(0, nrow = ndist - 1, ncol = ndist)
  for (i in 1:(ndist - 1)) {
    C[i, i] <- 1
    C[i, i + 1] <- -1
  }
  return(C)
}

### Function to compute the Wald statistics based on beta and Sigma

getwald <- function(results, terms, difference = FALSE){

  betahat = results$theta[terms]
  sigma_betahat = results$Sigma_theta[terms, terms]
  
  # Wald test statistics (use ginv in case of the singularity)
  if(difference){
    C = generate_contrast_matrix(length(betahat))
    Wstat = t(C %*% betahat) %*% ginv(C %*% sigma_betahat %*% t(C)) %*% (C %*% betahat)
    df = length(terms)-1
    pval = pchisq(Wstat, df = df, lower.tail = FALSE)
    
  }else{
    Wstat = t(betahat) %*% ginv(sigma_betahat) %*% betahat
    df = length(terms)
    pval = pchisq(Wstat, df = df, lower.tail = FALSE)
  }

  return(pval)
}


wald_test_ugee1 <- function(theta, Sigma_theta, C) {
  est_diff <- as.numeric(C %*% theta)
  var_diff <- as.numeric(C %*% Sigma_theta %*% t(C))
  wald_stat <- est_diff^2 / var_diff
  p_value <- pchisq(wald_stat, df = 1, lower.tail = FALSE)
  list(
    wald_stat = wald_stat,
    p_value = p_value
  )
}


one_sim <- function(nsub, beta, between_rho, within_rho, delta_22, delta_12, W, resultfile, 
                    all_se = simConfig$se_d,
                    Working_Correlation = NULL, sim = sim,
                    residual_dist = c("normal", "t"), t_df = 3){
  residual_dist <- match.arg(residual_dist)
  
  # Generate residuals (has to be the original scale)
  residual_mats = mat_res(nsub, mu_d = simConfig$mu_d, se_d = simConfig$se_d, 
                           within_rho = within_rho, 
                           between_rho = between_rho, pdim = simConfig$pdim,
                           residual_dist = residual_dist, t_df = t_df)
  res = residual_mats$distance_list_ori
  # Correction 
  c = residual_mats$c_p
  
  # Linear a list of G
  Glist = lapply(1:simConfig$ndist, function(i) {
    offset <- switch(i,
                     0,                                # baseline modality (no main effect)
                     beta[2],                          # modality 2
                     beta[2] + beta[3]                 # modality 2 + modality 3
    )
    interaction_term <- switch(i,
                               matrix(0, nsub, nsub),                                   # modality 1: no interaction
                               beta[6] * delta_22 + beta[7] * delta_12,                 # modality 2
                               (beta[6] + beta[8]) * delta_22 + (beta[7] + beta[9]) * delta_12 # modality 2 + modality 3
    )
    exp(beta[1] + offset +
          beta[4] * delta_22 + beta[5] * delta_12 +              # group main effects
          interaction_term +
          as.matrix(res[[i]])-c)
  })
  
  Y = as.matrix(Reduce("+", Glist)) # is symmetric
  X = cbind(Intercept = 1, group = W) # design matrix
  
  # SIMMR
  if(DifferenceType == "Modality_By_Group") {
    simmr_result = NULL
    simmr_result$perm.p = rep(NA, 2)
    names(simmr_result$perm.p) = c("Dempster", "PC.Wilks")
    time_simmr = NULL
  }else{
    time_simmr = system.time({
      simmr_result = simmr(D = Glist, X, "group", n.perm = simConfig$nperm)
    })["elapsed"]
  }
  

  # UGEE1
  time_ugee1 = system.time({
    ugee1_result = ugee1_general(Y/3, W)
  })["elapsed"]
  

  # UGEE3
  time_ugee3 = system.time({
    
    # # ------------ UGEE3 interaction ------------
    
    if(DifferenceType == "Modality_By_Group") {
      if(Working_Correlation == "Exchangeable"){
        
        # Estimate correlation as input
        corr1 = dcortools::distcor(as.matrix(res[[1]]), as.matrix(res[[2]]))
        corr2 = dcortools::distcor(as.matrix(res[[1]]), as.matrix(res[[3]]))
        corr3 = dcortools::distcor(as.matrix(res[[2]]), as.matrix(res[[3]]))
        rho_hat = mean(c(corr1, corr2, corr3))
        R = matrix(rho_hat, 3, 3)
        diag(R) = 1
        ugee3_result = ugee3_general(dij_all = Glist, grp_all = W, R_input = R, interaction_type = "modality")
        
      }else{
        # Independent
        ugee3_result = ugee3_general(dij_all = Glist, grp_all = W, interaction_type = "modality")
      }
      
    # # ------------ UGEE3 main ------------
    } else {
      ugee3_result = ugee3_general(dij_all = Glist, grp_all = W)
    }
  })["elapsed"]
  
  
  # Compute p-values and stats
  
  w1_scale = chisq_stat(matrix(c(0, 1, 0), nrow = 1), ugee1_result$theta, ugee1_result$Sigma_theta)
  w1_location = chisq_stat(matrix(c(0, 0, 1), nrow = 1), ugee1_result$theta, ugee1_result$Sigma_theta)
  w1_joint = chisq_stat(matrix(c(0, 1, 0, 0, 0, 1), nrow = 2, byrow = TRUE), ugee1_result$theta, ugee1_result$Sigma_theta)
  
  if(DifferenceType == "Modality_By_Group"){
    
    p3_second = p3_both = p3_scale = p3_location = NA
    
    p3_second_scale = getwald(ugee3_result, terms = c(2,4,6))
    p3_second_location = getwald(ugee3_result, terms = c(2,5,7))
    p3_both_scale = getwald(ugee3_result, terms = c(2,3,4,6,8))
    p3_both_location = getwald(ugee3_result, terms = c(2,3,5,7,9))
    p3_joint = getwald(ugee3_result, terms = 2:9)

  }else{
    
    p3_second = getwald(ugee3_result, terms = 2)
    p3_both = getwald(ugee3_result, terms = 2:3)
    p3_scale = getwald(ugee3_result, terms = 4)
    p3_location = getwald(ugee3_result, terms = 5)
    p3_second_scale = getwald(ugee3_result, terms = c(2,4))
    p3_second_location = getwald(ugee3_result, terms = c(2,5))
    p3_both_scale = getwald(ugee3_result, terms = c(2,3,4))
    p3_both_location = getwald(ugee3_result, terms = c(2,3,5))
    p3_joint = getwald(ugee3_result, terms = 2:5)
  }
  
  
  
  temp = list(
    time = list(
      simmr = time_simmr,
      ugee1 = time_ugee1,
      ugee3 = time_ugee3),
    simmr = list(p_dempster = simmr_result$perm.p["Dempster"],
                 p_pc = simmr_result$perm.p["PC.Pillai"]),
    ugee1 = list(w1_scale = w1_scale,
                 w1_location = w1_location,
                 w1_joint = w1_joint,
                 theta1 = I(ugee1_result$theta),
                 sigma_theta1 = I(ugee1_result$sigma_theta),
                 Sigma_theta1 = I(ugee1_result$Sigma_theta)),
    ugee3 = list(p3_second = p3_second,
                 p3_both = p3_both,
                 p3_scale = p3_scale,
                 p3_location = p3_location,
                 p3_second_scale = p3_second_scale,
                 p3_second_location = p3_second_location,
                 p3_both_scale = p3_both_scale,
                 p3_both_location = p3_both_location,
                 p3_joint = p3_joint,
                 theta3 = I(ugee3_result$theta),
                 sigma_theta3 = I(ugee3_result$sigma_theta),
                 Sigma_theta3 = I(ugee3_result$Sigma_theta)))
  
  saveRDS(temp, paste0(resultfile,"/simResults_", sim, ".rds"))
  return(temp)
}
