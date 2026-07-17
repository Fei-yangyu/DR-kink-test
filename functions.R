# ==============================================================================
# Double Robust Score Test for Treatment Effect Kink / Threshold
# 文件 1：函数文件 (00_score_test_functions.R)
# ==============================================================================
library(stats)

reg <- function(X, y) {
  qr_X <- qr(X)
  as.matrix(qr.coef(qr_X, y))
}

# 辅助函数：Logistic
expit <- function(x) 1 / (1 + exp(-x))

# ==============================================================================
# 1. 数据生成函数 (DGP)
# ==============================================================================
generate_data <- function(n, tau, delta_true, scenario, randomized, noise_level = "low") {
  
  expit <- function(x) 1 / (1 + exp(-x))
  if (x_dist == "uniform") {
    X <- runif(n, -1, 1)
  } else if (x_dist == "normal") {
    X <- rnorm(n, mean = 0, sd = 1)
  } else {
    stop("Unknown x_dist. Must be 'uniform' or 'normal'.")
  }
  W1 <- rbinom(n, 1, 0.5)
  W2 <- runif(n, -1, 1)
  
  if (randomized) {
    A <- rbinom(n, 1, 0.5)
  } else {
    linp <- -0.2 + 0.5 * X + 0.5 * W1
    pi_true <- expit(linp)
    A <- rbinom(n, 1, pi_true)
  }
  
  mu_lin <- 1 + 1 * X + 0.5 * W1 - 0.5 * W2
  if (scenario == "linear") {
    mu_true <- mu_lin
  } else if (scenario == "quadratic") {
    mu_true <- mu_lin + 1.5 * (W1^2) - 1.0 * (W2^2)
  } else if (scenario == "nonlinear") {
    mu_true <- 1 + 1 * X + 1.5 * sin(W1 - W2)
  } else stop("Unknown scenario.")
  
  kink_term <- tau * A * (X - delta_true) * as.numeric(X >= delta_true)
  
  
  if (noise_level == "low") {
    eps <- rnorm(n, mean = 0, sd = 0.5)   # 方差 0.25 (基准)
  } else if (noise_level == "medium") {
    eps <- rnorm(n, mean = 0, sd = 1.0)   # 方差 1.0 (中等噪音)
  } else if (noise_level == "high") {
    eps <- rnorm(n, mean = 0, sd = 2.0)   # 方差 4.0 (高噪音地狱模式)
  } else stop("Unknown noise_level.")
  
  Y <- mu_true + kink_term + eps
  return(data.frame(Y = Y, X = X, W1 = W1, W2 = W2, A = A))
}
# ==============================================================================
# 2. 你的核心方法：双稳健检验 (Double Robust Score Test)
# ==============================================================================
run_dr_test <- function(df, Bboot = 1000, trim_prob = 0.05) {
  n <- nrow(df)
  Y <- df$Y; X <- df$X; A <- df$A
  
  w_cols <- grep("^W", names(df), value = TRUE)
  fmla_y <- as.formula(paste("Y ~ X +", paste(w_cols, collapse = " + ")))
  
  fit_y <- lm(fmla_y, data = df)
  resid_y <- residuals(fit_y)
  
  if (var(A) > 0 && abs(mean(A) - 0.5) > 0.05) {
    fmla_a <- as.formula(paste("A ~ X +", paste(w_cols, collapse = " + ")))
    fit_p <- glm(fmla_a, family = binomial, data = df)
    pi_hat <- fitted(fit_p)
    psi3_mat <- model.matrix(fit_p) * (A - pi_hat)
  } else {
    pi_hat <- rep(0.5, n)
    psi3_mat <- matrix(0, nrow = n, ncol = 0)
  }
  
  X_y <- model.matrix(fit_y)
  S <- cbind(X_y * resid_y, psi3_mat)
  qr_S <- qr(S)
  
  # 提取网格点 (trim_prob=0.05 保证能搜到 0.8)
  grid <- unique(quantile(X, probs = seq(trim_prob, 1 - trim_prob, length.out = 100)))
  n_grid <- length(grid)
  
  eff_score_mat <- matrix(0, n, n_grid)
  sigma_sq_vec <- numeric(n_grid)
  T_stats <- numeric(n_grid)
  
  for(j in 1:n_grid) {
    d <- grid[j]
    K_raw <- A * (X - d) * as.numeric(X >= d)
    psi_raw <- K_raw * (A - pi_hat) * resid_y
    
    if (ncol(S) < n) psi_eff <- qr.resid(qr_S, psi_raw) else psi_eff <- psi_raw
    
    eff_score_mat[, j] <- psi_eff
    sigma_sq <- mean(psi_eff^2)
    sigma_sq_vec[j] <- sigma_sq
    if (sigma_sq > 1e-10) T_stats[j] <- (sum(psi_eff)^2) / (n * sigma_sq)
  }
  
  max_stat <- max(T_stats, na.rm = TRUE)
  delta_hat <- grid[which.max(T_stats)]
  
  u_mat <- matrix(rnorm(n * Bboot), n, Bboot)
  scaled_scores <- sweep(eff_score_mat, 2, sqrt(n * sigma_sq_vec), "/")
  scaled_scores[!is.finite(scaled_scores)] <- 0
  
  W_boot_scores <- (t(u_mat) %*% scaled_scores)^2
  sup_T_boot <- apply(W_boot_scores, 1, max)
  
  crit_val <- quantile(sup_T_boot, probs = 0.95)
  p_val <- mean(sup_T_boot > max_stat)
  
  return(list(stat = max_stat, p_val = p_val, delta_hat = delta_hat,crit_val = crit_val))
}

# ==============================================================================
# 3. Hansen (2017) OLS Sup-Wald 检验 (完美还原 Hansen 的极速矩阵 Bootstrap)
# ==============================================================================
run_hansen_test <- function(df, Bboot = 1000, trim_prob = 0.05) {
  n <- nrow(df)
  Y <- df$Y; X <- df$X; A <- df$A
  
  # 原假设模型 x0
  w_cols <- grep("^W", names(df), value = TRUE)
  fmla_null <- as.formula(paste("Y ~ X + A +", paste(w_cols, collapse = " + ")))
  x0 <- model.matrix(fmla_null, data = df)
  
  # 原假设残差
  e0 <- Y - x0 %*% reg(x0, Y)
  sse0 <- sum(e0^2)
  
  # 网格点
  grid <- unique(quantile(X, probs = seq(trim_prob, 1 - trim_prob, length.out = 100)))
  n_grid <- length(grid)
  
  sse <- numeric(n_grid)
  K_mat <- matrix(0, n, n_grid)
  
  # 计算观测样本下的 sse
  for (j in 1:n_grid) {
    d <- grid[j]
    K <- A * (X - d) * as.numeric(X >= d)
    K_mat[, j] <- K
    x1 <- cbind(x0, K)
    e1 <- Y - x1 %*% reg(x1, Y)
    sse[j] <- sum(e1^2)
  }
  
  ssemin <- min(sse, na.rm = TRUE)
  wt <- n * (sse0 - ssemin) / ssemin   # 观测到的统计量
  delta_hat <- grid[which.min(sse)]
  
  # ==========================================================
  # Hansen  Bootstrap 
  # ==========================================================
  waldb <- matrix(0, n_grid, Bboot)
  u <- matrix(rnorm(n * Bboot), n, Bboot)
  eb <- matrix(e0, n, Bboot) * u  # eb 是 n x Bboot 的矩阵
  
  # 原假设 Bootstrap 的残差平方和
  eb0 <- eb - x0 %*% reg(x0, eb)
  bsse0 <- colSums(eb0^2)
  
  # 备择假设 Bootstrap 的残差平方和
  for (j in 1:n_grid) {
    x1 <- cbind(x0, K_mat[, j])
    eb_alt <- eb - x1 %*% reg(x1, eb)
    bsse <- colSums(eb_alt^2)
    waldb[j, ] <- n * (bsse0 - bsse) / bsse
  }
  
  wb <- apply(waldb, 2, max)
  p_val <- mean(wb > wt)
  
  return(list(stat = wt, p_val = p_val, delta_hat = delta_hat))
}