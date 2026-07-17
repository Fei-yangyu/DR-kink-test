# ==============================================================================
# Real medical data analysis: PBC and ACTG 175
# Kink test, baseline tables, model estimation, visualization, and prediction check
# ==============================================================================

library(survival)
library(speff2trial)
library(dplyr)
library(ggplot2)
library(tableone)

source("functions.R")

# ==============================================================================
# Global settings
# ==============================================================================
BBOOT <- 1000
TRIM_PROB <- 0.05

# ==============================================================================
# Helper functions
# ==============================================================================

fmt_num <- function(x, digits = 4) {
  sprintf(paste0("%.", digits, "f"), x)
}

fmt_p <- function(x, digits = 4) {
  ifelse(x < 0.0001, "<0.0001", sprintf(paste0("%.", digits, "f"), x))
}

add_term <- function(beta, label, digits = 4) {
  if (is.na(beta)) return("")
  sign <- ifelse(beta >= 0, " + ", " - ")
  paste0(sign, fmt_num(abs(beta), digits), label)
}

print_test_result <- function(res, delta_hat, method_name, unit_name = "years") {
  cat("\n---", method_name, "test results ---\n")
  cat(sprintf("Estimated kink location : %.2f %s\n", delta_hat, unit_name))
  cat(sprintf("Test statistic          : %.4f\n", res$stat))
  
  if (!is.null(res$crit_val)) {
    cat(sprintf("95%% critical value      : %.4f\n", res$crit_val))
  }
  
  cat(sprintf("P-value                 : %.4f\n\n", res$p_val))
}

fit_final_model <- function(df, delta_hat) {
  df_model <- df %>%
    mutate(Kink = A * pmax(X - delta_hat, 0))
  
  fit <- lm(Y ~ X + Kink + W1 + W2 + W3 + W4, data = df_model)
  
  list(
    data = df_model,
    fit = fit
  )
}

print_complete_model <- function(fit, delta_hat, dataset_name, method_name,
                                 x_label, y_label, w_labels,
                                 coef_file = NULL,
                                 equation_file = NULL) {
  
  cat("\n====================================================\n")
  cat(dataset_name, "--", method_name, "\n")
  cat("Estimated kink location delta_hat =", fmt_num(delta_hat, 2), "\n")
  cat("====================================================\n")
  
  coef_mat <- coef(summary(fit))
  coef_df <- data.frame(
    Term = rownames(coef_mat),
    Estimate = coef_mat[, 1],
    Std_Error = coef_mat[, 2],
    t_value = coef_mat[, 3],
    P_value = coef_mat[, 4],
    row.names = NULL
  )
  
  cat("\n--- Full coefficient table ---\n")
  print(coef_df, row.names = FALSE, digits = 4)
  
  b <- coef(fit)
  
  kink_label <- paste0("A(", x_label, "-", fmt_num(delta_hat, 2), ")_{+}")
  
  equation <- paste0(
    "\\widehat{", y_label, "} = ",
    fmt_num(b["(Intercept)"]),
    add_term(b["X"], x_label),
    add_term(b["Kink"], kink_label),
    add_term(b["W1"], w_labels["W1"]),
    add_term(b["W2"], w_labels["W2"]),
    add_term(b["W3"], w_labels["W3"]),
    add_term(b["W4"], w_labels["W4"])
  )
  
  cat("\n--- Complete estimated model ---\n")
  cat(equation, "\n\n")
  
  if (!is.null(coef_file)) {
    write.csv(coef_df, coef_file, row.names = FALSE)
  }
  
  if (!is.null(equation_file)) {
    writeLines(
      c("\\begin{equation*}", equation, "\\end{equation*}"),
      equation_file
    )
  }
  
  invisible(list(coef_table = coef_df, equation = equation))
}

make_prediction_data <- function(df, fit, delta_hat, group0_label, group1_label) {
  
  x_seq <- seq(min(df$X), max(df$X), length.out = 200)
  
  w_means <- colMeans(df[, c("W1", "W2", "W3", "W4")])
  
  pred_A0 <- data.frame(
    X = x_seq,
    A = 0,
    W1 = unname(w_means["W1"]),
    W2 = unname(w_means["W2"]),
    W3 = unname(w_means["W3"]),
    W4 = unname(w_means["W4"])
  )
  pred_A0$Kink <- pred_A0$A * pmax(pred_A0$X - delta_hat, 0)
  pred_A0$fit <- predict(fit, newdata = pred_A0)
  pred_A0$Group <- group0_label
  
  pred_A1 <- data.frame(
    X = x_seq,
    A = 1,
    W1 = unname(w_means["W1"]),
    W2 = unname(w_means["W2"]),
    W3 = unname(w_means["W3"]),
    W4 = unname(w_means["W4"])
  )
  pred_A1$Kink <- pred_A1$A * pmax(pred_A1$X - delta_hat, 0)
  pred_A1$fit <- predict(fit, newdata = pred_A1)
  pred_A1$Group <- group1_label
  
  red_point <- data.frame(
    X = delta_hat,
    A = 1,
    W1 = unname(w_means["W1"]),
    W2 = unname(w_means["W2"]),
    W3 = unname(w_means["W3"]),
    W4 = unname(w_means["W4"])
  )
  red_point$Kink <- red_point$A * pmax(red_point$X - delta_hat, 0)
  red_point$fit <- predict(fit, newdata = red_point)
  
  list(
    pred_all = rbind(pred_A0, pred_A1),
    red_point = red_point
  )
}

plot_kink_result <- function(df, fit, delta_hat,
                             group0_label, group1_label,
                             xlab, ylab, file_name) {
  
  pred_list <- make_prediction_data(
    df = df,
    fit = fit,
    delta_hat = delta_hat,
    group0_label = group0_label,
    group1_label = group1_label
  )
  
  df_plot <- df %>%
    mutate(Group = ifelse(A == 1, group1_label, group0_label))
  
  color_values <- setNames(
    c("#457B9D", "#E63946"),
    c(group0_label, group1_label)
  )
  
  p <- ggplot() +
    geom_point(
      data = df_plot,
      aes(x = X, y = Y, color = Group),
      shape = 1,
      size = 2.5,
      alpha = 0.6
    ) +
    geom_line(
      data = pred_list$pred_all,
      aes(x = X, y = fit, color = Group),
      linewidth = 1.5
    ) +
    geom_vline(
      xintercept = delta_hat,
      color = "gray50",
      linetype = "dotted",
      linewidth = 0.8
    ) +
    geom_point(
      data = pred_list$red_point,
      aes(x = X, y = fit),
      color = "red",
      fill = "red",
      shape = 22,
      size = 4
    ) +
    scale_color_manual(
      values = color_values,
      breaks = c(group0_label, group1_label),
      labels = c(group0_label, group1_label)
    ) +
    labs(x = xlab, y = ylab) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      text = element_text(size = 12),
      title = element_text(face = "bold")
    )
  
  print(p)
  ggsave(file_name, plot = p, width = 8, height = 6)
  
  invisible(p)
}
# ==============================================================================
# PART 1: PBC data analysis
# ==============================================================================

cat("\n#########################################################\n")
cat("### PART 1: PBC dataset (D-penicillamine vs Placebo) ###\n")
cat("#########################################################\n")

set.seed(2026)

data(pbcseq, package = "survival")

df_base <- pbcseq %>%
  group_by(id) %>%
  arrange(day) %>%
  slice(1) %>%
  ungroup() %>%
  select(id, trt, age, sex, edema, bili_base = bili, albumin_base = albumin) %>%
  filter(!is.na(trt))

df_out <- pbcseq %>%
  filter(day > 180) %>%
  group_by(id) %>%
  arrange(day) %>%
  slice(1) %>%
  ungroup() %>%
  select(id, bili_followup = bili)

df_pbc_raw <- inner_join(df_base, df_out, by = "id")

df_pbc <- df_pbc_raw %>%
  mutate(
    Y = log(bili_followup),
    A = ifelse(trt == 1, 1, 0),
    X = age,
    W1 = ifelse(sex == "f", 1, 0),
    W2 = log(bili_base),
    W3 = albumin_base,
    W4 = edema
  ) %>%
  select(Y, A, X, W1, W2, W3, W4) %>%
  na.omit()

cat("PBC analytic sample size:", nrow(df_pbc), "\n\n")

# ------------------------------------------------------------------------------
# A. PBC baseline characteristics table
# ------------------------------------------------------------------------------

cat("============ PBC baseline characteristics table ============\n")

df_pbc_tab <- df_pbc_raw %>%
  mutate(
    A = factor(
      ifelse(trt == 1, "D-penicillamine (A=1)", "Placebo (A=0)"),
      levels = c("Placebo (A=0)", "D-penicillamine (A=1)")
    ),
    Sex = ifelse(sex == "f", "Female", "Male"),
    Edema_status = case_when(
      edema == 0 ~ "No edema",
      edema == 0.5 ~ "Untreated or successfully treated",
      edema == 1 ~ "Edema despite diuretic therapy"
    )
  ) %>%
  na.omit()

myVars_pbc <- c("age", "Sex", "bili_base", "albumin_base", "Edema_status", "bili_followup")
catVars_pbc <- c("Sex", "Edema_status")

tab_pbc <- CreateTableOne(
  vars = myVars_pbc,
  strata = "A",
  data = df_pbc_tab,
  factorVars = catVars_pbc
)

print(
  tab_pbc,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  formatOptions = list(digits = 2)
)

# ------------------------------------------------------------------------------
# B. PBC doubly robust test
# ------------------------------------------------------------------------------

res_pbc <- run_dr_test(df_pbc, Bboot = BBOOT, trim_prob = TRIM_PROB)
delta_pbc <- res_pbc$delta_hat

print_test_result(
  res = res_pbc,
  delta_hat = delta_pbc,
  method_name = "Doubly robust score test (DRT)",
  unit_name = "years"
)

pbc_dr <- fit_final_model(df_pbc, delta_pbc)

pbc_dr_out <- print_complete_model(
  fit = pbc_dr$fit,
  delta_hat = delta_pbc,
  dataset_name = "PBC dataset",
  method_name = "Doubly robust score test (DRT)",
  x_label = "\\mathrm{Age}",
  y_label = "Y",
  w_labels = c(
    W1 = "\\mathrm{Female}",
    W2 = "\\log(\\mathrm{Bili}_{0})",
    W3 = "\\mathrm{Albumin}_{0}",
    W4 = "\\mathrm{Edema}"
  ),
  coef_file = "PBC_DRT_full_coefficients.csv",
)

# ------------------------------------------------------------------------------
# C. PBC least-squares test (LST) comparison
# ------------------------------------------------------------------------------

set.seed(2026)

res_pbc_lst <- run_hansen_test(df_pbc, Bboot = BBOOT, trim_prob = TRIM_PROB)
delta_pbc_lst <- res_pbc_lst$delta_hat

print_test_result(
  res = res_pbc_lst,
  delta_hat = delta_pbc_lst,
  method_name = "Least-squares test (LST, Hansen 2017)",
  unit_name = "years"
)

pbc_lst <- fit_final_model(df_pbc, delta_pbc_lst)

pbc_lst_out <- print_complete_model(
  fit = pbc_lst$fit,
  delta_hat = delta_pbc_lst,
  dataset_name = "PBC dataset",
  method_name = "Least-squares test (LST)",
  x_label = "\\mathrm{Age}",
  y_label = "Y",
  w_labels = c(
    W1 = "\\mathrm{Female}",
    W2 = "\\log(\\mathrm{Bili}_{0})",
    W3 = "\\mathrm{Albumin}_{0}",
    W4 = "\\mathrm{Edema}"
  ),
  coef_file = "PBC_LST_full_coefficients.csv",
)

# ------------------------------------------------------------------------------
# D. PBC visualization based on DRT result
# ------------------------------------------------------------------------------

plot_kink_result(
  df = df_pbc,
  fit = pbc_dr$fit,
  delta_hat = delta_pbc,
  group0_label = "Placebo (A=0)",
  group1_label = "D-penicillamine (A=1)",
  xlab = "Age",
  ylab = "Log(Serum Bilirubin)",
  file_name = "Empirical_PBC_Kink.pdf"
)

# ------------------------------------------------------------------------------
# E. PBC out-of-sample prediction check
# ------------------------------------------------------------------------------

cat("\n====================================================\n")
cat("PBC out-of-sample prediction comparison\n")
cat("====================================================\n")

n_splits <- 500
mspe_linear <- numeric(n_splits)
mspe_kink <- numeric(n_splits)

delta_hat_cv <- 39.04

set.seed(888)

cat("\nStart 500 repeated 80/20 random splits...\n")

for (i in 1:n_splits) {
  
  train_idx <- sample(1:nrow(df_pbc), size = floor(0.8 * nrow(df_pbc)))
  train_data <- df_pbc[train_idx, ]
  test_data <- df_pbc[-train_idx, ]
  
  fit_linear <- lm(Y ~ X + A + W1 + W2 + W3 + W4, data = train_data)
  
  train_data_kink <- train_data %>%
    mutate(Kink = A * pmax(X - delta_hat_cv, 0))
  
  test_data_kink <- test_data %>%
    mutate(Kink = A * pmax(X - delta_hat_cv, 0))
  
  fit_kink <- lm(Y ~ X + Kink + W1 + W2 + W3 + W4, data = train_data_kink)
  
  pred_linear <- predict(fit_linear, newdata = test_data)
  pred_kink <- predict(fit_kink, newdata = test_data_kink)
  
  mspe_linear[i] <- mean((test_data$Y - pred_linear)^2)
  mspe_kink[i] <- mean((test_data$Y - pred_kink)^2)
}

mean_mspe_linear <- mean(mspe_linear)
mean_mspe_kink <- mean(mspe_kink)
error_reduction <- (mean_mspe_linear - mean_mspe_kink) / mean_mspe_linear * 100

cat(sprintf("Linear model MSPE : %.4f\n", mean_mspe_linear))
cat(sprintf("Kink model MSPE   : %.4f\n", mean_mspe_kink))
cat(sprintf("MSPE reduction    : %.2f%%\n", error_reduction))
cat("====================================================\n")

# ==============================================================================
# PART 2: ACTG 175 data analysis
# ==============================================================================

cat("\n#########################################################\n")
cat("### PART 2: ACTG175 (ZDV+ddI vs ZDV+zal) Head-to-Head ###\n")
cat("#########################################################\n")

set.seed(2222)

data(ACTG175, package = "speff2trial")

df_actg <- ACTG175 %>%
  filter(arms %in% c(1, 2)) %>%
  mutate(
    Y = cd420,
    A = ifelse(arms == 2, 1, 0),
    X = age,
    W1 = cd40,
    W2 = wtkg,
    W3 = symptom,
    W4 = gender
  ) %>%
  select(Y, A, X, W1, W2, W3, W4) %>%
  na.omit()

cat("ACTG 175 analytic sample size:", nrow(df_actg), "\n\n")

# ------------------------------------------------------------------------------
# A. ACTG baseline characteristics table
# ------------------------------------------------------------------------------

cat("============ ACTG 175 baseline characteristics table ============\n")

df_actg_tab <- df_actg %>%
  mutate(
    Treatment = factor(
      ifelse(A == 1, "ZDV + zal (A=1)", "ZDV + ddI (A=0)"),
      levels = c("ZDV + ddI (A=0)", "ZDV + zal (A=1)")
    ),
    Gender = ifelse(W4 == 1, "Male", "Female"),
    Symptom = ifelse(W3 == 1, "Symptomatic", "Asymptomatic")
  )

myVars_actg <- c("X", "Gender", "W1", "W2", "W3", "W4", "Symptom", "Y")
catVars_actg <- c("Gender", "Symptom")

tab_actg <- CreateTableOne(
  vars = myVars_actg,
  strata = "Treatment",
  data = df_actg_tab,
  factorVars = catVars_actg
)

print(
  tab_actg,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  formatOptions = list(digits = 2)
)

# ------------------------------------------------------------------------------
# B. ACTG doubly robust test
# ------------------------------------------------------------------------------

res_actg <- run_dr_test(df_actg, Bboot = BBOOT, trim_prob = TRIM_PROB)
delta_actg <- res_actg$delta_hat

print_test_result(
  res = res_actg,
  delta_hat = delta_actg,
  method_name = "Doubly robust score test (DRT)",
  unit_name = "years"
)

actg_dr <- fit_final_model(df_actg, delta_actg)

actg_dr_out <- print_complete_model(
  fit = actg_dr$fit,
  delta_hat = delta_actg,
  dataset_name = "ACTG 175 dataset",
  method_name = "Doubly robust score test (DRT)",
  x_label = "\\mathrm{Age}",
  y_label = "Y",
  w_labels = c(
    W1 = "\\mathrm{CD4}_{0}",
    W2 = "\\mathrm{Weight}",
    W3 = "\\mathrm{Symptom}",
    W4 = "\\mathrm{Male}"
  ),
  coef_file = "ACTG_DRT_full_coefficients.csv",
)

# ------------------------------------------------------------------------------
# C. ACTG least-squares test (LST) comparison
# ------------------------------------------------------------------------------

set.seed(2026)

res_actg_lst <- run_hansen_test(df_actg, Bboot = BBOOT, trim_prob = TRIM_PROB)
delta_actg_lst <- res_actg_lst$delta_hat

print_test_result(
  res = res_actg_lst,
  delta_hat = delta_actg_lst,
  method_name = "Least-squares test (LST, Hansen 2017)",
  unit_name = "years"
)

actg_lst <- fit_final_model(df_actg, delta_actg_lst)

actg_lst_out <- print_complete_model(
  fit = actg_lst$fit,
  delta_hat = delta_actg_lst,
  dataset_name = "ACTG 175 dataset",
  method_name = "Least-squares test (LST)",
  x_label = "\\mathrm{Age}",
  y_label = "Y",
  w_labels = c(
    W1 = "\\mathrm{CD4}_{0}",
    W2 = "\\mathrm{Weight}",
    W3 = "\\mathrm{Symptom}",
    W4 = "\\mathrm{Male}"
  ),
  coef_file = "ACTG_LST_full_coefficients.csv",
)

# ------------------------------------------------------------------------------
# D. ACTG visualization based on DRT result
# ------------------------------------------------------------------------------

plot_kink_result(
  df = df_actg,
  fit = actg_dr$fit,
  delta_hat = delta_actg,
  group0_label = "ZDV + ddI (A=0)",
  group1_label = "ZDV + zal (A=1)",
  xlab = "Patient Age (years)",
  ylab = "CD4 Count at 20 Weeks",
  file_name = "Empirical_ACTG_Combo_Kink.pdf"
)

cat("\nAll analyses are complete.\n")