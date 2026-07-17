#!/usr/bin/env Rscript
# ==============================================================================
# Main Simulation Script for Server Parallel Execution
# ==============================================================================

# 1. 载入核心函数
source("00_score_test_functions.R") 

# 2. 获取任务参数 (兼容服务器传参和本地测试)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  task_id <- 1   # 如果没传参数，默认跑第一个任务(用于本地测试)
} else {
  task_id <- as.numeric(args[1])
}

# 3. 读取 tasks.txt 中的参数表
param_file <- "tasks.txt"
if (!file.exists(param_file)) {
  stop("找不到 tasks.txt！请先运行 00_generate_tasks.R")
}

params <- read.table(param_file, header = FALSE, skip = task_id - 1, nrows = 1)
scenario    <- as.character(params[1, 1])
noise_level <- as.character(params[1, 2])
randomized  <- as.logical(params[1, 3])
x_dist      <- as.character(params[1, 4]) # 【新增】
chunk_id    <- as.numeric(params[1, 5])

# 4. 模拟参数设定
R_per_task    <- 100   
n_values      <- c(300, 500)   # 【改动 1】：只保留 200 和 500
tau_values    <- c(0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6) # 【改动 2】：新设定的 tau

if (x_dist == "uniform") {
  delta_values <- c(-0.3, 0, 0.3)
} else if (x_dist == "normal") {
  delta_values <- c(-0.385, 0, 0.385)
}

out_dir <- "score_results_final"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 设置随机种子，保证每个任务的随机数流完全独立
set.seed(2026 + task_id * 666)

cat(sprintf("Task %d (Chunk %d) 开始: Scenario=%s, Error=%s, Rand=%s, R=%d\n",
            task_id, chunk_id, scenario, noise_level, randomized, R_per_task))

# ==============================================================================
# 5. 开始主循环
# ==============================================================================
results_list <- list()    
counter <- 1

for (n in n_values) {
  for (tau in tau_values) {
    for (delta_true in delta_values) {
      for (r in 1:R_per_task) {
      
      # A. 生成数据 (此时 delta_true 固定为 0)
      dat <- generate_data(n, tau, delta_true, scenario, randomized, noise_level)
      
      # B. 运行你的 DR 检验
      res_dr <- run_dr_test(dat, Bboot = 1000, trim_prob = 0.05)
      
      # C. 运行 Hansen 检验
      res_hs <- run_hansen_test(dat, Bboot = 1000, trim_prob = 0.05)
      
      # D. 计算误分类率 (Misclassification)
      mc_dr <- mean(abs(as.numeric(dat$X >= res_dr$delta_hat) - as.numeric(dat$X >= delta_true)))
      mc_hs <- mean(abs(as.numeric(dat$X >= res_hs$delta_hat) - as.numeric(dat$X >= delta_true)))
      
      # E. 保存结果入 List
      results_list[[counter]] <- data.frame(
        task_id     = task_id,
        chunk_id    = chunk_id,
        n           = n,
        tau         = tau,
        delta_true  = delta_true,
        scenario    = scenario,
        noise_level = noise_level,
        randomized  = randomized,
        x_dist      = x_dist,
        iter        = r,
        
        # DR 结果
        dr_stat     = res_dr$stat,
        dr_pval     = res_dr$p_val,
        dr_reject   = as.integer(res_dr$p_val < 0.05),
        dr_delta    = res_dr$delta_hat,
        dr_misclass = mc_dr,
        
        # Hansen 结果
        hs_stat     = res_hs$stat,
        hs_pval     = res_hs$p_val,
        hs_reject   = as.integer(res_hs$p_val < 0.05),
        hs_delta    = res_hs$delta_hat,
        hs_misclass = mc_hs
      )
      
      counter <- counter + 1

      }
    }
  }
}

# ==============================================================================
# 6. 合并数据并保存
# ==============================================================================
final_df <- do.call(rbind, results_list)
outfile <- file.path(out_dir, sprintf("sim_results_task%04d.csv", task_id))
write.csv(final_df, outfile, row.names = FALSE)

cat("Done. Results saved to:", outfile, "\n")
