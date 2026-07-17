

library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)

result_dir <- "score_results_final"
file_list <- list.files(path = result_dir, pattern = "^sim_results_task.*\\.csv$", full.names = TRUE)

if (length(file_list) == 0) stop("未找到 CSV 文件，请检查文件夹路径！")
raw_df <- do.call(rbind, lapply(file_list, read_csv, show_col_types = FALSE))

# 1. 数据映射与格式化
df <- raw_df %>%
  mutate(
    Propensity = ifelse(randomized == TRUE, "PI", "PII"),
    Outcome = case_when(
      scenario == "linear"    ~ "BI",
      scenario == "quadratic" ~ "BII",
      scenario == "nonlinear" ~ "BIII"
    ),
    # 统一 noise_level
    noise_level = case_when(
      noise_level %in% c("low", "0.5") ~ "0.5",
      noise_level %in% c("medium", "1", "1.0") ~ "1.0",
      TRUE ~ as.character(noise_level)
    )
  ) %>%
  mutate(
    Propensity = factor(Propensity, levels = c("PI", "PII")),
    Outcome = factor(Outcome, levels = c("BI", "BII", "BIII")),
    noise_level = factor(noise_level, levels = c("0.5", "1.0")),
    # 构建 6 列单行标签
    Model_Combo = factor(
      paste(Propensity, Outcome, sep = "-"),
      levels = c("PI-BI", "PI-BII", "PI-BIII", "PII-BI", "PII-BII", "PII-BIII")
    )
  ) %>%
  # 【关键改动】：为了图表简洁，只保留正数的 tau 进行分析
  filter(tau >= 0)

out_dir_main <- "plots_main_text"
if (!dir.exists(out_dir_main)) dir.create(out_dir_main)

# 提取参数列表进行循环出图
n_list <- c(300, 500)
noise_list <- c("0.5", "1.0")
dist_list <- unique(df$x_dist)

cat("数据清洗完毕，开始生成高度压缩的矢量图表...\n")

# ==============================================================================
# 循环生成：Power 图 和 Misclass 图
# (分类依据：n, noise_level, x_dist)
# (图表面板：行 = delta_true, 列 = Model_Combo)
# ==============================================================================
for (curr_n in n_list) {
  for (curr_noise in noise_list) {
    for (curr_dist in dist_list) {
      
      # 提取当前组合的子集
      sub_df <- df %>% filter(n == curr_n, noise_level == curr_noise, x_dist == curr_dist)
      if(nrow(sub_df) == 0) next
      
      # 动态文件名后缀
      file_suffix <- sprintf("n%d_sigma%s_%s", curr_n, gsub("\\.", "", curr_noise), curr_dist)
      
      legend_title <- ifelse(curr_noise == "0.5", "(a)", "(b)")
      
      # --------------------------------------------------------------------------
      # 图 1：Power 曲线 (包含 tau = 0~1.6)
      # --------------------------------------------------------------------------
      power_df <- sub_df %>%
        group_by(delta_true, Model_Combo, Propensity, tau) %>%
        summarise(Ours = mean(dr_reject, na.rm=TRUE), Hansen = mean(hs_reject, na.rm=TRUE), .groups="drop") %>%
        pivot_longer(cols = c(Ours, Hansen), names_to = "Method", values_to = "Power")
      power_df <- sub_df %>%
        group_by(delta_true, Model_Combo, Propensity, tau) %>%
        summarise(
          DRT = mean(dr_reject, na.rm = TRUE),
          LST = mean(hs_reject, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        pivot_longer(
          cols = c(DRT, LST),
          names_to = "Method",
          values_to = "Power"
        )
      
      p_power <- ggplot(power_df, aes(x = tau, y = Power, color = Method, shape = Method)) +
        geom_hline(yintercept = 0.05, linetype = "dashed", color = "black", linewidth = 0.5) +
        geom_line(linewidth = 0.5) +
        geom_point(size = 0.8) +
        facet_grid(paste0("\u03B4 =  ", round(delta_true, 3)) ~ Model_Combo) +
        scale_color_manual(values = c("DRT" = "#E41A1C", "LST" = "#4DAF4A")) +
        scale_x_continuous(breaks = c(0, 0.4, 0.8, 1.2, 1.6)) +
        labs(
          x = "\u03C4",
          y = "Power",
          color = legend_title,
          shape = legend_title
        ) +
        theme_bw(base_size = 14, base_family = "serif") +
        theme(
          axis.title = element_text(size = 20),
          axis.text = element_text(size = 11),
          strip.text = element_text(size = 12, face = "bold"),
          strip.background = element_rect(fill = "#f2f2f2"),
          legend.position = "bottom",
          legend.title = element_text(size = 16),
          legend.text = element_text(size = 16),
          panel.grid.minor = element_blank()
        )
      ggsave(file.path(out_dir_main, paste0("Power_", file_suffix, ".pdf")), plot=p_power, width=14, height=8,device = cairo_pdf)
    }
  }
}
cat("完美！所有图表与汇总表格已经生成。现在你可以把 plots_main_text 文件夹下载到本地了！\n")