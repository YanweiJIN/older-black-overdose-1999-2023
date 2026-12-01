# ============================================================================
# 03  Joinpoint analysis — Older non-Hispanic Black, national, age-adjusted
#
# 输入: data/processed/cdc_age_adjusted_1999_2023.csv   (由 01_01_process_cdc.ipynb 生成)
# 输出: results/National_Joinpoint_OlderBlack_with_CI.csv
#       results/Fig_Joinpoint_AllDrug_National.png
#
# 工作目录 = 项目根目录（用 older_black_od.Rproj 打开即是）。
#
# 2026-08-07 修复: 原脚本直接使用 data_jp 但从未定义它，必须靠运行前 R 环境里
# 已有的对象才能跑。现在改为脚本内自行读取并筛选，且图形改为 ggsave 落盘。
# 筛选条件已核对: 该口径可精确复现原 results/National_Joinpoint_OlderBlack_with_CI.csv
# （All Drug: 断点 2014.1, APC 11.91 / 22.75）。
# ============================================================================

library(tidyverse)
library(tidyr)
library(segmented)
library(strucchange)

# ============================================
# 0. 读取数据
# ============================================
data_jp <- read.csv("data/processed/cdc_age_adjusted_1999_2023.csv") %>%
  filter(
    Demo   == "Older non-Hispanic Black",
    Region == "US Total",
    State  == "US Total"
  )

stopifnot(nrow(data_jp) > 0, "Age.Adjusted.Rate" %in% names(data_jp))
message("data_jp: ", nrow(data_jp), " 行, ",
        n_distinct(data_jp$Drug), " 种药物, ",
        min(data_jp$Year), "-", max(data_jp$Year))

# ============================================
# 1. 辅助计算函数 (APC & 95% CI)
# ============================================
calculate_apc_with_ci <- function(est, se) {
  apc <- (exp(est) - 1) * 100
  lower <- (exp(est - 1.96 * se) - 1) * 100
  upper <- (exp(est + 1.96 * se) - 1) * 100
  sprintf("%.2f (%.2f, %.2f)", apc, lower, upper)
}

# ============================================
# 2. 核心 Joinpoint 拟合函数
# ============================================
fit_joinpoint_final <- function(df) {
  bp_val <- "NA"
  p_val <- NA
  apc_segments <- c("NA", "NA")

  # 使用 Age.Adjusted.Rate 进行建模，+1 保持对数稳定性
  # 确保剔除缺失值或零值（Age Adjusted Rate 有时会出现此情况）
  df_clean <- df %>% filter(!is.na(Age.Adjusted.Rate) & Age.Adjusted.Rate > 0)

  if(nrow(df_clean) < 10) return(NULL) # 数据点太少则跳过

  lm_model <- lm(log(Age.Adjusted.Rate + 1) ~ Year, data = df_clean)

  # 引导算法从 2015 年附近寻找转折点
  seg_model <- try(segmented(lm_model, seg.Z = ~Year, psi = 2015), silent = TRUE)

  if (!inherits(seg_model, "try-error") && !is.null(seg_model)) {
    try({
      bp_val <- as.character(round(summary(seg_model)$psi[1, "Est."], 1))
    }, silent = TRUE)

    try({
      slope_info <- slope(seg_model)$Year
      if (nrow(slope_info) >= 2) {
        apc_segments[1] <- calculate_apc_with_ci(slope_info[1, 1], slope_info[1, 2])
        apc_segments[2] <- calculate_apc_with_ci(slope_info[2, 1], slope_info[2, 2])
      }
    }, silent = TRUE)

    p_val <- tryCatch(davies.test(lm_model, seg.Z = ~Year)$p.value, error = function(e) NA)
  }

  # Fallback when segmented() cannot fit (e.g. Fentanyl, where 2007-2013 are suppressed so the
  # series is 2006 + 2014-2023 and the breakpoint sits at the edge of the gap). Search the
  # breakpoint over the observed years (grid search, least squares) and fit a piecewise
  # log-linear model with the breakpoint fixed there.
  if (bp_val == "NA" || any(apc_segments == "NA")) {
    yrs <- sort(unique(df_clean$Year))
    cand <- yrs[2:(length(yrs) - 2)]
    rss <- sapply(cand, function(b) deviance(lm(log(Age.Adjusted.Rate + 1) ~ Year + I(pmax(Year - b, 0)), data = df_clean)))
    b <- cand[which.min(rss)]
    pw <- lm(log(Age.Adjusted.Rate + 1) ~ Year + I(pmax(Year - b, 0)), data = df_clean)
    cf <- coef(pw); vc <- vcov(pw)
    bp_val <- as.character(b)
    apc_segments[1] <- calculate_apc_with_ci(cf[2], sqrt(vc[2, 2]))
    apc_segments[2] <- calculate_apc_with_ci(cf[2] + cf[3], sqrt(vc[2, 2] + vc[3, 3] + 2 * vc[2, 3]))
    if (is.na(p_val)) p_val <- tryCatch(davies.test(lm_model, seg.Z = ~Year)$p.value, error = function(e) NA)
  }

  tibble(
    Drug = unique(df$Drug),
    Breakpoint = bp_val,
    APC_Before = apc_segments[1],
    APC_After = apc_segments[2],
    p_value = p_val
  )
}

# ============================================
# 3. 批量执行分析
# ============================================
final_table_A2 <- data_jp %>%
  group_split(Drug) %>%
  map_df(~ fit_joinpoint_final(.x)) %>%
  mutate(Significance = case_when(
    p_value < 0.001 ~ "***",
    p_value < 0.01  ~ "**",
    p_value < 0.05  ~ "*",
    TRUE ~ "ns"
  )) %>%
  dplyr::select(Drug, Breakpoint, Significance, APC_Before, APC_After, p_value)

dir.create("results", showWarnings = FALSE)
write.csv(final_table_A2, "results/National_Joinpoint_OlderBlack_with_CI.csv", row.names = FALSE)
print(final_table_A2)

# ============================================
# 4. 示意图绘制 (呈现指数增长弧度)
# ============================================
plot_drug_trend <- function(df, res_row) {
  bp <- as.numeric(res_row$Breakpoint)

  # 用与表格一致的 psi=2015 引导，避免图表两套数字对不上
  lm_m  <- lm(log(Age.Adjusted.Rate + 1) ~ Year, data = df)
  seg_m <- segmented(lm_m, seg.Z = ~Year, psi = 2015)

  # 生成平滑预测曲线 (反向变换回原始尺度以展示弧度)
  year_grid <- data.frame(Year = seq(min(df$Year), max(df$Year), length.out = 200))
  year_grid$fit_rate <- exp(predict(seg_m, newdata = year_grid)) - 1

  ggplot(df, aes(x = Year, y = Age.Adjusted.Rate)) +
    geom_point(color = "#2c3e50", size = 2, alpha = 0.6) +
    geom_line(data = year_grid, aes(y = fit_rate), color = "#e74c3c", linewidth = 1.2) +
    geom_vline(xintercept = bp, linetype = "dashed", color = "#7f8c8d") +
    annotate("text", x = bp, y = max(df$Age.Adjusted.Rate, na.rm = TRUE),
             label = paste("Breakpoint:", bp), angle = 90, vjust = -0.5, fontface = "bold") +
    theme_classic(base_size = 14) +
    labs(title = paste("National Age-Adjusted Trend:", res_row$Drug),
         subtitle = paste("APC 1 (Before):", res_row$APC_Before,
                          " | APC 2 (After):", res_row$APC_After),
         y = "Age-Adjusted Rate per 100,000", x = "Year")
}

all_drug_data <- data_jp %>% filter(Drug == "All Drug")
all_drug_res  <- final_table_A2 %>% filter(Drug == "All Drug")

p_all_drug <- plot_drug_trend(all_drug_data, all_drug_res)
ggsave("results/Fig_Joinpoint_AllDrug_National.png", p_all_drug,
       width = 10, height = 7, dpi = 300)
print(p_all_drug)
