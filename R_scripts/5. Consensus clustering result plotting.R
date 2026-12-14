# =============================================================================
# Figure 1: 聚类方案筛选
# - Panel A: 三种特征集在 k=2-6 的 PAC 折线图（分 HER2+ 和 HER2-）
# - Panel B: ActionableGenes 的 k=3 和 k=4 共识 CDF 曲线
# - Panel C: ActionableGenes 的 k=3 和 k=4 Bootstrap ARI 及 95% CI
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(ConsensusClusterPlus)

data_dir <- "/Users/liqin/Desktop/for分型"
output_dir <- file.path(data_dir, "Consensus_ThreeTypes_AllSamples_20260630-500")
fig_dir <- file.path(data_dir, "Figures")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

# 设置您想要的顺序（这里以 HER2+ 在左为例）
desired_order <- c("HER2+", "HER2-")

# ---------- Panel A: PAC 折线图 ----------
metrics <- read.csv(file.path(output_dir, "AllK_Metrics_ThreeTypes.csv"))
metrics$Group <- factor(metrics$Group, levels = c("HER2+", "HER2-"))
metrics$DataType <- factor(metrics$DataType, levels = c("ActionableGenes", "AllGenes", "AllPathways"))

pA <- ggplot(metrics, aes(x = k, y = PAC, color = DataType, group = DataType)) +
  geom_line(size = 0.6) +                     # 曲线变细
  geom_point(size = 1.2) +                    # 点变小
  facet_wrap(~Group, nrow = 1) +
  labs(title = "A", x = "Number of clusters (k)", y = "PAC") +
  theme_minimal(base_size = 8) +             # 整体字体调小
  theme(
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    # 外框
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    # 去除网格
    panel.grid = element_blank(),
    # 刻度线朝外
    axis.ticks = element_line(color = "black", size = 0.3),
    axis.ticks.length = unit(0.12, "cm"),
    # 增加分面间距
    panel.spacing = unit(0.8, "cm")
  ) +
  scale_color_manual(values = c("ActionableGenes" = "#E41A1C", 
                                "AllGenes" = "#377EB8", 
                                "AllPathways" = "#4DAF4A"))
ggsave(file.path(fig_dir, "Figure1A_PAC.pdf"), pA, width = 3.5, height = 2.1)

# ---------- Panel B: CDF 曲线（k=3 和 k=4）----------
# 读取 ActionableGenes 的 cc_results，提取 CDF 数据
plot_cdf <- function(group, k) {
  rds_file <- file.path(output_dir, paste0(group, "_ActionableGenes"), "cc_results.rds")
  if (!file.exists(rds_file)) stop(paste("File not found:", rds_file))
  cc <- readRDS(rds_file)
  
  idx <- k - 1  # 因为列表第1个元素对应 k=2
  if (idx < 1 || idx > length(cc)) stop(paste("k=", k, "超出范围"))
  obj <- cc[[idx]]
  if (!is.list(obj) || is.null(obj$consensusMatrix)) stop("consensusMatrix missing")
  
  # 提取共识矩阵的上三角（非对角）值
  cm <- obj$consensusMatrix
  vals <- cm[upper.tri(cm)]
  
  # 计算 ECDF 在 0~1 之间均匀分位数（例如101个点）
  x_vals <- seq(0, 1, length.out = 101)
  y_vals <- sapply(x_vals, function(th) mean(vals <= th))
  
  df <- data.frame(
    x = x_vals,
    y = y_vals,
    Group = group,
    k = as.factor(k)
  )
  return(df)
}

cdf_data <- bind_rows(
  plot_cdf("HER2+", 3),
  plot_cdf("HER2+", 4),
  plot_cdf("HER2-", 3),
  plot_cdf("HER2-", 4)
)

# 绘图（同之前）
cdf_data$Group <- factor(cdf_data$Group, levels = c("HER2+", "HER2-"))
pB <- ggplot(cdf_data, aes(x = x, y = y, color = k, linetype = k)) +
  geom_line(size = 1.2) +
  facet_wrap(~Group, nrow = 1) +
  labs(title = "B", x = "Consensus index", y = "CDF") +
  theme_minimal(base_size = 12) +
  theme(strip.text = element_text(face = "bold"),
        legend.position = "bottom") +
  scale_color_manual(values = c("3" = "#E41A1C", "4" = "#377EB8"))
ggsave(file.path(fig_dir, "Figure1B_CDF.pdf"), pB, width = 8, height = 4)

# ---------- Panel C: Bootstrap ARI（直接读取主脚本生成的结果） ----------
ari_summary <- read.csv(file.path(data_dir, "Consensus_Final_Actionable_Stability_k3_k4", "Bootstrap_ARI_summary_combined.csv"))
ari_summary$Group <- factor(ari_summary$Group, levels = c("HER2+", "HER2-"))
ari_summary$k <- as.factor(ari_summary$k)

pC <- ggplot(ari_summary, aes(x = k, y = Mean_ARI, fill = k)) +
  geom_col(position = position_dodge(0.6), width = 0.5) +
  geom_errorbar(aes(ymin = CI_2.5, ymax = CI_97.5), 
                width = 0.2, position = position_dodge(0.6), size = 0.3) +  # 误差棒变细
  facet_wrap(~Group, nrow = 1) +
  labs(title = "C", x = "Number of clusters (k)", y = "Bootstrap ARI") +
  theme_minimal(base_size = 10) +
  theme(
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    panel.grid = element_blank(),
    axis.ticks = element_line(color = "black", size = 0.3),
    axis.ticks.length = unit(0.12, "cm"),
    panel.spacing = unit(0.5, "cm")
  ) +
  scale_fill_manual(values = c("3" = "#E41A1C", "4" = "#377EB8")) +
  ylim(0, 1)

ggsave(file.path(fig_dir, "Figure1C_BootstrapARI.pdf"), pC, width = 2.8, height = 1.9)
cat("Panel C 已保存（直接读取已有结果，无重复计算）。\n")

# 组合成一张图（可选）
library(patchwork)
figure1 <- (pA / pB / pC) + plot_annotation(tag_levels = 'A')
ggsave(file.path(fig_dir, "Figure1_combined.pdf"), figure1, width = 10, height = 12)

cat("Figure 1 已生成，保存至:", fig_dir, "\n")

# =============================================================================
# 绘制参数敏感性和特征敏感性对比柱状图（直接读取 CSV）
# =============================================================================

library(ggplot2)
library(dplyr)

# ---------- 设置路径（请根据实际情况修改） ----------
data_dir <- "/Users/liqin/Desktop/for分型"
stability_dir <- file.path(data_dir, "Consensus_Final_Actionable_Stability_k3_k4")

# ---------- 1. 参数敏感性 ----------
param_df <- read.csv(file.path(stability_dir, "Parameter_sensitivity_ARI_k3_k4.csv"))

# 确认列名（应为 Group, k, Method, ARI）
# 将 Group 设为因子，指定顺序：HER2+ 在左
param_df$Group <- factor(param_df$Group, levels = c("HER2+", "HER2-"))
param_df$k <- as.factor(param_df$k)

p1 <- ggplot(param_df, aes(x = Method, y = ARI, fill = k)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  facet_wrap(~ Group, nrow = 1) +
  labs(
    title = "Parameter Sensitivity (ARI)",
    x = "Clustering method & distance",
    y = "Adjusted Rand Index (ARI)",
    fill = "k"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "bottom"
  ) +
  scale_fill_manual(values = c("3" = "#E41A1C", "4" = "#377EB8")) +
  ylim(0, 1)

# 保存
ggsave(file.path(stability_dir, "Parameter_sensitivity_compare.pdf"), p1, width = 8, height = 5)
cat("参数敏感性图已保存至:", file.path(stability_dir, "Parameter_sensitivity_compare.pdf"), "\n")

# ---------- 2. 特征敏感性 ----------
feature_df <- read.csv(file.path(stability_dir, "Feature_sensitivity_ARI_k3_k4.csv"))

# 列名应为 Group, k, Mean_ARI, SD_ARI, CI_2.5, CI_97.5
# 设置因子顺序
feature_df$Group <- factor(feature_df$Group, levels = c("HER2+", "HER2-"))
feature_df$k <- as.factor(feature_df$k)

p2 <- ggplot(feature_df, aes(x = k, y = Mean_ARI, fill = k)) +
  geom_col(position = position_dodge(0.6), width = 0.5) +
  geom_errorbar(aes(ymin = CI_2.5, ymax = CI_97.5), 
                width = 0.2, position = position_dodge(0.6)) +
  facet_wrap(~ Group, nrow = 1) +
  labs(
    title = "Feature Sensitivity (10% genes removed, 20 iterations)",
    x = "Number of clusters (k)",
    y = "Adjusted Rand Index (ARI)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "none"
  ) +
  scale_fill_manual(values = c("3" = "#E41A1C", "4" = "#377EB8")) +
  ylim(0, 1)

# 保存
ggsave(file.path(stability_dir, "Feature_sensitivity_compare.pdf"), p2, width = 6, height = 5)
cat("特征敏感性图已保存至:", file.path(stability_dir, "Feature_sensitivity_compare.pdf"), "\n")

# ---------- （可选）合并为一张图 ----------
# 如需并排显示，可安装 patchwork 并运行：
# library(patchwork)
# combined <- (p1 / p2) + plot_annotation(tag_levels = "A")
# ggsave(file.path(stability_dir, "Sensitivity_combined.pdf"), combined, width = 10, height = 10)

# =============================================================================
# 共识概率分布柱状图（k=3 vs k=4，HER2+ vs HER2-）
# =============================================================================

# ---------- 读取汇总数据 ----------
library(ggplot2)
library(dplyr)

data_dir <- "/Users/liqin/Desktop/for分型"
stability_dir <- file.path(data_dir, "Consensus_Final_Actionable_Stability_k3_k4")

# 读取数据
prob_summary <- read.csv(file.path(stability_dir, "Consensus_probability_summary_k3_k4.csv"))
prob_summary$Group <- factor(prob_summary$Group, levels = c("HER2+", "HER2-"))
prob_summary$k <- as.factor(prob_summary$k)

# 设置固定 Y 轴上限（1.1 确保误差棒完整显示）
y_upper <- 1.1

# 图1：平均共识概率（Mean ± SD）
p_mean <- ggplot(prob_summary, aes(x = k, y = Mean, fill = k)) +
  geom_col(position = position_dodge(0.6), width = 0.5) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                width = 0.2, position = position_dodge(0.6)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray50", alpha = 0.6) +  # Y=1 参考线
  facet_wrap(~ Group, nrow = 1) +
  labs(
    title = "Consensus Probability (Mean ± SD)",
    x = "Number of clusters (k)",
    y = "Mean Consensus Probability"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "none"
  ) +
  scale_fill_manual(values = c("3" = "#E41A1C", "4" = "#377EB8")) +
  # 设置 Y 轴刻度：从 0 到 1，步长 0.25
  scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
  # 扩展坐标轴上限至 1.1，让误差棒完整显示
  coord_cartesian(ylim = c(0, y_upper))

# 保存
ggsave(file.path(stability_dir, "Consensus_probability_mean_compare.pdf"), 
       p_mean, width = 6, height = 4)
# ---------- 图2：共识概率 ≥0.9 的样本百分比 ----------
p_pct <- ggplot(prob_summary, aes(x = k, y = Pct_ge0.9, fill = k)) +
  geom_col(position = position_dodge(0.6), width = 0.5) +
  facet_wrap(~ Group, nrow = 1) +
  labs(
    title = "Proportion of Samples with Consensus Probability ≥ 0.9",
    x = "Number of clusters (k)",
    y = "Percentage (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "none"
  ) +
  scale_fill_manual(values = c("3" = "#E41A1C", "4" = "#377EB8")) +
  ylim(0, 100)

ggsave(file.path(stability_dir, "Consensus_probability_pct_ge0.9_compare.pdf"), 
       p_pct, width = 6, height = 4)
cat("Pct_ge0.9 图已保存至:", file.path(stability_dir, "Consensus_probability_pct_ge0.9_compare.pdf"), "\n")
