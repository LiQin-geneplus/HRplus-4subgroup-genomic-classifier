# =============================================================================
# 分型一致性分析：比较 Gene_Subtyping 与 K4 在 HER2+ 和 HER2- 中的表现
# 输出：混淆矩阵 + 总体一致率 + Kappa 系数
# =============================================================================

library(readxl)
library(dplyr)
library(caret)
library(openxlsx)

# ---------- 1. 读取数据 ----------
data_dir <- "/Users/liqin/Desktop/for分型"
clinical_file <- file.path(data_dir, "2109_clinical_all_202606.xlsx")
clinical <- read_excel(clinical_file, sheet = 1)

# 确保分型列为因子
clinical$K4 <- as.factor(clinical$K4)
clinical$Gene_Subtyping <- as.factor(clinical$Gene_Subtyping)

# ---------- 2. 定义分析函数 ----------
analyze_consistency <- function(data, cohort_name) {
  cat("\n========================================\n")
  cat("分析队列:", cohort_name, "\n")
  cat("========================================\n")
  
  # 去除分型缺失的样本
  df <- data %>%
    filter(!is.na(K4), !is.na(Gene_Subtyping))
  
  cat("有效样本数:", nrow(df), "\n")
  
  if (nrow(df) == 0) {
    cat("无有效样本，跳过\n")
    return(NULL)
  }
  
  # 统一因子水平（取并集，确保两个分型类别一致）
  all_levels <- union(levels(df$K4), levels(df$Gene_Subtyping))
  df$K4 <- factor(df$K4, levels = all_levels)
  df$Gene_Subtyping <- factor(df$Gene_Subtyping, levels = all_levels)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(data = df$Gene_Subtyping, 
                        reference = df$K4)
  
  # 打印结果
  print(cm)
  
  # 提取关键指标
  stats <- data.frame(
    Cohort = cohort_name,
    Overall_Accuracy = round(cm$overall["Accuracy"], 4),
    Accuracy_CI_lower = round(cm$overall["AccuracyLower"], 4),
    Accuracy_CI_upper = round(cm$overall["AccuracyUpper"], 4),
    Kappa = round(cm$overall["Kappa"], 4),
    P_value = round(cm$overall["AccuracyPValue"], 6)
  )
  
  # 将混淆矩阵转为数据框（方便写入Excel）
  cm_table <- as.data.frame(cm$table)
  colnames(cm_table) <- c("Gene_Subtyping", "K4_Reference", "Freq")
  
  return(list(
    stats = stats,
    cm_table = cm_table,
    cm_print = cm
  ))
}

# ---------- 3. 执行分析 ----------
# HER2+ 队列
her2_pos <- clinical %>%
  filter(grepl("pos", HER2_status, ignore.case = TRUE))
res_pos <- analyze_consistency(her2_pos, "HER2+")

# HER2- 队列
her2_neg <- clinical %>%
  filter(!grepl("pos", HER2_status, ignore.case = TRUE))
res_neg <- analyze_consistency(her2_neg, "HER2-")

# ---------- 4. 汇总统计表 ----------
summary_stats <- data.frame()
if (!is.null(res_pos)) summary_stats <- rbind(summary_stats, res_pos$stats)
if (!is.null(res_neg)) summary_stats <- rbind(summary_stats, res_neg$stats)

cat("\n========================================\n")
cat("汇总统计\n")
cat("========================================\n")
print(summary_stats)

# ---------- 5. 写入 Excel（包含两个队列的混淆矩阵和统计量） ----------
wb <- createWorkbook()

# 写入统计汇总
addWorksheet(wb, "Summary_Stats")
writeData(wb, "Summary_Stats", summary_stats)

# 写入 HER2+ 混淆矩阵
if (!is.null(res_pos)) {
  addWorksheet(wb, "HER2+_ConfusionMatrix")
  # 宽格式展示更直观
  cm_wide <- res_pos$cm_table %>%
    tidyr::pivot_wider(names_from = K4_Reference, values_from = Freq, values_fill = 0)
  writeData(wb, "HER2+_ConfusionMatrix", cm_wide)
}

# 写入 HER2- 混淆矩阵
if (!is.null(res_neg)) {
  addWorksheet(wb, "HER2-_ConfusionMatrix")
  cm_wide <- res_neg$cm_table %>%
    tidyr::pivot_wider(names_from = K4_Reference, values_from = Freq, values_fill = 0)
  writeData(wb, "HER2-_ConfusionMatrix", cm_wide)
}

# 保存
output_file <- file.path(data_dir, "一致性分析_Gene_vs_K4.xlsx")
saveWorkbook(wb, output_file, overwrite = TRUE)
cat("\n结果已保存至:", output_file, "\n")

# =============================================================================
# 绘制混淆矩阵热图（Gene_Subtyping vs K4）
# 基于已生成的一致性分析 Excel 文件
# =============================================================================

library(readxl)
library(ggplot2)
library(reshape2)

# ---------- 1. 设置路径 ----------
data_dir <- "/Users/liqin/Desktop/for分型"
excel_file <- file.path(data_dir, "一致性分析_Gene_vs_K4.xlsx")

# ---------- 2. 定义绘图函数 ----------
plot_cm_heatmap <- function(sheet_name, cohort_name) {
  # 读取指定工作表
  cm_df <- read_excel(excel_file, sheet = sheet_name)
  
  # 转换为矩阵：第一列为行名，其余列为数值
  cm_mat <- as.matrix(cm_df[, -1])
  rownames(cm_mat) <- cm_df[[1]]
  colnames(cm_mat) <- colnames(cm_df)[-1]
  
  # 转为长格式（用于 ggplot）
  cm_long <- reshape2::melt(cm_mat, varnames = c("Gene_Subtyping", "K4_Reference"), 
                            value.name = "Count")
  
  # 绘制热图
  p <- ggplot(cm_long, aes(x = K4_Reference, y = Gene_Subtyping, fill = Count)) +
    geom_tile(color = "white", size = 0.5) +
    geom_text(aes(label = Count), size = 8 / .pt, color = "black") +
    scale_fill_gradient(low = "white", high = "steelblue", name = "Count") +
    labs(
      title = paste(cohort_name, "- 混淆矩阵"),
      x = "K4 分型 (参考)",
      y = "Gene_Subtyping (预测)"
    ) +
    theme_minimal(base_size = 8) +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 8),
      plot.title = element_text(hjust = 0.5, size = 8, face = "bold"),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 8),
      legend.position = "right"
    ) +
    coord_fixed()
  
  return(p)
}

# ---------- 3. 生成并保存独立 PDF ----------
# 定义两个队列信息
cohorts <- list(
  list(name = "HER2+", sheet = "HER2+_ConfusionMatrix"),
  list(name = "HER2-", sheet = "HER2-_ConfusionMatrix")
)

for (cohort in cohorts) {
  p <- plot_cm_heatmap(cohort$sheet, cohort$name)
  pdf_file <- file.path(data_dir, paste0("ConfusionMatrix_Heatmap_", cohort$name, ".pdf"))
  pdf(pdf_file, width = 3, height = 3)
  print(p)
  dev.off()
  cat("热图已保存:", pdf_file, "\n")
}
