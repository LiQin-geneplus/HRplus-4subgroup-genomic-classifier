# 加载必要的包
library(readxl)   # 读取 Excel 文件
library(dplyr)    # 数据操作

# 读取 Excel 文件（请将文件路径替换为实际路径）
file_path <- "/Users/liqin/Desktop/河肿病理乳腺分型项目R分析/发生率图谱数据.xlsx"
data <- read_excel(file_path, sheet = 1)

# 提取样本编号和 HER2 状态
sample_info <- data[, 1:2]
colnames(sample_info) <- c("ID", "HER2_status")

# 提取突变数据（0/1 矩阵）
mut_data <- data[, 3:ncol(data)]
mut_matrix <- as.matrix(mut_data)
mode(mut_matrix) <- "numeric"

gene_names <- colnames(mut_matrix)
her2_status <- sample_info$HER2_status

# 初始化结果数据框
results <- data.frame(
  Gene = gene_names,
  HER2_pos_mut_count = NA_integer_,
  HER2_pos_wt_count = NA_integer_,
  HER2_pos_mut_rate = NA_real_,
  HER2_neg_mut_count = NA_integer_,
  HER2_neg_wt_count = NA_integer_,
  HER2_neg_mut_rate = NA_real_,
  p_value = NA_real_,
  stringsAsFactors = FALSE
)

# 循环每个基因
for (i in seq_along(gene_names)) {
  mutation <- mut_matrix[, i]
  
  # HER2_pos 组
  pos_idx <- which(her2_status == "HER2_pos")
  pos_mut <- sum(mutation[pos_idx] == 1)
  pos_total <- length(pos_idx)
  pos_wt <- pos_total - pos_mut
  pos_rate <- pos_mut / pos_total
  
  # HER2_neg 组
  neg_idx <- which(her2_status == "HER2_neg")
  neg_mut <- sum(mutation[neg_idx] == 1)
  neg_total <- length(neg_idx)
  neg_wt <- neg_total - neg_mut
  neg_rate <- neg_mut / neg_total
  
  # 填充结果
  results$HER2_pos_mut_count[i] <- pos_mut
  results$HER2_pos_wt_count[i] <- pos_wt
  results$HER2_pos_mut_rate[i] <- pos_rate
  results$HER2_neg_mut_count[i] <- neg_mut
  results$HER2_neg_wt_count[i] <- neg_wt
  results$HER2_neg_mut_rate[i] <- neg_rate
  
  # 列联表
  contingency <- matrix(c(pos_mut, pos_wt, neg_mut, neg_wt), nrow = 2, byrow = TRUE)
  ft <- tryCatch(
    fisher.test(contingency, alternative = "two.sided"),
    error = function(e) list(p.value = NA)
  )
  results$p_value[i] <- ft$p.value
}

# BH 校正
results$BH_adjusted_p <- p.adjust(results$p_value, method = "BH")

# 显著性标记
results <- results %>%
  mutate(sig = case_when(
    BH_adjusted_p < 0.001 ~ "***",
    BH_adjusted_p < 0.01  ~ "**",
    BH_adjusted_p < 0.05  ~ "*",
    TRUE                  ~ "ns"
  ))

# 输出
print(results)

# 保存
write.csv(results, "mutation_rate_comparison.csv", row.names = FALSE)

# 显示显著差异基因
significant <- results %>% filter(BH_adjusted_p < 0.05)
print("显著差异的基因（FDR < 0.05）:")
print(significant)
