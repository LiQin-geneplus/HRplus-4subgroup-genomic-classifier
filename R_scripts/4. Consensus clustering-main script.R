# =============================================================================
# 共识聚类比较：AllGenes vs AllPathways vs ActionableGenes（全样本）
# 输出所有 k 值（2~6）的 PAC、MeanConsensus、CDF_AUC、DeltaK
# 同时保存 cc_results 供后续 k=3/4 分析和绘图复用
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ConsensusClusterPlus)

# ---------- 1. 设置路径和参数 ----------
data_dir <- "/Users/liqin/Desktop/for分型"
clinical_file <- file.path(data_dir, "2109_clinical.xlsx")
actionable_file <- file.path(data_dir, "2109_actionable.xlsx")
all_mut_file <- file.path(data_dir, "2109_all mutations.xlsx")

max_k <- 6
reps <- 500                     # 测试用，后续可调大
pItem <- 0.8
pFeature <- 1
clusterAlg <- "hc"
innerLinkage <- "ward.D2"
distance <- "binary"
seed <- 123456
set.seed(seed)

output_dir <- file.path(data_dir, "Consensus_ThreeTypes_AllSamples_20260630-500")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ---------- 2. 读取数据 ----------
cat("读取数据...\n")
clinical_raw <- read_excel(clinical_file, sheet = 1)
actionable_raw <- read_excel(actionable_file, sheet = 1)
all_mut_raw <- read_excel(all_mut_file, sheet = 1)

colnames(clinical_raw)[1] <- "Sample"
colnames(actionable_raw)[1] <- "Sample"
colnames(all_mut_raw)[1] <- "Sample"

all_samples <- clinical_raw$Sample

# ---------- 3. 构建三种数据类型的全样本矩阵 ----------
# (此部分沿用您的代码，略作整理)
cat("构建 AllGenes 矩阵...\n")
all_mut_wide <- all_mut_raw %>%
  filter(!is.na(Genes), Genes != "") %>%
  select(Sample, Genes) %>%
  distinct() %>%
  mutate(value = 1) %>%
  pivot_wider(names_from = Genes, values_from = value, values_fill = 0) %>%
  column_to_rownames("Sample")

all_genes_mat <- all_mut_wide[all_samples, , drop = FALSE]
if (nrow(all_genes_mat) < length(all_samples)) {
  missing_samples <- setdiff(all_samples, rownames(all_genes_mat))
  missing_mat <- matrix(0, nrow = length(missing_samples), ncol = ncol(all_genes_mat))
  rownames(missing_mat) <- missing_samples
  colnames(missing_mat) <- colnames(all_genes_mat)
  all_genes_mat <- rbind(all_genes_mat, missing_mat)
  all_genes_mat <- all_genes_mat[all_samples, , drop = FALSE]
}
min_freq_genes <- 0.03
freq_all <- colMeans(all_genes_mat)
keep_all <- names(freq_all)[freq_all >= min_freq_genes]
all_genes_filtered <- all_genes_mat[, keep_all, drop = FALSE]
cat(sprintf("  AllGenes: %d 样本, %d 基因\n", nrow(all_genes_filtered), ncol(all_genes_filtered)))

cat("构建 AllPathways 矩阵...\n")
pathway_map <- all_mut_raw %>%
  filter(!is.na(Pathway), Pathway != "", Pathway != "#N/A") %>%
  select(Genes, Pathway) %>%
  distinct()
all_pathway_mat <- matrix(0, nrow = length(all_samples), ncol = length(unique(pathway_map$Pathway)))
rownames(all_pathway_mat) <- all_samples
colnames(all_pathway_mat) <- unique(pathway_map$Pathway)
for (i in seq_along(all_samples)) {
  sample_id <- all_samples[i]
  if (sample_id %in% rownames(all_mut_wide)) {
    mut_genes <- names(all_mut_wide[sample_id, which(all_mut_wide[sample_id, ] == 1)])
    pathways <- pathway_map$Pathway[pathway_map$Genes %in% mut_genes]
    if (length(pathways) > 0) all_pathway_mat[i, unique(pathways)] <- 1
  }
}
cat(sprintf("  AllPathways: %d 样本, %d 通路\n", nrow(all_pathway_mat), ncol(all_pathway_mat)))

cat("构建 ActionableGenes 矩阵...\n")
all_actionable_genes <- unique(actionable_raw$Gene[!is.na(actionable_raw$Gene) & actionable_raw$Gene != ""])
actionable_full <- matrix(0, nrow = length(all_samples), ncol = length(all_actionable_genes))
rownames(actionable_full) <- all_samples
colnames(actionable_full) <- all_actionable_genes
for (i in 1:nrow(actionable_raw)) {
  s <- actionable_raw$Sample[i]
  g <- actionable_raw$Gene[i]
  if (!is.na(g) && g != "" && s %in% all_samples) {
    actionable_full[s, g] <- 1
  }
}
cat(sprintf("  ActionableGenes: %d 样本, %d 基因\n", nrow(actionable_full), ncol(actionable_full)))

# ==== 新增：三种数据放入列表 ====
data_types <- list(
  AllGenes      = all_genes_filtered,
  AllPathways   = all_pathway_mat,
  ActionableGenes = actionable_full
)

# ---------- 4. 按 HER2 分组 ----------
clinical <- clinical_raw
her2_pos_samples <- clinical$Sample[clinical$HER2 == "HER2+"]
her2_neg_samples <- clinical$Sample[clinical$HER2 == "HER2-"]
cat(sprintf("HER2+ 样本数: %d, HER2- 样本数: %d\n", 
            length(her2_pos_samples), length(her2_neg_samples)))

# ---------- 5. 共识聚类函数（返回指标，并保存 cc_results） ----------
run_cc <- function(data_mat, samples, group_name, data_name, max_k, reps, out_dir) {
  sub_mat <- data_mat[rownames(data_mat) %in% samples, , drop = FALSE]
  if (nrow(sub_mat) < 5 || ncol(sub_mat) < 2) {
    warning(sprintf("%s_%s: 样本或特征不足", group_name, data_name))
    return(NULL)
  }
  mat_cc <- t(sub_mat)
  
  group_out_dir <- file.path(out_dir, paste0(group_name, "_", data_name))
  dir.create(group_out_dir, showWarnings = FALSE, recursive = TRUE)
  
  cat(sprintf("  运行 %s_%s 共识聚类 (样本=%d, 特征=%d, reps=%d)...\n", 
              group_name, data_name, nrow(sub_mat), ncol(sub_mat), reps))
  
  cc_results <- ConsensusClusterPlus(
    d = mat_cc,
    maxK = max_k,
    reps = reps,
    pItem = pItem,
    pFeature = pFeature,
    clusterAlg = clusterAlg,
    innerLinkage = innerLinkage,
    distance = distance,
    seed = seed,
    plot = "png",
    title = group_out_dir,
    verbose = TRUE
  )
  
  # ==== 保存 cc_results 到 rds 文件（供后续复用）====
  saveRDS(cc_results, file = file.path(group_out_dir, "cc_results.rds"))
  
  # 提取有效元素
  valid_indices <- which(sapply(cc_results, function(x) is.list(x) && !is.null(x$consensusMatrix)))
  if (length(valid_indices) == 0) {
    warning(sprintf("%s_%s: 未找到任何包含 consensusMatrix 的有效元素", group_name, data_name))
    return(NULL)
  }
  
  metrics <- data.frame(k = integer(), PAC = numeric(), MeanConsensus = numeric(), 
                        CDF_AUC = numeric(), DeltaK = numeric(), stringsAsFactors = FALSE)
  
  for (idx in seq_along(valid_indices)) {
    k <- idx + 1
    obj <- cc_results[[valid_indices[idx]]]
    vals <- obj$consensusMatrix[upper.tri(obj$consensusMatrix)]
    pac <- sum(vals > 0.1 & vals < 0.9) / length(vals)
    mean_cons <- mean(vals)
    cdf <- obj$consensusCDF
    if (!is.null(cdf)) {
      cdf_auc <- sum(diff(cdf[,1]) * (cdf[,2][-1] + cdf[,2][-length(cdf[,2])]) / 2)
    } else {
      cdf_auc <- NA
    }
    metrics <- rbind(metrics, data.frame(k = k, PAC = pac, MeanConsensus = mean_cons,
                                         CDF_AUC = cdf_auc, DeltaK = NA))
  }
  
  if (nrow(metrics) == 0) {
    warning(sprintf("%s_%s: 未能提取任何有效的 k 指标", group_name, data_name))
    return(NULL)
  }
  
  if (nrow(metrics) > 1) {
    auc <- metrics$CDF_AUC
    metrics$DeltaK <- c(NA, diff(auc) / auc[-length(auc)])
  }
  
  metrics$Group <- group_name
  metrics$DataType <- data_name
  return(metrics)
}

# ---------- 6. 运行所有组合，生成指标表 ----------
all_metrics <- list()
for (dt in names(data_types)) {
  cat("\n========== 数据类型:", dt, " ==========\n")
  data_mat <- data_types[[dt]]
  
  for (group in c("HER2+", "HER2-")) {
    samples <- if (group == "HER2+") her2_pos_samples else her2_neg_samples
    metrics <- run_cc(data_mat, samples, group, dt, max_k, reps, output_dir)
    if (!is.null(metrics)) {
      all_metrics[[paste0(group, "_", dt)]] <- metrics
    }
  }
}

if (length(all_metrics) > 0) {
  metrics_all <- do.call(rbind, all_metrics)
  metrics_all <- metrics_all[, c("Group", "DataType", "k", "PAC", "MeanConsensus", "CDF_AUC", "DeltaK")]
  metrics_all <- metrics_all[order(metrics_all$Group, metrics_all$DataType, metrics_all$k), ]
  
  output_file <- file.path(output_dir, "AllK_Metrics_ThreeTypes.csv")
  write.csv(metrics_all, output_file, row.names = FALSE)
  cat("\n指标表已保存至:", output_file, "\n")
} else {
  cat("\n错误: 未能提取任何有效的指标。\n")
}

# ---------- 7. 提取 actionable 基因的 k=3 和 k=4 分配结果 ----------
# 函数：从已保存的 cc_results 中提取指定 k 的聚类标签和共识概率
extract_k_from_rds <- function(rds_file, k) {
  cc <- readRDS(rds_file)
  valid <- which(sapply(cc, function(x) is.list(x) && !is.null(x$consensusClass)))
  # 有效元素顺序对应 k=2,3,...
  idx <- k - 1
  if (idx > length(valid)) stop(paste("k =", k, "超出范围"))
  obj <- cc[[valid[idx]]]
  cls <- obj$consensusClass
  cm <- obj$consensusMatrix
  prob <- sapply(seq_along(cls), function(i) {
    members <- which(cls == cls[i])
    members <- members[members != i]
    if (length(members) == 0) return(1)
    mean(cm[i, members])
  })
  return(list(cluster = cls, probability = prob, samples = names(cls)))
}

# 对 ActionableGenes 每种 HER2 分组提取 k=3 和 k=4
k_values <- c(3, 4)
assignments_list <- list()

for (group in c("HER2+", "HER2-")) {
  rds_file <- file.path(output_dir, paste0(group, "_ActionableGenes"), "cc_results.rds")
  if (!file.exists(rds_file)) {
    warning(paste("未找到", rds_file))
    next
  }
  for (k in k_values) {
    res <- extract_k_from_rds(rds_file, k)
    df <- data.frame(
      Sample = res$samples,
      HER2 = group,
      k = k,
      Cluster = res$cluster,
      Consensus_Prob = round(res$probability, 4)
    )
    assignments_list[[paste0(group, "_k", k)]] <- df
  }
}

# 合并并保存
if (length(assignments_list) > 0) {
  all_assignments <- do.call(rbind, assignments_list)
  assign_file <- file.path(output_dir, "ActionableGenes_k3_k4_assignments.csv")
  write.csv(all_assignments, assign_file, row.names = FALSE)
  cat("\nActionableGenes k=3和k=4分配表保存至:", assign_file, "\n")
}

# =============================================================================
# 稳定性与敏感性分析（集成 k=3 和 k=4）
# 计算结果直接用于 Figure 1 Panel C，避免绘图时重复聚类
# =============================================================================

cat("\n========== 开始执行稳定性与敏感性分析（k=3 和 k=4）==========\n")

# 加载所需包（若缺失则安装）
if (!require(cluster)) install.packages("cluster")
if (!require(fossil)) install.packages("fossil")
if (!require(dplyr)) install.packages("dplyr")
library(cluster)
library(fossil)
library(dplyr)

# 创建输出目录
stability_dir <- file.path(data_dir, "Consensus_Final_Actionable_Stability_k3_k4")
if (!dir.exists(stability_dir)) dir.create(stability_dir, recursive = TRUE)

# ---------- 1. 通用函数：运行一次共识聚类（可指定 k） ----------
run_k_consensus <- function(data_mat, samples, k, reps = 200, seed = 12345) {
  sub_mat <- data_mat[rownames(data_mat) %in% samples, , drop = FALSE]
  if (nrow(sub_mat) < 5 || ncol(sub_mat) < 2) return(NULL)
  mat_cc <- t(sub_mat)
  set.seed(seed)
  cc <- ConsensusClusterPlus(
    d = mat_cc,
    maxK = k,
    reps = reps,
    pItem = 0.8,
    pFeature = 1,
    clusterAlg = "hc",
    innerLinkage = "ward.D2",
    distance = "binary",
    seed = seed,
    plot = NULL,
    verbose = FALSE
  )
  # 有效元素顺序对应 k=2,3,...
  valid <- which(sapply(cc, function(x) is.list(x) && !is.null(x$consensusClass)))
  if (length(valid) < (k - 1)) return(NULL)
  obj <- cc[[valid[k - 1]]]
  cls <- obj$consensusClass
  names(cls) <- rownames(sub_mat)
  return(cls)
}

# ---------- 2. 获取原始聚类标签（直接从 all_assignments 提取） ----------
if (exists("all_assignments") && nrow(all_assignments) > 0) {
  orig_labels <- list()
  for (k in c(3, 4)) {
    assign_k <- all_assignments[all_assignments$k == k, ]
    for (grp in c("HER2+", "HER2-")) {
      sub <- assign_k[assign_k$HER2 == grp, ]
      labels <- sub$Cluster
      names(labels) <- sub$Sample
      orig_labels[[paste0(grp, "_k", k)]] <- labels
    }
  }
  cat("  ✓ 从已有分配表提取原始聚类标签。\n")
} else {
  # 如果 all_assignments 不存在（防御性编程），则重新运行原始聚类
  cat("  ⚠ 未找到 all_assignments，重新运行原始聚类（reps=300）...\n")
  orig_labels <- list()
  for (k in c(3, 4)) {
    orig_labels[[paste0("HER2+_k", k)]] <- run_k_consensus(actionable_full, her2_pos_samples, k, reps = 300, seed = 123456)
    orig_labels[[paste0("HER2-_k", k)]] <- run_k_consensus(actionable_full, her2_neg_samples, k, reps = 300, seed = 123456)
  }
}

# ---------- 3. Bootstrap ARI 函数 ----------
bootstrap_ari <- function(data_mat, samples, orig_clusters, k, n_boot = 50, boot_frac = 0.8, reps = 100) {
  n <- length(samples)
  ari_vec <- c()
  for (i in 1:n_boot) {
    boot_idx <- sample(1:n, size = floor(n * boot_frac), replace = FALSE)
    boot_samples <- samples[boot_idx]
    boot_clusters <- run_k_consensus(data_mat, boot_samples, k, reps = reps, seed = i * 100)
    if (is.null(boot_clusters)) next
    common <- intersect(boot_samples, names(orig_clusters))
    if (length(common) < 3) next
    clu1 <- orig_clusters[common]
    clu2 <- boot_clusters[common]
    ari <- fossil::adj.rand.index(clu1, clu2)
    ari_vec <- c(ari_vec, ari)
  }
  return(ari_vec)
}

# ---------- 4. 运行 Bootstrap（k=3 和 k=4，各 50 次） ----------
cat("  运行 Bootstrap 样本稳定性分析（k=3 和 k=4，各 50 次重采样，内部 reps=100）...\n")
cat("  预计耗时：5~15 分钟（视硬件而定）\n")

boot_combined <- list()
for (k in c(3, 4)) {
  for (group in c("HER2+", "HER2-")) {
    samples <- if (group == "HER2+") her2_pos_samples else her2_neg_samples
    key <- paste0(group, "_k", k)
    orig <- orig_labels[[key]]
    cat(sprintf("    处理 %s, k=%d ...\n", group, k))
    ari_vals <- bootstrap_ari(actionable_full, samples, orig, k, n_boot = 50, boot_frac = 0.8, reps = 100)
    boot_combined[[key]] <- data.frame(
      Group = group,
      k = k,
      Mean_ARI = mean(ari_vals, na.rm = TRUE),
      SD_ARI = sd(ari_vals, na.rm = TRUE),
      CI_2.5 = quantile(ari_vals, 0.025, na.rm = TRUE),
      CI_97.5 = quantile(ari_vals, 0.975, na.rm = TRUE)
    )
  }
}

# 合并并保存
boot_df_combined <- do.call(rbind, boot_combined)
output_csv <- file.path(stability_dir, "Bootstrap_ARI_summary_combined.csv")
write.csv(boot_df_combined, output_csv, row.names = FALSE)
cat(sprintf("  ✓ Bootstrap ARI 结果已保存至: %s\n", output_csv))

# ---------- 5. （可选）快速预览结果 ----------
cat("\nBootstrap ARI 汇总预览：\n")
print(boot_df_combined, digits = 3)

cat("\n========== 稳定性分析完成 ==========\n")

# =============================================================================
# 补充稳定性分析（k=3 和 k=4）—— 基于已有环境，无需重复 Bootstrap
# 包括：共识概率分布、参数敏感性、特征敏感性
# =============================================================================

cat("\n========== 补充稳定性分析（k=3 和 k=4）==========\n")

# 检查关键对象是否存在，若缺失则从文件重建（防御性）
if (!exists("actionable_full") || !exists("her2_pos_samples") || !exists("her2_neg_samples")) {
  cat("重建关键对象...\n")
  library(readxl)
  clinical_raw <- read_excel(file.path(data_dir, "2109_clinical.xlsx"), sheet = 1)
  actionable_raw <- read_excel(file.path(data_dir, "2109_actionable.xlsx"), sheet = 1)
  colnames(clinical_raw)[1] <- "Sample"
  colnames(actionable_raw)[1] <- "Sample"
  all_samples <- clinical_raw$Sample
  her2_pos_samples <- clinical_raw$Sample[clinical_raw$HER2 == "HER2+"]
  her2_neg_samples <- clinical_raw$Sample[clinical_raw$HER2 == "HER2-"]
  
  all_actionable_genes <- unique(actionable_raw$Gene[!is.na(actionable_raw$Gene) & actionable_raw$Gene != ""])
  actionable_full <- matrix(0, nrow = length(all_samples), ncol = length(all_actionable_genes))
  rownames(actionable_full) <- all_samples
  colnames(actionable_full) <- all_actionable_genes
  for (i in 1:nrow(actionable_raw)) {
    s <- actionable_raw$Sample[i]
    g <- actionable_raw$Gene[i]
    if (!is.na(g) && g != "" && s %in% all_samples) {
      actionable_full[s, g] <- 1
    }
  }
}

if (!exists("all_assignments")) {
  assign_file <- file.path(output_dir, "ActionableGenes_k3_k4_assignments.csv")
  if (file.exists(assign_file)) {
    all_assignments <- read.csv(assign_file)
    cat("从文件读取 all_assignments\n")
  } else {
    stop("未找到 all_assignments，请先运行主脚本生成该文件。")
  }
}

# 加载所需包
library(cluster)
library(fossil)
library(dplyr)
library(ggplot2)  # 用于可选绘图

# 设置输出目录（与之前一致）
stability_dir <- file.path(data_dir, "Consensus_Final_Actionable_Stability_k3_k4")
if (!dir.exists(stability_dir)) dir.create(stability_dir, recursive = TRUE)

# ---------- 辅助函数：从 cc_results.rds 提取指定 k 的对象 ----------
get_cc_obj <- function(group, k) {
  rds_file <- file.path(output_dir, paste0(group, "_ActionableGenes"), "cc_results.rds")
  if (!file.exists(rds_file)) stop(paste("未找到", rds_file))
  cc <- readRDS(rds_file)
  valid <- which(sapply(cc, function(x) is.list(x) && !is.null(x$consensusClass)))
  idx <- k - 1
  if (idx > length(valid)) stop(paste("k=", k, "超出范围"))
  return(cc[[valid[idx]]])
}

# ---------- 1. 共识概率分布 ----------
cat("计算共识概率分布...\n")
prob_summary_list <- list()
prob_by_cluster_list <- list()

for (group in c("HER2+", "HER2-")) {
  for (k in c(3, 4)) {
    obj <- get_cc_obj(group, k)
    cls <- obj$consensusClass
    cm <- obj$consensusMatrix
    
    # 计算每个样本的共识概率（与其同类其他样本的平均一致性）
    prob <- sapply(seq_along(cls), function(i) {
      members <- which(cls == cls[i])
      members <- members[members != i]
      if (length(members) == 0) return(1)
      mean(cm[i, members])
    })
    
    # 汇总统计
    df_sum <- data.frame(
      Group = group,
      k = k,
      Mean = mean(prob),
      SD = sd(prob),
      Min = min(prob),
      Max = max(prob),
      Pct_ge0.8 = mean(prob >= 0.8) * 100,
      Pct_ge0.9 = mean(prob >= 0.9) * 100
    )
    prob_summary_list[[paste0(group, "_k", k)]] <- df_sum
    
    # 按亚型统计
    for (cl in sort(unique(cls))) {
      idx <- which(cls == cl)
      sub_probs <- prob[idx]
      df_cl <- data.frame(
        Group = group,
        k = k,
        Cluster = cl,
        N = length(sub_probs),
        Mean = mean(sub_probs),
        SD = sd(sub_probs),
        Pct_ge0.8 = mean(sub_probs >= 0.8) * 100,
        Pct_ge0.9 = mean(sub_probs >= 0.9) * 100
      )
      prob_by_cluster_list[[paste0(group, "_k", k, "_cl", cl)]] <- df_cl
    }
  }
}

prob_summary_all <- do.call(rbind, prob_summary_list)
prob_by_cluster_all <- do.call(rbind, prob_by_cluster_list)
write.csv(prob_summary_all, file.path(stability_dir, "Consensus_probability_summary_k3_k4.csv"), row.names = FALSE)
write.csv(prob_by_cluster_all, file.path(stability_dir, "Consensus_probability_by_cluster_k3_k4.csv"), row.names = FALSE)

# ---------- 2. 参数敏感性（不同距离/聚类方法） ----------
cat("运行参数敏感性分析...\n")
param_list <- list()

for (group in c("HER2+", "HER2-")) {
  samples <- if (group == "HER2+") her2_pos_samples else her2_neg_samples
  for (k in c(3, 4)) {
    # 原始聚类标签（从 all_assignments 提取）
    assign_sub <- all_assignments[all_assignments$HER2 == group & all_assignments$k == k, ]
    orig_cls <- assign_sub$Cluster
    names(orig_cls) <- assign_sub$Sample
    
    # 提取子矩阵
    sub_mat <- actionable_full[rownames(actionable_full) %in% samples, , drop = FALSE]
    
    # 计算距离
    dist_euc <- dist(sub_mat, method = "euclidean")
    dist_bin <- dist(sub_mat, method = "binary")
    
    # HC + Euclidean
    hc_euc <- hclust(dist_euc, method = "ward.D2")
    clu_euc <- cutree(hc_euc, k = k)
    ari_euc <- adj.rand.index(orig_cls, clu_euc)
    
    # PAM + Jaccard (binary)
    pam_bin <- pam(dist_bin, k = k, diss = TRUE)
    ari_pam <- adj.rand.index(orig_cls, pam_bin$clustering)
    
    # PAM + Euclidean
    pam_euc <- pam(dist_euc, k = k, diss = TRUE)
    ari_pam_euc <- adj.rand.index(orig_cls, pam_euc$clustering)
    
    param_list[[paste0(group, "_k", k)]] <- data.frame(
      Group = group,
      k = k,
      Method = c("HC+Euclidean", "PAM+Jaccard", "PAM+Euclidean"),
      ARI = c(ari_euc, ari_pam, ari_pam_euc)
    )
  }
}
param_df <- do.call(rbind, param_list)
write.csv(param_df, file.path(stability_dir, "Parameter_sensitivity_ARI_k3_k4.csv"), row.names = FALSE)

# ---------- 3. 特征敏感性（随机剔除10%基因，20次迭代，内部reps=100） ----------
cat("运行特征敏感性分析（随机剔除10%基因，20次，内部reps=100）...\n")

# 快速聚类函数（仅用于特征敏感性，reps=100）
run_k_quick <- function(data_mat, samples, k, reps = 100, seed = 12345) {
  sub_mat <- data_mat[rownames(data_mat) %in% samples, , drop = FALSE]
  if (nrow(sub_mat) < 5 || ncol(sub_mat) < 2) return(NULL)
  mat_cc <- t(sub_mat)
  set.seed(seed)
  cc <- ConsensusClusterPlus(
    d = mat_cc,
    maxK = k,
    reps = reps,
    pItem = 0.8,
    pFeature = 1,
    clusterAlg = "hc",
    innerLinkage = "ward.D2",
    distance = "binary",
    seed = seed,
    plot = NULL,
    verbose = FALSE
  )
  valid <- which(sapply(cc, function(x) is.list(x) && !is.null(x$consensusClass)))
  if (length(valid) < (k - 1)) return(NULL)
  obj <- cc[[valid[k - 1]]]
  cls <- obj$consensusClass
  names(cls) <- rownames(sub_mat)
  return(cls)
}

feature_list <- list()
for (group in c("HER2+", "HER2-")) {
  samples <- if (group == "HER2+") her2_pos_samples else her2_neg_samples
  sub_mat_all <- actionable_full[rownames(actionable_full) %in% samples, , drop = FALSE]
  genes <- colnames(sub_mat_all)
  n_genes <- length(genes)
  drop_n <- round(n_genes * 0.1)
  
  for (k in c(3, 4)) {
    # 原始标签
    assign_sub <- all_assignments[all_assignments$HER2 == group & all_assignments$k == k, ]
    orig_cls <- assign_sub$Cluster
    names(orig_cls) <- assign_sub$Sample
    
    ari_vals <- c()
    for (i in 1:20) {
      keep_genes <- sample(genes, size = n_genes - drop_n, replace = FALSE)
      mat_sub <- sub_mat_all[, keep_genes, drop = FALSE]
      cls <- run_k_quick(mat_sub, samples, k, reps = 100, seed = i * 100)
      if (is.null(cls)) next
      common <- intersect(samples, names(orig_cls))
      if (length(common) < 3) next
      ari <- adj.rand.index(orig_cls[common], cls[common])
      ari_vals <- c(ari_vals, ari)
    }
    feature_list[[paste0(group, "_k", k)]] <- data.frame(
      Group = group,
      k = k,
      Mean_ARI = mean(ari_vals, na.rm = TRUE),
      SD_ARI = sd(ari_vals, na.rm = TRUE),
      CI_2.5 = quantile(ari_vals, 0.025, na.rm = TRUE),
      CI_97.5 = quantile(ari_vals, 0.975, na.rm = TRUE)
    )
  }
}
feature_df <- do.call(rbind, feature_list)
write.csv(feature_df, file.path(stability_dir, "Feature_sensitivity_ARI_k3_k4.csv"), row.names = FALSE)

# ---------- 4. 读取已生成的 Bootstrap ARI 结果 ----------
boot_file <- file.path(stability_dir, "Bootstrap_ARI_summary_combined.csv")
if (file.exists(boot_file)) {
  boot_df <- read.csv(boot_file)
} else {
  warning("未找到 Bootstrap_ARI_summary_combined.csv，请确保已运行 Bootstrap 分析。")
  boot_df <- data.frame(Group = character(), k = integer(), Mean_ARI = numeric(), 
                        SD_ARI = numeric(), CI_2.5 = numeric(), CI_97.5 = numeric())
}

# ---------- 5. 生成综合报告 ----------
sink(file.path(stability_dir, "Stability_Sensitivity_Report_k3_k4.txt"))
cat("========================================\n")
cat("共识聚类稳定性与敏感性分析报告\n")
cat("数据类型: ActionableGenes, k=3 和 k=4\n")
cat("========================================\n\n")

cat("1. 共识概率分布（汇总）\n")
print(prob_summary_all, digits = 4)
cat("\n2. 按亚型共识概率\n")
print(prob_by_cluster_all, digits = 4)
cat("\n3. Bootstrap样本稳定性（ARI，50次重采样）\n")
if (nrow(boot_df) > 0) print(boot_df, digits = 4) else cat("   (未找到 Bootstrap 结果)\n")
cat("\n4. 参数敏感性（ARI）\n")
print(param_df, digits = 4)
cat("\n5. 特征敏感性（随机剔除10%基因，20次，内部reps=100）\n")
print(feature_df, digits = 4)
cat("\n========================================\n")
sink()

cat("\n========== 补充分析完成 ==========\n")
cat("报告保存至:", file.path(stability_dir, "Stability_Sensitivity_Report_k3_k4.txt"), "\n")
cat("相关 CSV 文件也已保存至相同目录。\n")

cat("\n主脚本完成！所有中间结果（cc_results.rds）已保存在各子目录中，供绘图和后续分析复用。\n")
