# =============================================================================
# 完整版：亚型特征分析（临床 + 突变谱）
# 包含 K3 和 K4 分型，所有检验为 Fisher 精确检验，突变特征过滤发生率≥3%
# 输出 Excel 文件，每个 sheet 为变量/特征，并合并所有 sheet
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(writexl)
library(openxlsx)

# ---------- 1. 设置路径 ----------
data_dir <- "/Users/liqin/Desktop/for分型"
clinical_file <- file.path(data_dir, "2109_clinical_all_202606_for logistics.xlsx")
actionable_file <- file.path(data_dir, "2109_actionable.xlsx")
all_mut_file <- file.path(data_dir, "2109_all mutations.xlsx")

# ---------- 2. 读取临床数据 ----------
clinical <- read_excel(clinical_file, sheet = 1)
clinical$K3 <- as.character(clinical$K3)
clinical$K4 <- as.character(clinical$K4)

clinical_vars <- c(
  "Age onset",
  "Histological subtype2",
  "Sampling site",
  "ER2",
  "PR2",
  "Ki-672",
  "IHC subtype",
  "HER2_status",
  "Menopause status",
  "Stage",
  "Node_status",
  "NAT_treatment",
  "NAT_effect"
)
clinical_vars <- clinical_vars[clinical_vars %in% names(clinical)]

# 变量简称映射（用于 sheet 名称）
var_short <- c(
  "Age onset" = "Age",
  "Histological subtype2" = "Histology",
  "Sampling site" = "Site",
  "ER2" = "ER",
  "PR2" = "PR",
  "Ki-672" = "Ki67",
  "IHC subtype" = "IHC",
  "HER2_status" = "HER2",
  "Menopause status" = "Menopause",
  "Stage" = "Stage",
  "Node_status" = "Node",
  "NAT_treatment" = "NAT_treat",
  "NAT_effect" = "NAT_effect"
)

# ---------- 3. 读取突变数据 ----------
all_mut <- read_excel(all_mut_file, sheet = 1)
colnames(all_mut)[1] <- "Sample"
all_mut <- all_mut %>% filter(!is.na(Genes), Genes != "")

all_samples <- clinical$ID
all_genes <- unique(all_mut$Genes)
mat_all <- matrix(0, nrow = length(all_samples), ncol = length(all_genes))
rownames(mat_all) <- all_samples
colnames(mat_all) <- all_genes
for (i in 1:nrow(all_mut)) {
  s <- all_mut$Sample[i]
  g <- all_mut$Genes[i]
  if (s %in% all_samples && g %in% all_genes) {
    mat_all[s, g] <- 1
  }
}

# 可靶向基因
actionable <- read_excel(actionable_file, sheet = 1)
colnames(actionable)[1] <- "Sample"
actionable <- actionable %>% filter(!is.na(Gene), Gene != "", Pathway != "#N/A")

act_genes <- unique(actionable$Gene)
mat_act <- matrix(0, nrow = length(all_samples), ncol = length(act_genes))
rownames(mat_act) <- all_samples
colnames(mat_act) <- act_genes
for (i in 1:nrow(actionable)) {
  s <- actionable$Sample[i]
  g <- actionable$Gene[i]
  if (s %in% all_samples && g %in% act_genes) {
    mat_act[s, g] <- 1
  }
}

# 可靶向通路（基于 actionable 的 Pathway）
act_pathways <- unique(actionable$Pathway)
mat_act_path <- matrix(0, nrow = length(all_samples), ncol = length(act_pathways))
rownames(mat_act_path) <- all_samples
colnames(mat_act_path) <- act_pathways
for (i in 1:nrow(actionable)) {
  s <- actionable$Sample[i]
  p <- actionable$Pathway[i]
  if (s %in% all_samples && p %in% act_pathways) {
    mat_act_path[s, p] <- 1
  }
}

# 全部通路（基于 all_mut 的 Pathway）
pathway_map <- all_mut %>%
  filter(!is.na(Pathway), Pathway != "", Pathway != "#N/A") %>%
  select(Genes, Pathway) %>%
  distinct()
pathways <- unique(pathway_map$Pathway)
mat_path <- matrix(0, nrow = length(all_samples), ncol = length(pathways))
rownames(mat_path) <- all_samples
colnames(mat_path) <- pathways
for (i in 1:nrow(all_mut)) {
  s <- all_mut$Sample[i]
  g <- all_mut$Genes[i]
  p <- pathway_map$Pathway[pathway_map$Genes == g]
  if (length(p) > 0 && s %in% all_samples) {
    mat_path[s, p] <- 1
  }
}

# ---------- 4. 定义分析函数 ----------
analyze_subtypes <- function(clinical_df, cluster_col, mat_list, mat_names, 
                             clinical_vars, var_short, output_prefix) {
  
  clinical_df[[cluster_col]] <- as.character(clinical_df[[cluster_col]])
  
  all_results <- list()
  all_p_values <- data.frame(Sheet = character(), P_value = numeric(), stringsAsFactors = FALSE)
  
  # ---------- 4.1 临床变量 ----------
  for (var in clinical_vars) {
    if (!var %in% names(clinical_df)) next
    cat("处理临床变量:", var, "\n")
    for (her2 in c("HER2_pos", "HER2_neg")) {
      if (her2 == "HER2_pos") {
        sub_df <- clinical_df %>% filter(grepl("pos", HER2_status, ignore.case = TRUE))
      } else {
        sub_df <- clinical_df %>% filter(!grepl("pos", HER2_status, ignore.case = TRUE))
      }
      if (nrow(sub_df) == 0) next
      
      if (var == "NAT_effect") {
        sub_df <- sub_df %>% filter(.data[[var]] %in% c("pCR", "non-pCR"))
      }
      
      valid <- sub_df[!is.na(sub_df[[cluster_col]]) & !is.na(sub_df[[var]]), ]
      if (nrow(valid) == 0) next
      
      tbl <- table(valid[[cluster_col]], valid[[var]])
      if (nrow(tbl) >= 2 && ncol(tbl) >= 2) {
        fisher_test <- tryCatch(fisher.test(tbl, simulate.p.value = TRUE), error = function(e) NULL)
        if (!is.null(fisher_test)) {
          p_val <- fisher_test$p.value
          method <- "Fisher (simulated)"
        } else {
          p_val <- NA
          method <- "N/A"
        }
      } else {
        p_val <- NA
        method <- "N/A"
      }
      
      levels_var <- sort(unique(valid[[var]]))
      clusters <- sort(unique(valid[[cluster_col]]))
      
      result <- data.frame(Item = levels_var, stringsAsFactors = FALSE)
      result$Mut <- NA
      
      for (cl in clusters) {
        freq_cl <- as.data.frame.matrix(tbl)
        total_cl <- sum(freq_cl[as.character(cl), ])
        for (lev in levels_var) {
          if (lev %in% colnames(freq_cl)) {
            n_lev <- freq_cl[as.character(cl), lev]
          } else {
            n_lev <- 0
          }
          pct_lev <- if (total_cl > 0) n_lev / total_cl * 100 else 0
          result[result$Item == lev, paste0("Cluster", cl, "_N")] <- n_lev
          result[result$Item == lev, paste0("Cluster", cl, "_Mut")] <- NA
          result[result$Item == lev, paste0("Cluster", cl, "_Pct")] <- round(pct_lev, 1)
        }
      }
      
      result$P_value <- p_val
      result$Test_method <- method
      result$FDR <- NA
      
      var_short_name <- var_short[var]
      if (is.na(var_short_name)) var_short_name <- substr(var, 1, 15)
      sheet_name <- paste0(var_short_name, "_", her2)
      if (nchar(sheet_name) > 31) sheet_name <- substr(sheet_name, 1, 31)
      
      all_results[[sheet_name]] <- result
      all_p_values <- rbind(all_p_values, data.frame(Sheet = sheet_name, P_value = p_val, stringsAsFactors = FALSE))
    }
  }
  
  # ---------- 4.2 突变特征（过滤发生率 <3%） ----------
  for (idx in seq_along(mat_list)) {
    mat <- mat_list[[idx]]
    name <- mat_names[idx]
    cat("处理突变特征:", name, "\n")
    for (her2 in c("HER2_pos", "HER2_neg")) {
      if (her2 == "HER2_pos") {
        samples <- clinical_df$ID[grepl("pos", clinical_df$HER2_status, ignore.case = TRUE)]
      } else {
        samples <- clinical_df$ID[!grepl("pos", clinical_df$HER2_status, ignore.case = TRUE)]
      }
      if (length(samples) == 0) next
      mat_sub <- mat[rownames(mat) %in% samples, , drop = FALSE]
      cluster_vec <- clinical_df[[cluster_col]][match(rownames(mat_sub), clinical_df$ID)]
      keep <- !is.na(cluster_vec)
      mat_sub <- mat_sub[keep, , drop = FALSE]
      cluster_vec <- cluster_vec[keep]
      if (nrow(mat_sub) == 0 || ncol(mat_sub) == 0) next
      cluster_vec <- as.character(cluster_vec)
      
      # 过滤发生率 <3%
      total_samples <- nrow(mat_sub)
      feature_rates <- colSums(mat_sub) / total_samples
      keep_features <- names(feature_rates)[feature_rates >= 0.02]
      if (length(keep_features) == 0) {
        cat("  在", her2, "中无特征发生率 >=3%，跳过该 sheet\n")
        next
      }
      mat_sub <- mat_sub[, keep_features, drop = FALSE]
      cat(sprintf("  在 %s 中保留 %d 个特征 (发生率 >=3%%)\n", her2, ncol(mat_sub)))
      
      features <- colnames(mat_sub)
      res_list <- list()
      for (feat in features) {
        tbl <- table(cluster_vec, mat_sub[, feat])
        if (nrow(tbl) >= 2 && ncol(tbl) >= 2) {
          fisher_test <- tryCatch(fisher.test(tbl, simulate.p.value = TRUE), error = function(e) NULL)
          if (!is.null(fisher_test)) {
            p_val <- fisher_test$p.value
            method <- "Fisher (simulated)"
          } else {
            p_val <- NA
            method <- "N/A"
          }
        } else {
          p_val <- NA
          method <- "N/A"
        }
        
        clusters <- sort(unique(cluster_vec))
        row_data <- data.frame(Item = feat, stringsAsFactors = FALSE)
        for (cl in clusters) {
          idx_cl <- which(cluster_vec == cl)
          n_cl <- length(idx_cl)
          mut_count <- sum(mat_sub[idx_cl, feat])
          mut_pct <- mut_count / n_cl * 100
          row_data[[paste0("Cluster", cl, "_N")]] <- n_cl
          row_data[[paste0("Cluster", cl, "_Mut")]] <- mut_count
          row_data[[paste0("Cluster", cl, "_Pct")]] <- round(mut_pct, 1)
        }
        row_data$P_value <- p_val
        row_data$Test_method <- method
        row_data$FDR <- NA
        res_list[[feat]] <- row_data
      }
      result_df <- do.call(rbind, res_list)
      sheet_name <- paste0(name, "_", her2)
      if (nchar(sheet_name) > 31) sheet_name <- substr(sheet_name, 1, 31)
      all_results[[sheet_name]] <- result_df
      all_p_values <- rbind(all_p_values, 
                            data.frame(Sheet = sheet_name, P_value = result_df$P_value, stringsAsFactors = FALSE))
    }
  }
  
  # ---------- 4.3 BH 校正（每个基因独立 FDR） ----------
  # 使用 dplyr 分组处理
  library(dplyr)
  all_p_values <- all_p_values %>%
    group_by(Sheet) %>%
    mutate(FDR = p.adjust(P_value, method = "BH")) %>%
    ungroup()
  
  # 将每个基因的 FDR 写回对应的 sheet
  for (sheet in names(all_results)) {
    p_sub <- all_p_values %>% filter(Sheet == sheet)
    if (nrow(p_sub) > 0) {
      # 确保顺序一致（all_results 中的行顺序应与 p_sub 一致）
      if (nrow(all_results[[sheet]]) == nrow(p_sub)) {
        all_results[[sheet]]$FDR <- p_sub$FDR
      } else {
        # 如果行数不一致，按 Item 匹配（更安全）
        df_sheet <- all_results[[sheet]]
        # 对于突变特征，Item 是基因名；对于临床变量，Item 是水平名（但临床变量只有一行？实际上临床变量有多个水平，但 P_value 只有一个，所以 FDR 应该相同）
        # 但为了通用，我们按行匹配
        warning(paste("行数不匹配 for sheet:", sheet, "尝试按行顺序赋值"))
        all_results[[sheet]]$FDR <- p_sub$FDR
      }
    }
  }
  
  
  # ---------- 4.4 输出 Excel ----------
  wb <- createWorkbook()
  for (sheet in names(all_results)) {
    addWorksheet(wb, sheet)
    writeData(wb, sheet, all_results[[sheet]])
  }
  
  if (length(all_results) > 0) {
    merged_data <- data.frame()
    for (sheet in names(all_results)) {
      df <- all_results[[sheet]]
      df$SheetName <- sheet
      df <- df %>% select(SheetName, everything())
      merged_data <- bind_rows(merged_data, df)
    }
    addWorksheet(wb, "All_Sheets")
    writeData(wb, "All_Sheets", merged_data)
  }
  
  output_file <- paste0(output_prefix, "_subtype_characteristics.xlsx")
  saveWorkbook(wb, output_file, overwrite = TRUE)
  cat("结果已保存为:", output_file, "\n")
}

# ---------- 5. 执行分析 ----------
mat_list <- list(
  mat_all = mat_all,
  mat_act = mat_act,
  mat_act_path = mat_act_path,
  mat_path = mat_path
)
mat_names <- c("Gene", "Actionable", "ActionablePathway", "Pathway")

# K=3
analyze_subtypes(clinical, "K3", mat_list, mat_names, clinical_vars, var_short, file.path(data_dir, "K3"))

# K=4
analyze_subtypes(clinical, "K4", mat_list, mat_names, clinical_vars, var_short, file.path(data_dir, "K4"))

cat("所有分析完成！\n")

#--------绘图（百分比柱状图）------------
# 加载所需包
library(readxl)
library(ggplot2)
library(tidyr)
library(dplyr)
library(stringr)

# 设置工作目录（请根据实际路径修改）
setwd("/Users/liqin/Desktop/for分型")

# 读取Excel文件
file_path <- "K4_subtype_clinical_characteristics.xlsx"
df_raw <- read_excel(file_path, sheet = "All_Sheets")

# 选择需要的列
df <- df_raw %>%
  select(SheetName, Item, Cluster1_Pct, Cluster2_Pct, Cluster3_Pct, Cluster4_Pct, FDR) %>%
  filter(!is.na(Item), Item != "")

# 百分比列转为数值
df <- df %>%
  mutate(across(starts_with("Cluster"), as.numeric))

# 从 SheetName 提取特征名和状态
df <- df %>%
  mutate(
    status = str_extract(SheetName, "HER2_pos$|HER2_neg$"),
    feature = str_replace(SheetName, "_HER2_pos$|_HER2_neg$", ""),
    level = Item
  )

# 转换成长格式（去除FDR避免冲突）
df_long <- df %>%
  select(-FDR) %>%
  pivot_longer(
    cols = starts_with("Cluster"),
    names_to = "Cluster",
    values_to = "Percentage"
  ) %>%
  mutate(Cluster = as.numeric(str_extract(Cluster, "\\d+"))) %>%
  filter(!is.na(Percentage))

# 获取每个特征、状态对应的FDR
fdr_info <- df %>%
  group_by(feature, status) %>%
  summarise(FDR = first(FDR), .groups = "drop")

# 合并FDR
df_long <- df_long %>%
  left_join(fdr_info, by = c("feature", "status"))

# 绘图函数：针对某个特征和某个状态
plot_feature_status <- function(feature_name, status_value) {
  data_sub <- df_long %>% filter(feature == feature_name, status == status_value)
  if (nrow(data_sub) == 0) return(NULL)
  
  fdr_val <- first(data_sub$FDR)
  sig_star <- ifelse(!is.na(fdr_val) && fdr_val < 0.05, "*", "")
  fdr_text <- ifelse(is.na(fdr_val), "NA", paste0("FDR = ", round(fdr_val, 3), sig_star))
  title_text <- paste0(status_value, " ", feature_name, "\n", fdr_text)
  
  p <- ggplot(data_sub, aes(x = factor(Cluster), y = Percentage, fill = level)) +
    geom_col(position = "fill") +
    scale_y_continuous(
      breaks = seq(0, 1, by = 0.25),                # 设置刻度位置
      labels = scales::number_format(accuracy = 0.01)  # 显示两位小数
    ) +
    scale_x_discrete(labels = paste0(1:4)) +
    labs(title = title_text, x = NULL, y = "Percentage", fill = NULL) +
    guides(fill = guide_legend(
      keywidth = unit(0.15, "cm"),
      keyheight = unit(0.15, "cm")
    )) +
    theme_bw(base_size = 8) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 8),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.text = element_text(size = 8),
      legend.title = element_blank(),
      legend.margin = margin(t = -0.3, unit = "cm"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 8)
    )
  return(p)
}
# 所有特征列表
all_features <- unique(df_long$feature)

# 创建输出目录
output_dir <- "Cluster_clinical_plots_K4"
if (!dir.exists(output_dir)) dir.create(output_dir)

# 循环：每个特征 + 每个状态分别保存
for (feat in all_features) {
  for (stat in c("HER2_pos", "HER2_neg")) {
    p <- plot_feature_status(feat, stat)
    if (!is.null(p)) {
      safe_name <- gsub("[^A-Za-z0-9]", "_", paste(feat, stat, sep = "_"))
      file_name <- paste0(safe_name, ".pdf")
      ggsave(
        filename = file.path(output_dir, file_name),
        plot = p,
        width = 1.6,
        height = 1.5,
        device = "pdf"
      )
      cat("已保存：", file_name, "\n")
    }
  }
}

cat("所有图已保存至目录：", output_dir, "\n")
