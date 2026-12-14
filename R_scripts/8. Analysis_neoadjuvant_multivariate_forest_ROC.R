# =============================================================================
# 新辅助疗效多因素回归 + 森林图 + ROC（统一样本集）
# =============================================================================

library(readxl)
library(dplyr)
library(pROC)
library(nricens)
library(openxlsx)
library(logistf)
library(car)
library(ggplot2)

# ---------- 数据读取 ----------
data_dir <- "/Users/liqin/Desktop/for分型"
out_dir <- file.path(data_dir, "logistics")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

clinical <- read_excel(file.path(data_dir, "2109_clinical_all_202606_for logistics.xlsx"), sheet = 1)
clinical$K3 <- as.factor(clinical$K3)
clinical$K4 <- as.factor(clinical$K4)
clinical$Gene_Subtyping <- as.factor(clinical$Gene_Subtyping)

clinical_nat <- clinical %>%
  filter(!is.na(NAT_effect) & NAT_effect %in% c("pCR", "non-pCR")) %>%
  mutate(pCR = ifelse(NAT_effect == "pCR", 1, 0))

clinical_vars <- c("Age onset", "Menopause status", "Stage", "Node_status", "ER2", "PR2", "Ki-672")
clinical_vars <- clinical_vars[clinical_vars %in% names(clinical_nat)]
for (v in clinical_vars) clinical_nat[[v]] <- as.factor(clinical_nat[[v]])

clinical_nat$HER2_group <- ifelse(grepl("pos", clinical_nat$HER2_status, ignore.case = TRUE), "HER2+", "HER2-")

# ---------- 辅助函数 ----------
quote_var <- function(x) paste0("`", x, "`")

univariate_logistic <- function(df, vars) {
  res <- data.frame()
  for (v in vars) {
    f <- as.formula(paste("pCR ~", quote_var(v)))
    fit <- tryCatch(glm(f, data = df, family = binomial), error = function(e) NULL)
    if (!is.null(fit) && length(coef(fit)) > 1) {
      s <- summary(fit)$coefficients
      if (nrow(s) > 1) {
        ci <- tryCatch(exp(confint(fit)[2, ]), error = function(e) c(NA, NA))
        res <- rbind(res, data.frame(Variable = v, OR = exp(s[2,1]), 
                                     CI_lower = ci[1], CI_upper = ci[2], 
                                     P_value = s[2,4]))
      }
    }
  }
  return(res)
}

# 拟合模型（返回预测值和系数）
fit_model <- function(df, vars, cluster = NULL, use_firth = FALSE) {
  if (is.null(cluster)) {
    formula <- as.formula(paste("pCR ~", paste(sapply(vars, quote_var), collapse = " + ")))
  } else {
    var_terms <- paste(sapply(vars, quote_var), collapse = " + ")
    formula <- as.formula(paste("pCR ~", paste(var_terms, quote_var(cluster), sep = " + ")))
  }
  
  if (use_firth) {
    fit <- logistf(formula, data = df, pl = TRUE)
    pred <- predict(fit, type = "response")
    coef_df <- data.frame(
      Variable = names(coef(fit)),
      OR = round(exp(coef(fit)), 3),
      CI_lower = round(exp(confint(fit)[,1]), 3),
      CI_upper = round(exp(confint(fit)[,2]), 3),
      P_value = round(1 - pchisq(fit$prob, 1), 4)
    )
    coef_df <- coef_df[coef_df$Variable != "(Intercept)", ]
  } else {
    fit <- glm(formula, data = df, family = binomial)
    pred <- predict(fit, type = "response")
    coef_df <- data.frame(
      Variable = names(coef(fit)),
      OR = round(exp(coef(fit)), 3),
      CI_lower = round(exp(confint(fit))[,1], 3),
      CI_upper = round(exp(confint(fit))[,2], 3),
      P_value = round(summary(fit)$coefficients[,4], 4)
    )
    coef_df <- coef_df[coef_df$Variable != "(Intercept)", ]
  }
  return(list(pred = pred, coef = coef_df, fit = fit))
}

# 增量价值计算
calc_incremental <- function(truth, pred_base, pred_new) {
  roc_base <- roc(truth, pred_base, quiet = TRUE)
  roc_new <- roc(truth, pred_new, quiet = TRUE)
  auc_base <- auc(roc_base)
  auc_new <- auc(roc_new)
  auc_diff <- roc.test(roc_base, roc_new, method = "delong")
  auc_ci <- ci.auc(roc_new)
  
  nri <- tryCatch({
    x <- nribin(event = truth, p.std = pred_base, p.new = pred_new,
                cut = c(0.2, 0.8), niter = 100, updown = "category")
    if (!is.null(x$nri)) {
      est <- x$nri[1, "Estimate"]
      low <- x$nri[1, "Lower"]
      up <- x$nri[1, "Upper"]
      p <- ifelse(!is.null(x$p.value), x$p.value, NA)
      data.frame(est = est, low = low, up = up, p = p)
    } else NULL
  }, error = function(e) NULL)
  
  if (!is.null(nri)) {
    nri_ci <- paste0(round(nri$est,3), " (", round(nri$low,3), "-", round(nri$up,3), ")")
    nri_sig <- if (!is.na(nri$p)) { ifelse(nri$p < 0.05, "Yes", "No") } else { ifelse(nri$low > 0 || nri$up < 0, "Yes", "No") }
  } else {
    nri_ci <- NA; nri_sig <- NA
  }
  
  idi_res <- tryCatch({
    idi_point <- mean(pred_new[truth == 1]) - mean(pred_base[truth == 1]) -
      (mean(pred_new[truth == 0]) - mean(pred_base[truth == 0]))
    set.seed(1234)
    boot_idi <- replicate(1000, {
      idx <- sample(1:length(truth), replace = TRUE)
      y <- truth[idx]
      pb <- pred_base[idx]
      pn <- pred_new[idx]
      if (sum(y) == 0 || sum(y) == length(y)) return(NA)
      (mean(pn[y==1]) - mean(pb[y==1])) - (mean(pn[y==0]) - mean(pb[y==0]))
    })
    boot_idi <- boot_idi[!is.na(boot_idi)]
    if (length(boot_idi) >= 10) {
      idi <- idi_point
      low <- quantile(boot_idi, 0.025)
      up <- quantile(boot_idi, 0.975)
      p <- 2 * min(mean(boot_idi <= idi_point), mean(boot_idi >= idi_point))
      p <- min(p, 1)
      list(idi = idi, low = low, up = up, p = p)
    } else NULL
  }, error = function(e) NULL)
  
  if (!is.null(idi_res)) {
    idi_ci <- paste0(round(idi_res$idi,3), " (", round(idi_res$low,3), "-", round(idi_res$up,3), ")")
    idi_p <- idi_res$p
  } else {
    idi_ci <- NA; idi_p <- NA
  }
  
  return(list(
    auc_base = auc_base,
    auc_new = auc_new,
    auc_p = auc_diff$p.value,
    c_index_ci = paste0(round(auc_new,3), " (", round(auc_ci[1],3), "-", round(auc_ci[3],3), ")"),
    nri_ci = nri_ci,
    nri_sig = nri_sig,
    idi_ci = idi_ci,
    idi_p = idi_p
  ))
}

# ---------- 主循环 ----------
summary_table <- data.frame()
logistic_all <- data.frame()
vif_all <- data.frame()
uni_her2minus <- data.frame()
all_preds <- list()

cohorts <- c("HER2+", "HER2-")
clusters <- c("K3", "K4", "Gene_Subtyping")

for (cohort in cohorts) {
  df_cohort <- clinical_nat %>% filter(HER2_group == cohort)
  
  # ---- 统一样本集：临床变量 + 所有分型变量均完整 ----
  all_vars <- c("pCR", clinical_vars, "K3", "K4", "Gene_Subtyping")
  df_common <- df_cohort[complete.cases(df_cohort[, all_vars]), ]
  if (nrow(df_common) < 20) next
  truth <- df_common$pCR
  
  # 确定变量和是否使用 Firth
  if (cohort == "HER2+") {
    vars_in <- clinical_vars
    use_firth <- FALSE
  } else {
    # 单因素分析（基于统一样本集）
    uni_res <- univariate_logistic(df_common, clinical_vars)
    uni_her2minus <- uni_res
    cat("\nHER2- 单因素结果（基于统一样本集）:\n"); print(uni_res)
    sig_default <- uni_res$Variable[uni_res$P_value < 0.1]
    if (length(sig_default) == 0) sig_default <- "Node_status"
    cat("\n默认变量:", paste(sig_default, collapse=", "), "\n")
    user_input <- readline("请输入多因素变量（逗号分隔），直接回车使用默认: ")
    if (user_input == "") {
      vars_in <- sig_default
    } else {
      vars_in <- trimws(unlist(strsplit(user_input, ",")))
      vars_in <- intersect(vars_in, clinical_vars)
      if (length(vars_in) == 0) vars_in <- sig_default
    }
    cat("最终变量:", paste(vars_in, collapse=", "), "\n")
    use_firth <- TRUE
  }
  
  # ---- 临床模型（基线） ----
  clinical_res <- fit_model(df_common, vars_in, cluster = NULL, use_firth)
  pred_clinical <- clinical_res$pred
  all_preds[[paste0(cohort, "_Clinical")]] <- list(pred = pred_clinical, truth = truth, name = "Clinical")
  clinical_coef <- clinical_res$coef
  if (nrow(clinical_coef) > 0) {
    clinical_coef$Cohort <- cohort
    clinical_coef$Cluster <- "Clinical"
    logistic_all <- rbind(logistic_all, clinical_coef)
  }
  
  # ---- 分型模型 ----
  for (cl in clusters) {
    cat("\n---", cohort, cl, "---\n")
    # 分型变量已在 df_common 中存在且为因子
    model_res <- fit_model(df_common, vars_in, cluster = cl, use_firth)
    pred_new <- model_res$pred
    all_preds[[paste0(cohort, "_", cl)]] <- list(pred = pred_new, truth = truth, name = cl)
    
    # 增量价值
    inc <- calc_incremental(truth, pred_clinical, pred_new)
    
    summary_table <- rbind(summary_table, data.frame(
      Cohort = cohort,
      Cluster = cl,
      C_index_CI = inc$c_index_ci,
      AUC_delta = round(inc$auc_new - inc$auc_base, 3),
      AUC_p = inc$auc_p,
      NRI_CI = inc$nri_ci,
      NRI_sig = inc$nri_sig,
      IDI_CI = inc$idi_ci,
      IDI_p = inc$idi_p
    ))
    
    coef_df <- model_res$coef
    if (nrow(coef_df) > 0) {
      coef_df$Cohort <- cohort
      coef_df$Cluster <- cl
      logistic_all <- rbind(logistic_all, coef_df)
    }
    
    # VIF（仅标准 logistic）
    if (!use_firth) {
      tryCatch({
        v <- vif(model_res$fit)
        if (is.matrix(v)) {
          vif_df <- data.frame(Variable = rownames(v), GVIF = v[, "GVIF"],
                               Df = v[, "Df"], GVIF_adjusted = v[, "GVIF^(1/(2*Df))"])
        } else {
          vif_df <- data.frame(Variable = names(v), GVIF = v, Df = 1, GVIF_adjusted = sqrt(v))
        }
        vif_df$High_VIF <- ifelse(vif_df$GVIF_adjusted > 5, ">5", ifelse(vif_df$GVIF_adjusted > 10, ">10", "OK"))
        vif_df$Cohort <- cohort
        vif_df$Cluster <- cl
        vif_all <- rbind(vif_all, vif_df)
      }, error = function(e) NULL)
    }
  }
}

# ---------- 输出 Excel ----------
wb <- createWorkbook()
addWorksheet(wb, "Incremental_Value"); writeData(wb, "Incremental_Value", summary_table)
if (nrow(uni_her2minus) > 0) { addWorksheet(wb, "Univariate_HER2minus"); writeData(wb, "Univariate_HER2minus", uni_her2minus) }
if (nrow(logistic_all) > 0) { addWorksheet(wb, "Logistic_Regression"); writeData(wb, "Logistic_Regression", logistic_all) }
if (nrow(vif_all) > 0) { addWorksheet(wb, "VIF_Diagnostic"); writeData(wb, "VIF_Diagnostic", vif_all) }
notes <- data.frame(Note = c("HER2+ 标准logistic", "HER2- Firth"), 
                    Details = c(paste("变量:", paste(clinical_vars, collapse=",")), paste("筛选变量:", paste(unique(vars_in), collapse=","))))
addWorksheet(wb, "Notes"); writeData(wb, "Notes", notes)
excel_file <- file.path(out_dir, "NAT_prediction_optimized.xlsx")
saveWorkbook(wb, excel_file, overwrite = TRUE)
cat("Excel 已保存:", excel_file, "\n")

# ---------- 森林图 ----------
# ---------- 可调整参数 ----------
plot_width <- 3          # 输出宽度（英寸）
base_font_size <- 8      # 基础字号
height_per_var <- 0.15   # 每个变量占用的高度（英寸）
min_height <- 1.5          # 最小高度

for (i in 1:nrow(combinations)) {
  cohort_i <- combinations$Cohort[i]
  cluster_i <- combinations$Cluster[i]
  
  df_sub <- logistic_df %>%
    filter(Cohort == cohort_i, Cluster == cluster_i)
  
  # 按原始顺序固定变量因子水平
  df_sub$Variable_clean <- factor(df_sub$Variable_clean,
                                  levels = unique(df_sub$Variable_clean))
  
  # 计算显著性星号
  df_sub$sig_star <- ifelse(df_sub$P_value < 0.001, "***",
                            ifelse(df_sub$P_value < 0.01, "**",
                                   ifelse(df_sub$P_value < 0.05, "*", "")))
  
  # 绘制森林图
  p <- ggplot(df_sub, aes(x = Variable_clean, y = OR)) +
    geom_pointrange(aes(ymin = CI_lower, ymax = CI_upper),
                    color = "steelblue", size = 0.3) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
    coord_flip() +
    scale_y_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10),
                  labels = scales::number_format(accuracy = 0.1)) +
    labs(
      title = paste(cohort_i, "-", cluster_i),
      x = NULL,
      y = "Odds Ratio (95% CI)"
    ) +
    theme_minimal(base_size = base_font_size) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = base_font_size),
      axis.text.x = element_text(size = base_font_size),
      axis.title.x = element_text(size = base_font_size),
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_font_size + 1),
      panel.border = element_rect(fill = NA, color = "black", size = 0.5)
    ) +
    # 添加星号标注（放置在右侧空白处）
    geom_text(aes(x = Variable_clean,
                  y = max(CI_upper, na.rm = TRUE) * 1.5,
                  label = sig_star),
              size = base_font_size / 2, hjust = 0, vjust = 0.5, color = "black")
  
  # 动态计算输出高度
  n_vars <- nrow(df_sub)
  plot_height <- max(min_height, n_vars * height_per_var)
  
  # 保存 PDF
  pdf_file <- file.path(fig_dir, paste0("Forest_", cohort_i, "_", cluster_i, ".pdf"))
  ggsave(pdf_file, p, width = plot_width, height = plot_height)
  cat("森林图已保存:", pdf_file, "\n")
}

# ---------- ROC 曲线（修复正则匹配） ----------
plot_roc <- function(cohort_name) {
  all_keys <- names(all_preds)
  keys <- all_keys[startsWith(all_keys, paste0(cohort_name, "_"))]
  if (length(keys) == 0) {
    cat("警告：", cohort_name, "没有找到任何模型预测值，跳过 ROC\n")
    return(NULL)
  }
  
  clinical_key <- keys[grep("Clinical", keys, fixed = TRUE)]
  if (length(clinical_key) == 0) {
    cat("警告：", cohort_name, "未找到 Clinical 模型，将使用第一个分型模型作为基线（不推荐）\n")
    non_clinical <- setdiff(keys, clinical_key)
    if (length(non_clinical) == 0) return(NULL)
    clinical_key <- non_clinical[1]
    baseline_name <- "Baseline (first subtype)"
  } else {
    clinical_key <- clinical_key[1]
    baseline_name <- "Clinical"
  }
  
  roc_list <- list()
  p_clin <- all_preds[[clinical_key]]
  roc_list[[baseline_name]] <- roc(p_clin$truth, p_clin$pred, quiet = TRUE)
  
  other_keys <- setdiff(keys, clinical_key)
  for (k in other_keys) {
    p <- all_preds[[k]]
    roc_list[[p$name]] <- roc(p$truth, p$pred, quiet = TRUE)
  }
  
  if (length(roc_list) < 2) {
    cat("警告：", cohort_name, "只有基线模型，无法绘制比较 ROC\n")
    return(NULL)
  }
  
  gg <- ggroc(roc_list, legacy.axes = TRUE) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    labs(title = paste(cohort_name, "- ROC Curves"), x = "1 - Specificity", y = "Sensitivity") +
    theme_minimal(base_size = 8) +   # 全局基础字号 8pt
    theme(legend.position = "bottom",
          legend.title = element_blank(),
          panel.border = element_rect(fill = NA, color = "black", size = 0.5),
          legend.text = element_text(size = 8),      # 图例文字 8pt
          axis.title = element_text(size = 8),       # 坐标轴标题 8pt
          axis.text = element_text(size = 8),        # 坐标轴刻度 8pt
          plot.title = element_text(size = 8, hjust = 0.5)) +  # 主标题 8pt
    scale_color_brewer(palette = "Set1") + coord_equal()
  
  auc_text <- sapply(names(roc_list), function(nm) {
    a <- round(auc(roc_list[[nm]]), 3)
    ci <- round(ci.auc(roc_list[[nm]]), 3)
    paste0(nm, ": AUC = ", a, " (", ci[1], "-", ci[3], ")")
  })
  ypos <- seq(0.05, by = -0.06, length.out = length(auc_text))
  for (i in seq_along(auc_text)) {
    gg <- gg + annotate("text", x = 0.02, y = ypos[i], label = auc_text[i],
                        hjust = 0, size = 8 / .pt, color = "black")  # 8pt
  }
  return(gg)
}

for (cohort in c("HER2+", "HER2-")) {
  p <- plot_roc(cohort)
  if (!is.null(p)) {
    pdf(file.path(out_dir, paste0("ROC_", cohort, ".pdf")), width = 3, height = 3)
    print(p)
    dev.off()
    cat("ROC 已保存:", file.path(out_dir, paste0("ROC_", cohort, ".pdf")), "\n")
  } else {
    cat("警告：", cohort, "ROC 未生成，请检查 all_preds 内容。\n")
  }
}

cat("全部完成。输出目录:", out_dir, "\n")
