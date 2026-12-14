library(maftools)
library(ggplot2)
library(RColorBrewer)

setwd("/Users/liqin/Desktop/河肿病理乳腺分型项目R分析")

# ---------- 数据读取 ----------
laml.maf  <- read.csv("TC_oncoplot_2109_actionable_genes_HER2-.csv", quote = "")
laml.clin <- read.csv("TC_clinical_2109-HER2-.csv", quote = "")
laml.cnv  <- read.csv("cnv.csv", head = TRUE)
vc_nonsyn <- c('missense','frameshift','nonsense','splice','inframe',
               'other variants','amplification','deletion')

laml <- read.maf(maf = laml.maf, clinicalData = laml.clin, cnTable = laml.cnv,
                 verbose = FALSE, removeDuplicatedVariants = FALSE,
                 useAll = TRUE, isTCGA = FALSE, vc_nonSyn = vc_nonsyn)

# ---------- BH-FDR 互作函数 ----------
si_BH <- function(maf, genes, pv = c(0.05, 0.01)) {
  samples <- unique(maf@data$Tumor_Sample_Barcode)
  mut <- sapply(genes, function(g) {
    as.integer(samples %in% maf@data$Tumor_Sample_Barcode[maf@data$Hugo_Symbol == g])
  })
  rownames(mut) <- samples
  
  res <- do.call(rbind, lapply(combn(genes, 2, simplify = FALSE), function(pair) {
    g1 <- pair[1]; g2 <- pair[2]
    t <- table(factor(mut[, g1], levels = c(0,1)), factor(mut[, g2], levels = c(0,1)))
    ft <- fisher.test(t)
    
    n00 <- t[1, 1]; n01 <- t[1, 2]; n10 <- t[2, 1]; n11 <- t[2, 2]
    
    data.frame(gene1 = g1, gene2 = g2, 
               n00 = n00, n01 = n01, n10 = n10, n11 = n11,
               OR = as.numeric(ft$estimate),
               CI_low = ft$conf.int[1], CI_high = ft$conf.int[2],
               P_fisher = ft$p.value, Event = ifelse(ft$estimate > 1, "CoOcc", "MExcl"),
               stringsAsFactors = FALSE)
  }))
  
  res$FDR_BH <- p.adjust(res$P_fisher, "BH")
  res$Sig <- ifelse(res$FDR_BH < pv[2], "**", ifelse(res$FDR_BH < pv[1], "*", "ns"))
  res[order(res$FDR_BH), ]
}

# ---------- 运行 ----------
#--all variant--
#All
#genes <- c('PIK3CA','TP53','ERBB2','CDK12','KMT2C','MAP3K1','BRCA2','GATA3','MYC','ZFHX3')
#genes <- c('PAM','RTK/RAS','DDR','TP53','NOTCH','Cellcycle','HIPPO','MYC','WNT','Apoptosis','TGF','NRF2')
#HER2+
#genes <- c('PIK3CA','TP53','ERBB2','CDK12','KMT2C','MAP3K1','BRCA2','GATA3','MYC','ZFHX3')
#genes <- c('RTK/RAS','PAM','DDR','TP53','Cellcycle','NOTCH','MYC','HIPPO','WNT','Apoptosis','TGF','NRF2')
#HER2-
#genes <- c('PIK3CA','TP53','ERBB2','CDK12','KMT2C','MAP3K1','BRCA2','GATA3','MYC','ZFHX3')
#genes <- c('PAM','DDR','RTK/RAS','ERBB2','TP53','Cellcycle','NOTCH','HIPPO','WNT','MYC','Apoptosis','TGF','NRF2')

#--actionable--
#All
#genes <- c('PIK3CA','ERBB2','PTEN','AKT1','BRCA2','ARID1A','NF1','ESR1','MDM2','BRCA1')
#genes <- c('PAM','RTK/RAS','DDR','TP53','Cellcycle','NOTCH')
#HER2+
#genes <- c('PIK3CA','ERBB2','PTEN','AKT1','BRCA2','ARID1A','NF1','ESR1','MDM2','BRCA1')
#genes <- c('ERBB2','PAM','DDR','RTK/RAS','TP53','Cellcycle','NOTCH')
#HER2-
genes <- c('PIK3CA','ERBB2','PTEN','AKT1','BRCA2','ARID1A','NF1','ESR1','MDM2','BRCA1')
#genes <- c('PAM','DDR','RTK/RAS','ERBB2','TP53','Cellcycle','NOTCH')

result <- si_BH(laml, genes)
print(result[, c("gene1","gene2","n00","n01","n10","n11","OR","CI_low","CI_high","P_fisher","FDR_BH","Event","Sig")])
write.csv(result, "somaticInteractions_BH_HER2-_actionablegene.csv", row.names = FALSE)

# ---------- 构建上三角绘图数据 ----------
plot_data <- do.call(rbind, lapply(1:nrow(result), function(i) {
  r <- result[i, ]
  idx1 <- which(genes == r$gene1)
  idx2 <- which(genes == r$gene2)
  if (idx1 < idx2) {
    data.frame(x = r$gene2, y = r$gene1, FDR = r$FDR_BH, Sig = r$Sig, 
               Event = r$Event, stringsAsFactors = FALSE)
  } else if (idx2 < idx1) {
    data.frame(x = r$gene1, y = r$gene2, FDR = r$FDR_BH, Sig = r$Sig, 
               Event = r$Event, stringsAsFactors = FALSE)
  }
}))

plot_data$Sig_plot <- ifelse(plot_data$Sig == "ns", "", plot_data$Sig)

plot_data$x <- factor(plot_data$x, levels = rev(genes))
plot_data$y <- factor(plot_data$y, levels = rev(genes))

# 修正：MExcl = 负值（棕），CoOcc = 正值（青绿）
plot_data$fill_val <- sapply(1:nrow(plot_data), function(i) {
  e <- plot_data$Event[i]
  fdr <- plot_data$FDR[i]
  lf <- -log10(fdr)
  
  if (e == "MExcl") return(-lf)   # MExcl → 负值 → 棕色
  return(lf)                       # CoOcc → 正值 → 青绿
})

# 裁剪到 [-3, 3]
plot_data$fill_val <- pmax(pmin(plot_data$fill_val, 3), -3)

# 生成 BrBG 连续渐变
brbg_pal <- colorRampPalette(brewer.pal(9, "BrBG"))(100)

# ---------- 绘制 ----------
p <- ggplot(plot_data, aes(x = x, y = y)) +
  geom_tile(aes(fill = fill_val), color = "white", linewidth = 0.3) +
  geom_text(aes(label = Sig_plot), color = "black", size = 5, fontface = "bold") +
  scale_fill_gradientn(
    colors = brbg_pal,
    values = scales::rescale(seq(-3, 3, length.out = 100)),
    breaks = c(-3, -2, -1, 0, 1, 2, 3),
    labels = c("Me>3", "2", "1", "0", "1", "2", "Co>3"),  # 负值=Me, 正值=Co
    name = "-log10(FDR)",
    limits = c(-3, 3),
    guide = guide_colorbar(
      barheight = unit(3, "cm"),
      barwidth = unit(0.5, "cm"),
      label.position = "right",
      label.hjust = 0,
      label.vjust = 0.5,
      label.theme = element_text(size = 8, lineheight = 0.9),
      title.position = "top",
      title.theme = element_text(size = 9, face = "bold"),
      ticks = TRUE,
      ticks.colour = "grey30",
      ticks.linewidth = 0.3,
      direction = "vertical",
      draw.ulim = TRUE,
      draw.llim = TRUE
    )
  ) +
  scale_x_discrete(position = "top") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5, 
                               face = "italic", size = 8),
    axis.text.y = element_text(face = "italic", size = 8),
    axis.title = element_blank(), 
    panel.grid = element_blank(),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10),
    legend.position = "right",
    legend.margin = margin(l = 10)
  ) +
  coord_fixed() +
  ggtitle("Somatic Interactions (BH-FDR corrected)")

# 添加显著性标注文本
p <- p + annotate("text", x = Inf, y = -Inf, 
                  label = "*  FDR < 0.05\n** FDR < 0.01", 
                  hjust = 1.1, vjust = -0.5, size = 3.5, color = "grey30")

print(p)

# 导出 PDF
ggsave("somaticInteractions_BH__HER2+_actionablegene.pdf", p, width = 3.5, height = 2.8, dpi = 300)
