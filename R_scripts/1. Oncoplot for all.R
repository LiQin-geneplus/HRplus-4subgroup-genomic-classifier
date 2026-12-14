#follow生信宝典中的内容所做
library(maftools)
library(RColorBrewer)
setwd("/Users/liqin/Desktop/for分型")
laml.maf = read.csv("TC_oncoplot_2109_actionable_genes_HER2-.csv",quote = "")
laml.clin = read.csv("TC_clinical_2109_HER2-.csv",quote = "")

vc_nonsyn = c('missense',
              'frameshift',
              'nonsense',
              'splice',
              'inframe',
              'other variants',
              'amplification',
              'deletion'
              )
print(vc_nonsyn)

laml.cnv = read.csv("cnv.csv",head=TRUE)
head(laml.cnv)

laml = read.maf(maf = laml.maf, clinicalData = laml.clin, cnTable = laml.cnv, verbose = FALSE,
                removeDuplicatedVariants = FALSE, useAll =  TRUE, isTCGA = FALSE, vc_nonSyn =vc_nonsyn)



#shows sample summary 
getSampleSummary(laml)
#shows gene summary
getGeneSummary(laml)
#Shows all fields in MAF
getFields(laml)
#get clinical data associated with samples
getClinicalData(laml)

#========定义突变颜色===========
vc_cols <- c("#00A19C","#2b90d9","#B8860B","#BDB76B","#F6B352","#2166AC","#D81159","#005883","#92499E","#EBADCD","#A4CEEC","#A65628","#6495ED","#BED9ED","#003B6F","#005883","#9370DB","#660033","#00A19C","#778899","#A4CEEC","#005883")
names(vc_cols) = c('missense',
                   'frameshift',
                   'nonsense',
                   'splice',
                   'inframe',
                   'other variants',
                   'amplification',
                   'deletion',
              'Multi_Hit'
)
print(vc_cols)#查看变异类型对应的颜色：

#========定义临床信息颜色===========
annotation = getClinicalData(laml)

#HER2Color  <- c("#D81159","#2166AC")
#names(HER2Color) <- c("HER2+","HER2-")
#PathologyColor  <- c("#D81159","#2166AC","#6495ED","#00A19C","#EBADCD","#ED90C5","white")
#names(PathologyColor) <- c("IDC","IDC + DCIS","IDC + others","ILC","DCIS +- IDC","Others","White")
#IHCColor  <- c("#D81159","#A4CEEC","#003B6F","white")
#names(IHCColor) <- c("LumA","LumB-HER2-","LumB-HER2+","White")
#AgeColor <- c("#EEE9E9","#A4CEEC","white")
#names(AgeColor) <- c("<=40",">40","White")
#MenopausalColor <- c("#EEE9E9","#ED90C5","gray","white")
#names(MenopausalColor) <- c("pre","post","NA","White")
#NodeColor <- c("#EEE9E9","#2990CC","gray","white")
#names(NodeColor) <- c("neg","pos","NA","White")
#StageColor <- c("#A4CEEC","#2990CC","#2166AC","#003B6F","white")
#names(StageColor) <- c("0-I","II","III","IV","White")
ClusterColor <- c("#D81159","white","#2166AC","white","#6495ED","white","#00A19C")
names(ClusterColor) <- c("1","white1","2","white2","3","white3","4")

annocolors = list(
  #  HER2 = HER2Color,
  #  Pathology = PathologyColor,
  #  IHC = IHCColor,
  #  Age = AgeColor,
  #  Menopausal = MenopausalColor,
  #  Node = NodeColor,
  #  Node = NodeColor#，
  Cluster = ClusterColor
                  )
                 
#========绘图===========
#gene_defined <- c('DDR','ARID1A','MDM2','ESR1','EGFR','NF1','CDK4','CDKN2A','FGFR2','Others')
#GeneOrder <- c('DDR','ARID1A','MDM2','ESR1','EGFR','NF1','CDK4','CDKN2A','FGFR2','Others')

#gene_defined <- c('PIK3CA','TP53','KMT2C','MAP3K1','BRCA2','GATA3','ZFHX3','PTEN','ARID1A','FAT1','LRP1B','AKT1','FAT2','CDH1','KMT2D','qweasd','ERBB2amp','CDK12amp','MYCamp','CCND1amp','FGFR1amp')
#GeneOrder <- c('PIK3CA','TP53','KMT2C','MAP3K1','BRCA2','GATA3','ZFHX3','PTEN','ARID1A','FAT1','LRP1B','AKT1','FAT2','CDH1','KMT2D','qweasd','ERBB2amp','CDK12amp','MYCamp','CCND1amp','FGFR1amp')

#gene_defined <- c('PAM','RTK/RAS','DDR','TP53','Cellcycle','NOTCH')
#GeneOrder <- c('PAM','RTK/RAS','DDR','TP53','Cellcycle','NOTCH')

#HER2+
#gene_defined <- c('ERBB2','PIK3CA','NF1','ARID1A','BRCA2','MDM2','PTEN','ZABCD285','aTP53','aCDK12','aMYC','aSPOP','aKMT2C')
#GeneOrder <- c('ERBB2','PIK3CA','NF1','ARID1A','BRCA2','MDM2','PTEN','ZABCD285','aTP53','aMAP3K1','aMYC','aSPOP','aKMT2C')

#HER2-
gene_defined <- c('PIK3CA','AKT1','PTEN','BRCA2','ARID1A','BC2026012703','aTP53','aKMT2C','aMAP3K1','aGATA3','aCCND1')
GeneOrder <- c('PIK3CA','AKT1','PTEN','BRCA2','ARID1A','BC2026012703','aTP53','aKMT2C','aMAP3K1','aGATA3','aCCND1')

# 1. 获取临床 Cluster
clin <- laml.clin   # 或 getClinicalData(laml)
cluster_vec <- clin$Cluster[match(samples, clin$Tumor_Sample_Barcode)]
cluster_vec[is.na(cluster_vec)] <- "NA"
cluster_factor <- factor(cluster_vec, levels = c("1","white1","2","white2","3","white3","4"))

# 2. 构建突变状态（使用原始 MAF，已在上方完成）
# ======== 使用原始 MAF 数据框生成突变状态 ========
# 原始数据框已经读入为 laml.maf（在您的代码开头）
# 注意：laml.maf 中的样本 ID 列是 "Tumor_Sample_Barcode"
raw_maf <- laml.maf

# 获取临床样本列表（来自 laml.clin 或 getClinicalData）
samples <- laml.clin$Tumor_Sample_Barcode   # 或者 getClinicalData(laml)$Tumor_Sample_Barcode

# 构建突变状态矩阵（0/1），基于原始 MAF
mut_status <- data.frame(row.names = samples)
for (gene in gene_defined) {
  mutated_samples <- unique(raw_maf[raw_maf$Hugo_Symbol == gene, "Tumor_Sample_Barcode"])
  mut_status[[gene]] <- as.integer(samples %in% mutated_samples)
}

# 检查每列突变样本数
colSums(mut_status)  # 应该看到非零数字

# 3. 排序
order_args <- list(cluster_factor)
for (gene in gene_defined) {
  order_args <- c(order_args, list(-mut_status[[gene]]))
}
sample_order_idx <- do.call(order, order_args)
sample_order_names <- samples[sample_order_idx]

# 4. 检查前 20 个样本顺序
head(data.frame(
  Sample = sample_order_names[1:20],
  Cluster = cluster_vec[sample_order_idx][1:20],
  ERBB2 = mut_status[sample_order_idx, "ERBB2"][1:20],
  aTP53 = mut_status[sample_order_idx, "aTP53"][1:20]
))

# 5. 绘图
oncoplot(maf = laml, 
         colors = vc_cols,
         clinicalFeatures = c("Cluster"),
         annotationOrder = c("1","2","3","4"),
         sortByAnnotation = FALSE,
         sampleOrder = sample_order_names,
         genes = gene_defined,
         keepGeneOrder = TRUE,
         GeneOrderSort = FALSE,
         annotationColor = annocolors,
         anno_height = 0.5,
         legend_height = 7,
         bgCol = "white",
         fontSize = 0.7,
         legendFontSize = 1,
         annotationFontSize = 1,
         removeNonMutated = FALSE,
         drawBox = FALSE,
         sepwd_genes = 1
)

#dev.off()
