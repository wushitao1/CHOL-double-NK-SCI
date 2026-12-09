## ============================================================
## Script: 07_CellPhoneDB_visualization.R
## Purpose: CellPhoneDB result visualization: ktplots heatmaps, dotplots, chord diagrams (primary and adjacent)
## NOTE: replace the hard-coded base path '/home/data/t150557/...' with your own data directory before running.
## ============================================================

#####单细胞高级分析
#linux进行pyscenic 和cellphonedb

#cellphoneDB可视化

cell_color <- c(
  'CD3+ Central Memory CD8+ T Cell' = "#1B9E77", 
  'CD4- CD8- NKT' = "#D95F02", 
  'CD4+ CD8+ Naive T' = "#7570B3",
  'CD4+ CD8+ NKT' = "#E7298A",
  'CD4+ Naive T' = "#66A61E",
  'CD4+ TM' = "#E6AB02",
  'CD8+ Effector memory T' = "#A6761D",
  'CD8+ NK' = "#666666",
  'CD8+ NKT' ="#F3BDA5",
  'CD8+ Resident Memory T'="#D8B4E2",
  'CD8+ TM'="#1f77b4",
  'High-grade malignancy'="#5FC8D1",
  'Intermediate-grade malignancy'="#F89CAE",
  'Low-grade malignancy'="#d62728"
)
#adjacent
library(ktplots)
pvalsT <- read.delim("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/primary/statistical_analysis_pvalues_03_19_2025_143246.txt", check.names = FALSE)
meansT <- read.delim("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/primary/statistical_analysis_means_03_19_2025_143246.txt", check.names = FALSE)

plot_cpdb_heatmap(pvals = pvalsT, cellheight = 30, cellwidth = 30)

plot_cpdb_heatmap(pvals = pvalsT, cellheight = 30, cellwidth = 30, symmetrical = FALSE)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/primary/可视化/heatmap_t.pdf',height = 12,width = 12)


#构建cellphonedb scexpriment对象
library(SingleCellExperiment)
# 构建 SingleCellExperiment 对象
sce.dat <- SingleCellExperiment(
  assays = list(counts = rna_data_Adjacent), # 输入表达矩阵
  colData = treat_Adjacent_meta                         # 输入元数据
)
save(sce.dat,file='/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/SingleCellExperiment-adjacent.rda')

tumor.dat <- SingleCellExperiment(
  assays = list(counts = rna_data_Tumor), # 输入表达矩阵
  colData = treat_Tumor_meta                         # 输入元数据
)
save(tumor.dat,file='/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/primary/SingleCellExperiment-adjacent.rda')
table(tumor.dat$cell_type)


plot_cpdb(scdata=tumor.dat,cell_type1=".",cell_type2='High-grade malignancy',
          celltype_key="annotation",
          means=meansT,pvals=pvalsT,
)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/primary/可视化/dotplot02_all_t.pdf',height = 18,width = 20)
plot_cpdb(scdata=tumor.dat,cell_type1="CD4- CD8- NKT",cell_type2='High-grade malignancy|Intermediate-grade malignancy|Low-grade malignancy',
          celltype_key='annotation',default_style=T,
          means=meansT,pvals=pvalsT)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/primary/可视化/dotplot01_t.pdf',height = 12,width = 12)

#和弦图
deconT<-read.delim("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/statistical_analysis_deconvoluted_03_19_2025_142553.txt", check.names = FALSE)
library(ktplots)
plot_cpdb3(cell_type1 = "CD4- CD8- NKT", cell_type2 = 'High-grade malignancy|Intermediate-grade malignancy|Low-grade malignancy',
                scdata = tumor.dat,
                means = meansT,
                pvals = pvalsT,celltype_key = 'annotation',
                deconvoluted = deconT,
                keep_significant_only = TRUE,
                standard_scale = TRUE,
                remove_self = TRUE
)
plot_cpdb4(
  interaction = 'HBEGF-ERBB2', # 新的参数
  cell_type1 = "CD4- CD8- NKT", cell_type2 = '.',
  scdata = tumor.dat,
  celltype_key = 'annotation',
  means = meansT,
  pvals = pvalsT,
  deconvoluted = deconT,
  keep_significant_only = TRUE,
  standard_scale = TRUE,
)


#adjacent
library(ktplots)
pvals <- read.delim("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/statistical_analysis_pvalues_03_19_2025_142553.txt", check.names = FALSE)
means <- read.delim("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/statistical_analysis_means_03_19_2025_142553.txt", check.names = FALSE)
#decon = pd.read_csv("deconvoluted.txt", sep="\t")#deconvoluted is only used for plot_cpdb2/3/4
# I've provided an example datasets
#data(cpdb_output_stat) # ran with CellPhoneDB statistical analysis mode
#data(cpdb_output_degs) # ran with CellPhoneDB degs analysis mode
plot_cpdb_heatmap(pvals = pvals, cellheight = 30, cellwidth = 30)

plot_cpdb_heatmap(pvals = pvals, cellheight = 30, cellwidth = 30, symmetrical = FALSE)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/可视化/heatmap_ad.pdf',height = 12,width = 12)

plot_cpdb(scdata=sce.dat,cell_type1=".",cell_type2='High-grade malignancy',
          celltype_key="annotation",
          means=means,pvals=pvals,
)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/可视化/dotplot02_all_AD.pdf',height = 18,width = 20)
plot_cpdb(scdata=sce.dat,cell_type1="CD4- CD8- NKT",cell_type2='High-grade malignancy|Intermediate-grade malignancy|Low-grade malignancy',
          celltype_key='annotation',default_style=T,
          means=means,pvals=pvals)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/可视化/dotplot01_AD.pdf',height = 12,width = 12)

decon<-read.delim('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/statistical_analysis_deconvoluted_03_19_2025_142553.txt', check.names = FALSE)
plot_cpdb3(cell_type1 = "CD4- CD8- NKT", cell_type2 = 'High-grade malignancy|Intermediate-grade malignancy|Low-grade malignancy',
           scdata = sce.dat,
           means = means,
           pvals = pvals,celltype_key = 'annotation',
           deconvoluted = decon,
           keep_significant_only = TRUE,
           standard_scale = TRUE,
           remove_self = TRUE
)


plot_cpdb4(
  interaction = 'HBEGF-ERBB2', # 新的参数
  cell_type1 = "CD4- CD8- NKT", cell_type2 = '.',
  scdata = sce.dat,
  celltype_key = 'annotation',
  means = means,
  pvals = pvals,
  deconvoluted = decon,
  keep_significant_only = TRUE,
  standard_scale = TRUE,
)

#pyscenic可视化
library(tidyverse)
library(tinyarray)
library(data.table) 
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(remotes)
#构建矩阵
library(SCENIC)
library(SeuratExtend)
#加载seurat注释信息
sce<-sce



scenic_loom_path <- file.path("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/pyscenic/sce_SCENIC.loom")
#检查列名是否一致，并纠正
seu_cells <- colnames(sce)
library(SCopeLoomR)
loom <- open_loom(scenic_loom_path)
loom_cells <- get_cell_ids(loom)  # 或使用 colnames(loom$matrix)
# 检查名称是否一致
identical(seu_cells, loom_cells)  # 应返回 TRUE
colnames(sce) <- loom_cells
sce <- ImportPyscenicLoom(scenic_loom_path, seu = sce)
# Viewing the outputs
tf_auc <- sce@misc$SCENIC$RegulonsAUC
head(tf_auc, 4:5)

tf_gene_list <- sce@misc$SCENIC$Regulons
head(tf_gene_list, 5)

#查看CEBPB(+)
tf_gene_list$`CEBPB(+)`
#Identifying Top Activated TFs in Each Cluster
tf_zscore <- CalcStats(tf_auc, f = sce$cell_type, order = "p", n = 10, t = TRUE)
Heatmap(tf_zscore, lab_fill = "zscore") #FOXM1 MYBL2
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/pyscenic/可视化/TF-heatmap_aLL.pdf',height = 15,width = 18)
#Since we have imported SCENIC results into the “TF” assay, we can easily access the corresponding AUCell values by prefixing “tf_” to the TF name:
DimPlot2(
  sce,
  features = c("FOXM1(+)", "tf_FOXM1(+)"),  # Gene expression and AUCell values for CEBPB
  cols = list("FOXM1(+)" = "D", "tf_FOXM1" = "D"),  # Ensure the color scale is applied correctly
  theme = NoAxes(),
  assay = "TF"  # Explicitly use the 'TF' assay for SCENIC data
)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/pyscenic/可视化/TF-Dimplot-FOXM1.pdf',height = 15,width = 15)

DimPlot2(
  sce,
  features = c("MYBL2(+)", "tf_MYBL2(+)"),  # Gene expression and AUCell values for CEBPB
  cols = list("MYBL2(+)" = "D", "tf_MYBL2" = "D"),  # Ensure the color scale is applied correctly
  theme = NoAxes(),
  assay = "TF"  # Explicitly use the 'TF' assay for SCENIC data
)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/pyscenic/可视化/TF-Dimplot-MYBL2.pdf',height = 15,width = 15)

DimPlot(sce,reduction = NULL,group.by = 'cell_type',split.by = 'Sample',label = TRUE)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/pyscenic/可视化/TF-Dimplot-对照.pdf',height = 18,width = 18)
# 提取 "MYC" 转录因子的 AUCell 活性分数
sce[["TF"]]@data["FOXM1(+)",]

# Setting the default assay to "TF" for easier access to regulon activity
DefaultAssay(sce) <- "TF"

Idents(sce)<-'Sample'
# Creating a waterfall plot to compare regulon activity between monocytes and CD8 T cells
WaterfallPlot(
  sce,
  features = rownames(sce),  # Using all available TFs in the "TF" assay
  ident.1 = "Adjacent",      # First group of cells
  ident.2 = "Tumor",     # Second group of cells
  exp.transform = FALSE,      # Disable transformation of expression data
  top.n = 20                  # Display the top 20 most differentially active TFs
)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/pyscenic/可视化/Waterplot.pdf',height = 15,width = 15)














