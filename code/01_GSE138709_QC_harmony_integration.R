## ============================================================
## Script: 01_GSE138709_QC_harmony_integration.R
## Purpose: Load GSE138709 scRNA-seq (CHOL), per-sample Seurat objects, QC, harmony batch integration, clustering
## NOTE: replace the hard-coded base path '/home/data/t150557/...' with your own data directory before running.
## ============================================================

rm(list=ls())
library(dplyr)
library(Seurat)
library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(cowplot)
library(clustree)
library(ggplot2)
library(ggridges)
library(RColorBrewer)
library(knitr)
library(randomcoloR)

my_palette <-c("#843C39", "#8C6D31", "#FF69B4", "#3182BD", "#CDB5CD",
               "#BD9E39", "#E7BA52", "#31A354", "#E41A1C", "#8B8B00",
               "#9ECAE1", "#AD494A", "#A1D99B", "#C7E9C0", "#99600F",
               "#C3BC3F", "#D6616B", "#3A5FCD", "#1B9E77", "#FDAE6B", 
               "#66A61E", "#F1788D", "#B9D3EE", "#E7969C",'#CDAD00',
               '#CD2626','#CD6090','#CD2990','#B452CD','#FFDEAD','#FF7F00')#https://r-charts.com/colors/
#看单样本情况
f = "GSM4116580_ICC_18_Tumor_UMI.csv.gz"
a = read.csv(paste0("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/GSE138709_RAW/",f),
             header = T,row.names = 1)
if(!file.exists("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/GSE138709_RAW/f.Rdata")){
  #untar("GSE138709_RAW.tar",exdir = "GSE138709_RAW")
  fs = dir("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/GSE138709_RAW/")
  #为了省点内存只做2个样本，去掉[c(2,7)]即做全部样本
  f = lapply(paste0("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/GSE138709_RAW/",fs),
             read.csv,
             row.names = 1) #row.names=1写在lapply的括号里，但是它是read.csv的参数
  fs = stringr::str_split_i(fs,"_",1)
  names(f) = fs
  save(f,file = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/GSE138709_RAW/f.Rdata")
}
load("f.Rdata")
library(Seurat)
scelist = list()
for(i in 1:length(f)){
  scelist[[i]] <- CreateSeuratObject(counts = f[[i]], 
                                     project = names(f)[[i]],
                                     min.cells = 5,
                                     min.features = 300 )
  print(dim(scelist[[i]]))
}
sce.all = merge(scelist[[1]],scelist[-1])
sce.all = JoinLayers(sce.all)

head(sce.all@meta.data)
table(sce.all$orig.ident)

###质控指标
sce.all[["percent.mt"]] <- PercentageFeatureSet(sce.all, pattern = "^MT-")
sce.all[["percent.rp"]] <- PercentageFeatureSet(sce.all, pattern = "^RP[SL]")
sce.all[["percent.hb"]] <- PercentageFeatureSet(sce.all, pattern = "^HB[^(P)]")

head(sce.all@meta.data, 3)
sce.all <- subset(sce.all, subset = percent.mt < 20 & nFeature_RNA <= 6000)
VlnPlot(sce.all, 
        features = c("nFeature_RNA",
                     "nCount_RNA", 
                     "percent.mt",
                     "percent.rp",
                     "percent.hb"),
        ncol = 3,pt.size = 0.5, group.by = "orig.ident")


###降维聚类
ff = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/GSE138709_RAW/obj.Rdata"
library(harmony)
if(!file.exists(ff)){
  sce.all = sce.all %>% 
    NormalizeData() %>%  
    FindVariableFeatures() %>%  
    ScaleData(features = rownames(.)) %>%  
    RunPCA(pc.genes = VariableFeatures(.))  %>%
    RunHarmony("orig.ident") %>%
    FindNeighbors(dims = 1:20, reduction = "harmony") %>% 
    FindClusters(resolution = 2) %>% 
    RunUMAP(dims = 1:20,reduction = "harmony") %>% 
    RunTSNE(dims = 1:20,reduction = "harmony")
  save(sce.all,file = ff)
}
#load(ff)
ElbowPlot(sce.all)
UMAPPlot(sce.all,label = T)
TSNEPlot(sce.all,label = T)




