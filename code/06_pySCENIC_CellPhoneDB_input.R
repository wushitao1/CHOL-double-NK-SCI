## ============================================================
## Script: 06_pySCENIC_CellPhoneDB_input.R
## Purpose: Merge epithelial + T/NK; export count matrix and cellInfo for pySCENIC; CellPhoneDB input files (primary/adjacent)
## NOTE: replace the hard-coded base path '/home/data/t150557/...' with your own data directory before running.
## ============================================================

###构建t/nk细胞与上皮细胞 细胞交互的cellphoneDB和pyscenic 矩阵
#提取Epi数据
Epi
Epi$cell_type<-Epi$infercnv_type
#提取T/nk矩阵
#T_NK<-readRDS('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/T-NK注释/T_NK.RDS')

#iCAF@meta.data
T_NK$cell_type<-T_NK$cell_type2
####
colnames(T_NK@meta.data)
colnames(Epi@meta.data)
liuzhe<-c("orig.ident" ,"nFeature_RNA","nCount_RNA","seurat_clusters","cell_type","Sample","sample_id","Sex","Grade","Grade2","TNM")


T_NK_meta <- T_NK@meta.data[, liuzhe, drop = FALSE]
T_NK@meta.data<-T_NK_meta

Epi_meta<-Epi@meta.data[, liuzhe, drop = FALSE]
Epi@meta.data<-Epi_meta

class(Epi)
class(T_NK)

#加载大分群信息
merge.all<-seu.obj
merge.all
merge.meta<-merge.all@meta.data


Epi_T_NK.meta<-rbind(T_NK_meta,Epi_meta)
merge.all1<-subset(merge.all,cells=rownames(Epi_T_NK.meta))
merge.meta1<-merge.all1@meta.data

setdiff(rownames(merge.meta1),rownames(Epi_T_NK.meta))
merge.all1@meta.data<-Epi_T_NK.meta
#saveRDS(merge.all1,file = '/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/Epi_T_NKmerge.RDS')


#PYSCENIC输入文件准备
exprMat  <-  as.matrix(GetAssayData(merge.all1, assay = "RNA", slot = "data"))
#原始计数数据
count<-as.matrix(GetAssayData(merge.all1, assay = "RNA", slot = "counts"))
write.csv(t(count), file = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/pyscenic/Epi_T_NK_count.csv")

dim(exprMat)
exprMat[1:4,1:4] 
colnames(merge.all1@meta.data)

# 获取 RNA 表达矩阵
#expr_mat <- GetAssayData(fibroblast, assay = "RNA", slot = "counts")
#expr_mat<-count
# 计算每个细胞的 nFeature 和 nCount
#nFeature_RNA <- colSums(expr_mat > 0)  # 每列（每个细胞）非零值的基因数量
#nCount_RNA <- colSums(expr_mat)       # 每列（每个细胞）表达值总和
# 将结果添加到 meta.data
#merge.all1@meta.data$nFeature_RNA <- nFeature_RNA
#merge.all1@meta.data$nCount_RNA <- nCount_RNA


cellInfo <-  merge.all1@meta.data[,c(5,2,3)]
colnames(cellInfo)=c('CellType', 'nGene' ,'nUMI')
head(cellInfo)
table(cellInfo$CellType)
write.csv(cellInfo, file = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/pyscenic/Epi_T_NK_cellInfo.csv")
#运行pyscenic


#CELLPHONEDB输入文件--分组
library(tidyverse)
library(tinyarray)
library(data.table) 
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(remotes)
library(SCENIC)
sce<-readRDS('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/Epi_T_NKmerge.RDS')
#准备好注释过的Seurat对象（sce），提取需要的信息
meta_data <- cbind(rownames(sce@meta.data), sce@meta.data[,'cell_type', drop=F]) 
meta_data <- as.matrix(meta_data) 
meta_data[is.na(meta_data)] = "Unkown" #去除NA值
colnames(meta_data)<-c('Cell','annotation')
meta_data<-as.data.frame(meta_data)

rna_data <- as.matrix(GetAssayData(sce, assay = "RNA", slot = "data"))
rna_data<-rna_data[,(colnames(rna_data) %in% meta_data$Cell)]
rna_data<-as.data.frame(rna_data)
library(AnnoProbe)




#Primary
sce.meta<-sce@meta.data
treat_Tumor<-sce.meta[sce.meta$Sample%in%c('Tumor'),]
treat_Tumor_meta<-meta_data[rownames(meta_data)%in%rownames(treat_Tumor),]
rownames(treat_Tumor_meta)<-NULL
treat_Tumor_meta<-as.data.frame(treat_Tumor_meta)

rna_data_Tumor<-rna_data[,colnames(rna_data)%in%treat_Tumor_meta$Cell]
# 将基因表达值转换为数值
rna_data_Tumor[, -1] <- lapply(rna_data_Tumor[, -1], as.numeric)
write.table(treat_Tumor_meta, '/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/primary/Tumor-cellphonedb_meta.txt', sep='\t', quote=F, row.names=F) 
write.table(rna_data_Tumor, '/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/primary/Tumor-cellphonedb_count.txt', sep='\t', quote=F) 


#Adjacent
sce.meta<-sce@meta.data
treat_Adjacent<-sce.meta[sce.meta$Sample%in%c('Adjacent'),]
treat_Adjacent_meta<-meta_data[rownames(meta_data)%in%rownames(treat_Adjacent),]
rownames(treat_Adjacent_meta)<-NULL
treat_Adjacent_meta<-as.data.frame(treat_Adjacent_meta)

rna_data_Adjacent<-rna_data[,colnames(rna_data)%in%treat_Adjacent_meta$Cell]
# 将基因表达值转换为数值
rna_data_Adjacent[, -1] <- lapply(rna_data_Adjacent[, -1], as.numeric)
write.table(treat_Adjacent_meta, '/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/Adjacent-cellphonedb_meta.txt', sep='\t', quote=F, row.names=F) 
write.table(rna_data_Adjacent, '/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/cellphonedb/adjacent/Adjacent-cellphonedb_count.txt', sep='\t', quote=F) 



