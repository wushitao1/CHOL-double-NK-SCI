## ============================================================
## Script: 04_epithelial_inferCNV_malignancy.R
## Purpose: Epithelial subclustering; inferCNV input + run; CNV score by sample/sex/Grade/TNM; malignancy grading (Low/Intermediate/High)
## NOTE: replace the hard-coded base path '/home/data/t150557/...' with your own data directory before running.
## ============================================================

###提取肿瘤上皮细胞进行亚分群
EPi<-subset(seu.obj,cell_type=="Malignant&Cholangiocyte")

EPi = EPi %>% NormalizeData() %>%  
  FindVariableFeatures() %>%  
  ScaleData(features = rownames(.)) %>%  
  RunPCA(pc.genes = VariableFeatures(.))  %>%
  RunHarmony("orig.ident") %>%
  FindNeighbors(dims = 1:20, reduction = "harmony") %>% 
  FindClusters(resolution = 1) %>% 
  RunUMAP(dims = 1:20,reduction = "harmony") %>% 
  RunTSNE(dims = 1:20,reduction = "harmony")

DimPlot(EPi,pt.size = 0.5,label = TRUE)
saveRDS(EPi,file='/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/EPI.RDS')
saveRDS(T_NK,file='/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/T-NK注释/T_NK.RDS')
saveRDS(seu.obj,file='/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/all.RDS')

###infercnv输入文件准备
#耐药 epithelial infercnv
rm(list=ls())
library(dplyr)
library(Seurat)
library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(cowplot)
library(clustree)
library(tibble)
#加载rds数据-分辨率1.0
merged<-seu.obj
#注释文件
annotation <- as.data.frame(merged$cell_type)
annotation$cellID <- rownames(annotation)
annotation$celltype <- annotation$`merged$celltype`
annotation1<-annotation[annotation$`merged$cell_type` %in% c('Malignant&Cholangiocyte','B cell'),]
#ductal
ductal<-EPi

annotation_dt<- as.data.frame(ductal$RNA_snn_res.1)
annotation_dt$cellID <- rownames(annotation_dt)
annotation_dt$celltype <- annotation_dt$`ductal$RNA_snn_res.1`
annotation_dt<-annotation_dt[,c(2,3)]
annotation_dt$celltype<-paste0('C',annotation_dt$celltype)
#t
table(merged@meta.data[["cell_type"]])
annotation1_t<-annotation1[annotation1$`merged$cell_type` %in% c('B cell'),]
colnames(annotation1_t)<-c('celltype',"cellID")
annotation1_t<-annotation1_t[,c(2,1)]
#rbind
annotation_dt1<-rbind(annotation1_t,annotation_dt)
#基因注释
# 加载包
library(AnnoProbe)
geneInfor=annoGene(rownames(merged),"SYMBOL",'human')
colnames(geneInfor)
geneInfor=geneInfor[with(geneInfor, order(chr, start)),c(1,4:6)]
geneInfor=geneInfor[!duplicated(geneInfor[,1]),]
length(unique(geneInfor[,1]))
colnames(geneInfor)<-NULL
head(geneInfor)
write.table(geneInfor,file = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/ductal_B_GENE_ANNO.txt",sep = '\t',quote = F,col.names = F,row.names = F)
###1 提取scRNA-seq表达量的原始矩阵
raw_counts_matrix <- as.data.frame(GetAssayData(merged, layer = "counts", assay = "RNA"))
count_matrix =raw_counts_matrix [rownames(raw_counts_matrix) %in% geneInfor[,1],]
count_matrix =count_matrix [match( geneInfor[,1], rownames(count_matrix ) ),] 

count_matrix1<-count_matrix[,colnames(count_matrix)%in%annotation_dt1$cellID]
count_matrix1=count_matrix1 [match( geneInfor[,1], rownames(count_matrix1 ) ),] 
dim(count_matrix1 )
library(data.table)
write.table(count_matrix1,file = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/ductal_B_表达量的原始矩阵.txt",sep = '\t',quote = F)
#这一步用于匹配，暂时不运行
annotation_dt1 <- annotation_dt1[match(colnames(count_matrix1), annotation_dt1$cellID), ]
rownames(annotation_dt1)<- NULL
colnames(annotation_dt1) <- NULL
write.table(annotation_dt1,file = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/ductal_B_cellAnn.txt",sep = '\t',quote = F,col.names = F,row.names = F)
library(infercnv)
###INFERCNV
infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix ="/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/ductal_B_表达量的原始矩阵.txt",
  annotations_file ="/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/ductal_B_cellAnn.txt",
  delim = "\t",
  gene_order_file = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/ductal_B_GENE_ANNO.txt",
  ref_group_names = c("B cell")
)
#save(infercnv_obj,file="/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/ductal_B_infercnv_input.rda")

#根据infercnv 鉴定良恶性细胞 --打分
data=read.table("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/B/infercnv.observations.txt", header=T)
Anno<-read.table("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/ductal_B_cellAnn.txt",sep = '\t')
colnames(Anno)<-c('cellID',"cellType")
expr=data %>% as.matrix()
expr.scale =scale(t(expr))

tmp1=sweep(expr.scale, 2, apply(expr.scale, 2, min),'-')
tmp2=apply(expr.scale, 2, max) - apply(expr.scale,2,min)

expr_1=t(2*sweep(tmp1, 2, tmp2, "/")-1)

cnv_score=as.data.frame(colSums(expr_1 * expr_1))
colnames(cnv_score)="cnv_score"
#cnv_score$cnv_score = log10(cnv_score$cnv_score + 1)#log1p()（自然对数）或sqrt()函数
# 将 CNV评分 归一化到 0 到 1
min_score = min(cnv_score$cnv_score)
max_score = max(cnv_score$cnv_score)
cnv_score$cnv_score = (cnv_score$cnv_score - min_score) / (max_score - min_score) * 7.5
range(cnv_score$cnv_score)
cnv_score=rownames_to_column(cnv_score, var='cell')
colnames(cnv_score)<-c('cellID',"cnv_score")





colnames(Anno)[2]="cluster"
test=merge(cnv_score,Anno,by="cellID", all=F)
#小提琴图
#my_palette<-c("#843C39","#8C6D31", "#FF69B4", "#3182BD", "#CDB5CD","#BD9E39", "#E7BA52", "#31A354", "#E41A1C", "#8B8B00","#9ECAE1", "#AD494A", "#A1D99B","#C7E9C0")
ggplot2::ggplot(test,aes(x=cluster,y=cnv_score))+
  geom_violin(aes(fill=cluster),cex=1.2)+#根据Ancestry的不同因子使用不同颜色，其实用R默认颜色也不错，这里只是展示一下如何提取喜欢的图片颜色。
  scale_fill_manual(values=my_palette)+
  geom_boxplot(width=0.1,cex=1.2)+
  theme_classic(base_size=20)+
  theme(axis.text=element_text(color='black'),
        legend.position='none')+geom_line() +
  scale_y_continuous(limits=c(0,2))  # 设置Y轴范围从0到100

#峰峦图
p<-ggplot(test, aes(x = cnv_score, y = cluster,fill = cluster)) +
  geom_density_ridges(rel_min_height = 0.01)+
  scale_fill_manual(values = my_palette) +
  scale_x_continuous(expand = c(0, 0)) +   #用于控制离坐标轴的距离
  scale_y_discrete(expand = c(0,0))+  #用于控制离坐标轴的距离
  theme_ridges(font_size = 13, grid = TRUE)+
  theme()+scale_x_continuous(limits=c(0,2))+
  #scale_fill_brewer(palette = 10)+#scale_fill_brewer(palette = 4)，可以使用ggplot定制主体颜色，有多个主题
  labs(
    title = 'sub-Epi cell infercnv score'
  )
p
#修改参数  添加红线
p <- ggplot(test, aes(x = cnv_score, y = cluster, fill = cluster)) +
  geom_density_ridges(rel_min_height = 0.01) +
  scale_fill_manual(values = my_palette) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 2), labels = percent_format()) +  # 转换为百分比
  scale_y_discrete(expand = c(0, 0)) +
  theme_ridges(font_size = 13, grid = FALSE) +
  theme(
    axis.text.x = element_text(size = 14),  # 修改横坐标字体大小
    axis.text.y = element_text(size = 14),  # 修改纵坐标字体大小
    axis.title.x = element_text(size = 16), # 修改横轴标题字体大小
    axis.title.y = element_text(size = 16),  # 修改纵轴标题字体大小
    #panel.grid.major = element_blank(),  # 移除主网格线
    #panel.grid.minor = element_blank(),  # 移除次网格线
    panel.background = element_blank()   # 使背景透明
  ) +
  geom_vline(xintercept = c(0.5, 1, 1.5), linetype = "dashed", color = "red") + # 添加红色虚线
  labs(
    title = "Infercnv score(%) of Malignant&Cholangiocyte",
    x = "CNV Score (%)",  # 修改横轴标签
    y = "Cluster"         # 修改纵轴标签
  )
p
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/infercnv-score.pdf',height = 15,width = 16)



##############################################################计算不同样本类型的cnv指数
#这里使用绝对值偏离1 来计算cnv指数
# 计算每个基因相对于正常值 1 的偏离
cnv_deviation <- t(abs(data - 1))
# 计算每个细胞的 CNV 评分（按行求和或平均）
cnv_scores=as.data.frame(rowSums(cnv_deviation))
colnames(cnv_scores)="cnv_score"
cnv_scores$cellID<- rownames(cnv_scores) 
row.names(cnv_scores)<-NULL
Anno1<-Anno
Anno1$group<-substr(Anno$cellID, 2, 4)
sample_info <- Anno1[,c(1,3)] # 填入实际样本类型
#添加临床信息
sample_info$Sample<-ifelse(sample_info$group%in%c("18P","20P","23P","25P")
                          ,"Adjacent","Tumor")
sample_info$Sex<-ifelse(sample_info$group%in%c("18P","18T","20T")
                       ,"Female","Male")

sample_info$Grade<-ifelse(sample_info$group%in%c("18P","23P","18T","23T",'25P')
                         ,"Poorly differentiated","Moderately differentiated")

sample_info$Grade2<-ifelse(sample_info$Grade%in%c("Poorly differentiated")
                          ,"Grade III","Grage II")
sample_info$TNM<-ifelse(sample_info$group%in%c("18P","18T")
                       ,"T3N1MX",
                       ifelse(sample_info$group%in%c("20T")
                              ,"T2NXMX",
                              ifelse(sample_info$group%in%c("23P","23T")
                                     ,"T2NXMX",
                                     ifelse(sample_info$group%in%c("25P")
                                            ,"T4N1M0",'T2N0M0'
                                     )
                              )
                       ))

# 合并数据
cnv_data=merge(cnv_scores,sample_info,by="cellID", all=F)
# 按样本类型计算平均 CNV 评分
library(dplyr)
cnv_scores_by_sample <- cnv_data %>%
  group_by(group) %>%
  summarise(mean_cnv_score = mean(cnv_score))
library(ggplot2)
library(ggpubr)

#根据样本 绘图
ggplot(cnv_data, aes(x = group, y = cnv_score)) +
  geom_boxplot() +
  labs(title = "CNV Score by Sample Group", x = "Sample Group", y = "CNV Score")
ggplot2::ggplot(cnv_data,aes(x=group,y=cnv_score))+
  geom_violin(aes(fill=group),cex=1.2)+#根据Ancestry的不同因子使用不同颜色，其实用R默认颜色也不错，这里只是展示一下如何提取喜欢的图片颜色。
  scale_fill_manual(values=my_palette)+
  geom_boxplot(width=0.1,cex=1.2)+
  
  theme_classic(base_size=20)+
  theme(axis.text=element_text(color='black'),
        legend.position='none')+geom_line() +
  scale_y_continuous(limits=c(0, 800))  # 设置Y轴范围从0到100
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/infercnv-score-sample.pdf',height = 10,width = 10)

#根据Sex
my_comparisons<-list(c("Female","Male"))
ggplot2::ggplot(cnv_data,aes(x=Sex,y=cnv_score))+
  geom_violin(aes(fill=Sex),cex=1.2)+#根据Ancestry的不同因子使用不同颜色，其实用R默认颜色也不错，这里只是展示一下如何提取喜欢的图片颜色。
  scale_fill_manual(values=my_palette)+
  geom_boxplot(width=0.1,cex=1.2)+
  theme_classic(base_size=20)+
  stat_compare_means(
    comparisons = my_comparisons,  # 指定比较的组
    method = "wilcox.test",        # 选择 Wilcoxon 检验
    label = "p.signif",            # 显示 *、**、***
    size = 6,                      # 调整字体大小
    label.y = 1400,                 # 控制 p 值标签位置
    bracket.size = 1,              # 加粗括号
    tip.length = 0.05,             # 调整括号两端的短线长度
    step.increase = 0.1,           # 调整括号之间的间距
    hjust = 0.5                    # 让文本居中
  ) +           # 轻微调整垂直位置) +  # 添加统计学差异
  theme(axis.text=element_text(color='black'),
        legend.position='none')+geom_line() +
  scale_y_continuous(limits=c(0, 1500))  # 设置Y轴范围从0到100
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/infercnv-score-sex.pdf',height = 10,width = 10)

#根据sample
my_comparisons<-list(c("Adjacent","Tumor"))
ggplot2::ggplot(cnv_data,aes(x=Sample,y=cnv_score))+
  geom_violin(aes(fill=Sample),cex=1.2)+#根据Ancestry的不同因子使用不同颜色，其实用R默认颜色也不错，这里只是展示一下如何提取喜欢的图片颜色。
  scale_fill_manual(values=my_palette)+
  geom_boxplot(width=0.1,cex=1.2)+
  theme_classic(base_size=20)+
  stat_compare_means(
    comparisons = my_comparisons,  # 指定比较的组
    method = "wilcox.test",        # 选择 Wilcoxon 检验
    label = "p.signif",            # 显示 *、**、***
    size = 6,                      # 调整字体大小
    label.y = 1400,                 # 控制 p 值标签位置
    bracket.size = 1,              # 加粗括号
    tip.length = 0.05,             # 调整括号两端的短线长度
    step.increase = 0.1,           # 调整括号之间的间距
    hjust = 0.5                    # 让文本居中
  ) +           # 轻微调整垂直位置) +  # 添加统计学差异
  theme(axis.text=element_text(color='black'),
        legend.position='none')+geom_line() +
  scale_y_continuous(limits=c(0, 1500))  # 设置Y轴范围从0到100
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/infercnv-score-sample.pdf',height = 10,width = 10)


#根据Grade
my_comparisons<-list(c("Poorly differentiated","Moderately differentiated"))
ggplot2::ggplot(cnv_data,aes(x=Grade,y=cnv_score))+
  geom_violin(aes(fill=Grade),cex=1.2)+#根据Ancestry的不同因子使用不同颜色，其实用R默认颜色也不错，这里只是展示一下如何提取喜欢的图片颜色。
  scale_fill_manual(values=my_palette)+
  geom_boxplot(width=0.1,cex=1.2)+
  theme_classic(base_size=20)+
  stat_compare_means(
    comparisons = my_comparisons,  # 指定比较的组
    method = "wilcox.test",        # 选择 Wilcoxon 检验
    label = "p.signif",            # 显示 *、**、***
    size = 6,                      # 调整字体大小
    label.y = 1400,                 # 控制 p 值标签位置
    bracket.size = 1,              # 加粗括号
    tip.length = 0.05,             # 调整括号两端的短线长度
    step.increase = 0.1,           # 调整括号之间的间距
    hjust = 0.5                    # 让文本居中
  ) +           # 轻微调整垂直位置) +  # 添加统计学差异
  theme(axis.text=element_text(color='black'),
        legend.position='none')+geom_line() +
  scale_y_continuous(limits=c(0, 1500))  # 设置Y轴范围从0到100
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/infercnv-score-Grade.pdf',height = 10,width = 10)


#根据TNM
my_comparisons<-list(c("T3N1MX","T2NXMX"),c('T4N1M0','T2N0M0'),c('T3N1MX','T4N1M0'))
ggplot2::ggplot(cnv_data,aes(x=TNM,y=cnv_score))+
  geom_violin(aes(fill=TNM),cex=1.2)+#根据Ancestry的不同因子使用不同颜色，其实用R默认颜色也不错，这里只是展示一下如何提取喜欢的图片颜色。
  scale_fill_manual(values=my_palette)+
  geom_boxplot(width=0.1,cex=1.2)+
  theme_classic(base_size=20)+
#  stat_compare_means(    comparisons = my_comparisons,  # 指定比较的组
#    method = "wilcox.test",        # 选择 Wilcoxon 检验
#    label = "p.signif",            # 显示 *、**、***
#    size = 6,                      # 调整字体大小
#    label.y = c(1500,1800,1600),                 # 控制 p 值标签位置
#    bracket.size = 1,              # 加粗括号
#    tip.length = 0.05,             # 调整括号两端的短线长度
#    step.increase = 0.3,           # 调整括号之间的间距
#    hjust = 0.5                    # 让文本居中
#  ) +           # 轻微调整垂直位置) +  # 添加统计学差异
  theme(axis.text=element_text(color='black'),
        legend.position='none')+
  scale_y_continuous(limits=c(0, 1000))  # 设置Y轴范围从0到100
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/infercnv-score-TNM.pdf',height = 10,width = 10)



#根据峰峦图分布 将上述上皮细胞亚群C0 C19分为高中低恶性的细胞亚群  Low-grade malignancy   Intermediate-grade malignancy   High-grade malignancy 
Epi<-readRDS('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/EPI.RDS')
Idents(Epi) <- 'RNA_snn_res.1'
new.cluster.ids <- c("Intermediate-grade malignancy",#0
                     "Intermediate-grade malignancy",#1
                     "Intermediate-grade malignancy", #2   
                     "Intermediate-grade malignancy", #3   
                     "Intermediate-grade malignancy", #4 
                     "Intermediate-grade malignancy",#5
                     "Intermediate-grade malignancy",#6
                     "High-grade malignancy",#7
                     "Intermediate-grade malignancy" ,#8
                     "High-grade malignancy", #9
                     "Low-grade malignancy",#10
                     "Intermediate-grade malignancy",#11
                     "Intermediate-grade malignancy",#12
                     "Intermediate-grade malignancy",#13
                     "High-grade malignancy",#14
                     "Intermediate-grade malignancy", #15
                     "High-grade malignancy",#16
                     "Low-grade malignancy", #17
                     "High-grade malignancy",#18
                     "Low-grade malignancy"
)
length(new.cluster.ids)
names(new.cluster.ids) <- levels(Epi)
any(is.na(Epi@active.ident))
Epi <- RenameIdents(Epi, new.cluster.ids)
Epi$infercnv_type <- Idents(Epi)

# 计算各组样本不同细胞群比例
cellratio1 <- prop.table(table(Epi$infercnv_type, Epi$sample_id), margin = 2)
cellratio1 <- as.data.frame(cellratio1)
colnames(cellratio1) <- c("type", "sample_id", "ratio")


Normal_ratio <- subset(cellratio1, type == "Low-grade malignancy")

ordered_orig.ident1 <- Normal_ratio$sample_id[order(Normal_ratio$ratio)]
cellratio1$sample_id <- factor(cellratio1$sample_id, levels = ordered_orig.ident1)
# 确保 cell_type 是因子，并且有适当的水平
cellratio1$type <- factor(cellratio1$type, levels = c("Low-grade malignancy","Intermediate-grade malignancy","High-grade malignancy"))
ggplot(cellratio1, aes(x = sample_id, y = ratio, fill = type)) +
  geom_bar(position = "fill", stat="identity", color = 'white', alpha = 0.8, width = 0.95) +
  scale_fill_manual(values = my_palette) +  # 使用生成的颜色
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic()     #如何修改代码 使得输出的条形图 按照classial 所占比例从低到高进行排列

cellratio1 <- prop.table(table(Epi$infercnv_type, Epi$sample_id),margin = 2)
cellratio1 <- as.data.frame(cellratio1)
colnames(cellratio1) <- c("infercnv_type", "Paitient", "Ratio")

cellratio1$Sample<-ifelse(cellratio1$Paitient%in%c("18P","20P","23P","25P")
                          ,"Adjacent","Tumor")
cellratio1$Sex<-ifelse(cellratio1$Paitient%in%c("18P","18T","20T")
                       ,"Female","Male")

cellratio1$Grade<-ifelse(cellratio1$Paitient%in%c("18P","23P","18T","23T",'25P')
                         ,"Poorly differentiated","Moderately differentiated")

cellratio1$Grade2<-ifelse(cellratio1$Grade%in%c("Poorly differentiated")
                          ,"Grade III","Grage II")
cellratio1$TNM<-ifelse(cellratio1$Paitient%in%c("18P","18T")
                       ,"T3N1MX",
                       ifelse(cellratio1$Paitient%in%c("20T")
                              ,"T2NXMX",
                              ifelse(cellratio1$Paitient%in%c("23P","23T")
                                     ,"T2NXMX",
                                     ifelse(cellratio1$Paitient%in%c("25P")
                                            ,"T4N1M0",'T2N0M0'
                                     )
                              )
                       ))

my_palette <-c("#843C39", "#8C6D31", "#FF69B4", "#3182BD", "#CDB5CD",
               "#BD9E39", "#E7BA52", "#31A354", "#E41A1C", "#8B8B00",
               "#9ECAE1", "#AD494A", "#A1D99B", "#C7E9C0", "#99600F",
               "#C3BC3F", "#D6616B", "#3A5FCD", "#1B9E77", "#FDAE6B", 
               "#66A61E", "#F1788D", "#B9D3EE", "#E7969C",'#CDAD00',
               '#CD2626','#CD6090','#CD2990','#B452CD','#FFDEAD','#FF7F00')

Normal_ratio <- subset(cellratio1, infercnv_type == "Low-grade malignancy")
ordered_orig.ident1 <- Normal_ratio$Paitient[order(Normal_ratio$Ratio)]
cellratio1$Paitient <- factor(cellratio1$Paitient, levels = ordered_orig.ident1)
cellratio1$infercnv_type <- factor(cellratio1$infercnv_type, levels = c("Low-grade malignancy","Intermediate-grade malignancy","High-grade malignancy"))
# 基础堆叠条形图
p1 <- ggplot(cellratio1, aes(x = Paitient, y = Ratio, fill = infercnv_type)) +
  geom_bar(position = "fill", stat = "identity", color = 'white', alpha = 0.8, width = 0.95) +
  scale_fill_manual(values = my_palette) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank())
# 添加注释数据（Treatment, Treatment_type, Stage）
# 提取每个样本的唯一注释值
p2 <- ggplot(cellratio1, aes(x = Paitient)) +
  geom_tile(aes(y = 0.28, fill = Sample), height = 0.02) +  # 第一层注释
  geom_tile(aes(y = 0.26, fill = Sex), height = 0.02) +  # 第二层注释
  geom_tile(aes(y = 0.24, fill = Grade), height = 0.02) +  # 第三层注释
  geom_tile(aes(y = 0.22, fill = Grade2), height = 0.02) +  # 第三层注释
  geom_tile(aes(y = 0.20, fill = TNM), height = 0.02) +  # 第三层注释
  scale_fill_manual(values = c(
    "Adjacent" = "orange", "Tumor" = "#B9D3EE",
    "Female" = "#66C2A5", "Male" = "#FC8D62", "Poorly differentiated" = "#8DA0CB",
    "Moderately differentiated" = "#A6D854", "Grade III" = "#FFD92F", "Grage II" = "#E78AC3", "T3N1MX" = "#843C39","T2NXMX" = "#FDAE6B","T4N1M0" = "#D6616B","T2N0M0" ='#CD6090'
  )) +
  theme_void() +
  theme(legend.position = "right")
# 组合主图和注释图
library(patchwork)
combined_plot <- p1 / p2 + plot_layout(heights = c(2, 1))  # 主图和注释图按比例叠加
combined_plot
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/infercnv/EPI注释后-Ratio01.pdf',height = 12,width = 10)


