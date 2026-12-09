## ============================================================
## Script: 02_celltype_annotation.R
## Purpose: Major cell-type annotation: marker dotplot, UMAP (overall + split by sample/Grade/TNM), cell-ratio stacked bars, ClusterGVis GO/KEGG enrichment
## NOTE: replace the hard-coded base path '/home/data/t150557/...' with your own data directory before running.
## ============================================================

markers = read.delim("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/articlemarker.txt",header = F)
library(tidyr)
### 第一步：拆分细胞类型和基因列表
markers <- markers %>%
  separate(col = V1, 
           into = c("cell_type", "genes"),
           sep = ";", 
           extra = "merge")
### 第二步：拆分基因列为多行
markers <- markers %>%
  separate_rows(genes, sep = ",") %>%
  mutate(genes = trimws(genes))  # 清理空格
#markers$V1 =  trimws(markers$V1)
#markers = split(markers$V2,markers$V1)

DotPlot(sce.all,features = markers$genes,cols = "RdYlBu")+
  RotatedAxis()
ggplot2::ggsave("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释dotplot.pdf",height = 10,width = 25)









#writeLines(paste0(as.character(0:20),","))
names(markers)

celltype = read_xlsx("/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/celltype-2.xlsx",col_names = F) #自己照着DotPlot图填的
celltype

colnames(celltype)<-c('V1','V2')
new.cluster.ids <- celltype$V2
names(new.cluster.ids) <- levels(sce.all)
seu.obj <- RenameIdents(sce.all, new.cluster.ids)
#saveRDS(seu.obj,file = "/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/注释.RDS")

p1 <- DimPlot(seu.obj, 
              reduction = "umap", 
              label = TRUE, 
              pt.size = 0.5) + NoLegend()
p1
table(seu.obj@active.ident)
#Idents(seu.obj)<-'RNA_snn_res.2'
DimPlot(seu.obj, 
        reduction = "tsne", 
        label = TRUE, 
        pt.size = 0.5)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/TSNE01.pdf',height = 8,width = 8)
#绘制注释气泡图
#
p <- DotPlot(object = seu.obj, features = markers$genes,cluster.idents=TRUE)+
  theme(
    axis.text.x = element_text(size = 6, angle = 45, hjust = 1),  # 基因名的字体大小
    axis.title.x = element_text(size = 5),  # 调整 x 轴标题的字体大小
    axis.text.y = element_text(size = 8),  # y 轴细胞 cluster 的字体大小
    strip.text = element_text(size = 8)  # 调整聚类名称的字体大小
  ) 

# 显示图形
p
##修改顺序

seu.obj$cell_type<-seu.obj@active.ident
unique(Idents(seu.obj))
cell_order <- c("B cell","DC","Endothelial cell","Fibroblast", "Hepatocyte", 'Macrophage', "Malignant&Cholangiocyte", "T&NK")
# 设置 Idents 的顺序
seu.obj$cell_type <- factor(Idents(seu.obj), levels = cell_order)
# 绘制 DotPlot
p <- DotPlot(object = seu.obj, features = markers$genes, group.by = "cell_type") +
  scale_color_gradient(low = "lightgrey", high = "blue") +
  theme(
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1),
    axis.title.x = element_text(size = 15),
    axis.text.y = element_text(size = 18),
    strip.text = element_text(size = 18)
  )
# 显示图形
p
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/dotplot01.pdf',height = 8,width = 12)


##绘制UMAP图
library(ggplot2)
library(RColorBrewer)
library(knitr)
library(randomcoloR)
my_palette <-c("#843C39", "#8C6D31", "#FF69B4", "#3182BD", "#CDB5CD",
               "#BD9E39", "#E7BA52", "#31A354", "#E41A1C", "#8B8B00",
               "#9ECAE1", "#AD494A", "#A1D99B", "#C7E9C0", "#99600F",
               "#C3BC3F", "#D6616B", "#3A5FCD", "#1B9E77", "#FDAE6B", 
               "#66A61E", "#F1788D", "#B9D3EE", "#E7969C",'#CDAD00',
               '#CD2626','#CD6090','#CD2990','#B452CD','#FFDEAD','#FF7F00')
umap = seu.obj@reductions$umap@cell.embeddings %>%  #坐标信息#提取umap数据的方式
  as.data.frame() %>% 
  cbind(cell_type = seu.obj@meta.data[["cell_type"]]) 
#umap$cell_type=paste0("C",umap$cell_type)
colnames(umap)[1:2]=c("UMAP_1","UMAP_2")
umap_data=umap
metadata_column=seu.obj$cell_type
#my_palette <- brewer.pal(12, "Set3")  # "Set3" 是一个可以生成多种颜色的调色板
p <- ggplot(umap_data,aes(x= UMAP_1 , y = UMAP_2 ,color = cell_type)) +  geom_point(size = 0.9 , alpha =1 )  +  scale_fill_manual(values = my_palette) 

p21= p  + theme(panel.grid.major = element_blank(), #主网格线
                panel.grid.minor = element_blank(), #次网格线
                panel.border = element_blank(), #边框
                axis.title = element_blank(),  #轴标题
                axis.text = element_blank(), # 文本
                axis.ticks = element_blank(),
                panel.background = element_rect(fill = 'white'), #背景色
                plot.background=element_rect(fill="white"))
p21
p31 <- p21 +         
  theme(
    legend.title = element_blank(), #修改legend.title， element_blank（）为空
    #legend.position = "none",#删去所有图例
    #legend.justification = "top",#右上角对齐
    #legend.position = "bottom",
    legend.position = c(0.9,0.5),#相对于左边下边的位置，0-1
    legend.justification = c( "top"),#legend.direction = "horizontal",
    legend.box.just = "right",#边框右边对齐
    legend.margin = margin(0, 1, 1, 1),#图例和图例边框之间的空白大小
    legend.key=element_rect(fill='white'), #
    legend.text = element_text(size=5), #设置legend标签的大小
    legend.key.size=unit(0.08,'cm') )   # 设置legend标签之间的大小

p31+guides(color = guide_legend(
  ncol = 4, override.aes = list(size=2.5),#设置legend中 点的大小
  byrow = TRUE,
  reverse = FALSE))# 设置图例摆放方式
p41 <- p31 + 
  geom_segment(aes(x = min(umap$UMAP_1) , y = min(umap$UMAP_2) ,
                   xend = min(umap$UMAP_1) +3, yend = min(umap$UMAP_2) ),
               colour = "black", size=1,arrow = arrow(length = unit(0.3,"cm")))+ 
  geom_segment(aes(x = min(umap$UMAP_1)  , y = min(umap$UMAP_2)  ,
                   xend = min(umap$UMAP_1) , yend = min(umap$UMAP_2) + 3),
               colour = "black", size=1,arrow = arrow(length = unit(0.3,"cm"))) +
  annotate("text", x = min(umap$UMAP_1) +1.5, y = min(umap$UMAP_2) -1, label = "UMAP_1",
           color="black",size = 3, fontface="bold" ) + 
  annotate("text", x = min(umap$UMAP_1) -1, y = min(umap$UMAP_2) + 1.5, label = "UMAP_2",
           color="black",size = 3, fontface="bold" ,angle=90) 


p51<-p41+guides(color = guide_legend(
  ncol = 3, override.aes = list(size=5),#设置legend中 点的大小
  byrow = TRUE,
  reverse = FALSE))+# 设置图例摆放方式+         
  theme(
    legend.title = element_blank(), #修改legend.title， element_blank（）为空
    #legend.position = "none",#删去所有图例
    #legend.justification = "top",#右上角对齐
    #legend.position = "bottom",
    legend.position = c(0.9,0.18),#相对于左边下边的位置，0-1
    legend.justification = c( "top"),#legend.direction = "horizontal",
    legend.box.just = "right",#边框右边对齐
    legend.margin = margin(0, 1, 1, 1),#图例和图例边框之间的空白大小
    legend.key=element_rect(fill='white'), #
    legend.text = element_text(size=18), #设置legend标签的大小
    legend.key.size=unit(0.09,'cm') )   # 设置legend标签之间的大小
p61<-p51+guides(color = guide_legend(
  ncol = 1, override.aes = list(size=8),#设置legend中 点的大小
  byrow = TRUE,
  reverse = FALSE))# 设置图例摆放方式
p61
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/UMAP01.pdf',height = 15,width = 16)




##补充病人样本信息
seu.obj$Sample<-ifelse(seu.obj$orig.ident%in%c("X18P","X20P","X23P","X25P")
                             ,"Adjacent","Tumor")
library(stringr)
seu.obj$sample_id <- str_remove(seu.obj$orig.ident, "^X")

seu.obj$Sex<-ifelse(seu.obj$sample_id%in%c("18P","18T","20T")
                       ,"Female","Male")

seu.obj$Grade<-ifelse(seu.obj$sample_id%in%c("18P","23P","18T","23T",'25P')
                       ,"Poorly differentiated","Moderately differentiated")

seu.obj$Grade2<-ifelse(seu.obj$Grade%in%c("Poorly differentiated")
                      ,"Grade III","Grage II")
seu.obj$TNM<-ifelse(seu.obj$sample_id%in%c("18P","18T")
                       ,"T3N1MX",
                    ifelse(seu.obj$sample_id%in%c("20T")
                           ,"T2NXMX",
                           ifelse(seu.obj$sample_id%in%c("23P","23T")
                                  ,"T2NXMX",
                                  ifelse(seu.obj$sample_id%in%c("25P")
                                         ,"T4N1M0",'T2N0M0'
                                  )
                           )
                    ))
#组织来源
p1 <- DimPlot(seu.obj, split.by = 'Sample',
              reduction = "umap", group.by = 'cell_type',
              label = TRUE, 
              pt.size = 0.5) + NoLegend()
p1 + scale_fill_manual(values = my_palette)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/UMAP-split-sample.pdf',height = 18,width = 20)

#Grade
#
p1 <- DimPlot(seu.obj, split.by = 'Grade',
              reduction = "umap", group.by = 'cell_type',
              label = TRUE, 
              pt.size = 0.5) + NoLegend()
p1 + scale_fill_manual(values = my_palette)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/UMAP-split-Grade.pdf',height = 18,width = 20)

#Grade2
#
p1 <- DimPlot(seu.obj, split.by = 'Grade2',
              reduction = "umap", group.by = 'cell_type',
              label = TRUE, 
              pt.size = 0.5) + NoLegend()
p1 + scale_fill_manual(values = my_palette)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/UMAP-split-Grade2.pdf',height = 18,width = 20)

#TNM
#
p1 <- DimPlot(seu.obj, split.by = 'TNM',
              reduction = "umap", group.by = 'cell_type',
              label = TRUE, 
              pt.size = 0.5) + NoLegend()
p1 + scale_fill_manual(values = my_palette)
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/UMAP-split-TNM.pdf',height = 18,width = 20)


##制作细胞比例图
cellratio1 <- prop.table(table(seu.obj$cell_type, seu.obj$sample_id),margin = 2)
cellratio1 <- as.data.frame(cellratio1)
colnames(cellratio1) <- c("Cell_type", "Paitient", "Ratio")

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

Normal_ratio <- subset(cellratio1, Cell_type == "Malignant&Cholangiocyte")
ordered_orig.ident1 <- Normal_ratio$Paitient[order(Normal_ratio$Ratio)]
cellratio1$Paitient <- factor(cellratio1$Paitient, levels = ordered_orig.ident1)
cellratio1$Cell_type <- factor(cellratio1$Cell_type, levels = c( "B cell","DC","Fibroblast", 'Macrophage', "T&NK", "Hepatocyte","Endothelial cell", "Malignant&Cholangiocyte"))
# 基础堆叠条形图
p1 <- ggplot(cellratio1, aes(x = Paitient, y = Ratio, fill = Cell_type)) +
  geom_bar(position = "fill", stat = "identity", color = 'white', alpha = 0.8, width = 0.95) +
  scale_fill_manual(values = c(
    "T&NK" = "#843C39", "Endothelial cell" = "#8C6D31",
    "DC" = "#FF69B4", "Malignant&Cholangiocyte" = "#3182BD", "Macrophage" = "#CDB5CD",
    "B cell" = "#BD9E39", "Hepatocyte" = "#E7BA52",  "Fibroblast" = "#31A354")) +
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
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/Ratio01.pdf',height = 18,width = 15)


merged.markers <- FindAllMarkers(
  seu.obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)
##绘制分cluster的热图
merged.markers %>% group_by(cluster) %>% dplyr::filter(avg_log2FC > 1) %>% slice_head(n = 10) %>% ungroup() -> top10#n = 10
p1<-DoHeatmap(subset(seu.obj, downsample = 50),features = top10$gene)+ NoLegend()#每个cluster取50个细胞
p1
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/gene-heatmap01.pdf',height = 15,width = 15)
#各细胞类群 功能注释验证
#各亚群功能注释
library(clusterProfiler)
library(ClusterGVis)
library(org.Hs.eg.db)
#devtools::install_github("junjunlab/ClusterGVis")
#  prepare  data  from  seurat  object
Idents(seu.obj)<-'cell_type'
top_markers <- merged.markers %>%
  filter(p_val_adj < 0.05 & avg_log2FC > 1) %>%
  group_by(cluster) %>%
  slice_max(n = 30, order_by = avg_log2FC)
st.data  <-  prepareDataFromscRNA(object  =  seu.obj,
                                  diffData  =  top_markers,
                                  showAverage  =  TRUE)

#  check
str(st.data)
#  enrich  for  clusters
enrich  <-  enrichCluster(object  =  st.data,
                          OrgDb  =  org.Hs.eg.db,
                          type  =  "BP",
                          organism  =  "hsa",
                          pvalueCutoff  =  0.5,
                          topn  =  5,#选取gsea富集结果的前10
                          seed  =  5201314)

#  check
head(enrich)
#add gene  name
#markGenes  =  unique(ductal.markers1$gene)[sample(1:length(unique(ductal.markers1$gene)),30,
#                                                  replace  =  F)]#随机抽样筛选50个基因
markGenes  = markers$genes
#top_markers <- ductal.markers1 %>%
#dplyr::arrange(desc(avg_log2FC)) %>%
#  dplyr::slice_head(n = 45)  # 前 50 个高表达基因
#markGenes <- top_markers$gene
#  line  plot
visCluster(object  =  st.data,
           plot.type  =  "line")
#  heatmap  plot
#pdf('sc1.pdf',height  =  10,width  =  6,onefile  =  F)
visCluster(object  =  st.data,
           plot.type  =  "heatmap",
           column_names_rot  =  45,
           markGenes  =  markGenes,
           cluster.order  =  c(1:9))
#dev.off()
#  add  bar  plot
pdf('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/注释/clustervis-top30-BP.pdf',height  =  20,width  =  16,onefile  =  F)
# Use visCluster with correct arguments
visCluster(object  =  st.data,
           plot.type  =  "both",
           column_names_rot  =  45,
           show_row_dend  =  F,
           markGenes  =  markGenes,
           markGenes.side  =  "left",
           annoTerm.data  =  enrich,
           line.side  =  "left",
           cluster.order  =  c(1:9),
           go.col  =  rep(jjAnno::useMyCol("stallion",n  =5),each  =8  ),
           add.bar  =  T)
dev.off()

#saveRDS(seu.obj,file = '/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/注释.RDS')
seu.obj<-readRDS('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/注释.RDS')
