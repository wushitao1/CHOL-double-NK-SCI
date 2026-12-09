## ============================================================
## Script: 05_malignant_marker_ratio_enrichment.R
## Purpose: Marker-based malignant epithelial identification, tumor/normal ratio plots, UMAP, ClusterGVis functional enrichment
## NOTE: replace the hard-coded base path '/home/data/t150557/...' with your own data directory before running.
## ============================================================

#使用addmodule算法区分良恶性细胞（此处放弃，结果不好）#####
###############使用林老师选定的marker 鉴定恶性细胞
Maglignant<-c('KRT17','KRT7','GATA6','KRT19','TSPAN8')
gene_vector1=list(Maglignant=unlist(Maglignant))  
EPi <- Seurat::AddModuleScore(EPi, 
                                      features = gene_vector1) 
signature.names1 <- paste0(names(gene_vector1), "_UCell")
options(repr.plot.width=6, repr.plot.height=4)
colnames(EPi@meta.data)
table(EPi$orig.ident)
Idents(EPi)<-'RNA_snn_res.1'
p1=VlnPlot(EPi, features = 'Cluster1', 
           group.by = "sample_id",pt.size = 0 ) + NoLegend() ;
p1
FeaturePlot(EPi,'Cluster1')


VlnPlot(sc_dataset1, features = c("Cluster1"))


ss1=EPi$Cluster1
head(ss1)
plot(sort(ss1))
x1=1:length(ss1)
y1=sort(ss1);  
# 计算一阶导数
dy1 <- diff(y1) / diff(x1)               # 一阶导数
# 计算二阶导数
d2y1 <- diff(dy1) / diff(x1[-length(x1)]) # 二阶导数

# 找到二阶导数符号变化的点
inflection_index1 <- which(diff(sign(d2y1)) != 0)[1]  # 找到二阶导数符号变化点
inflection_x1 <- x1[inflection_index1 + 1]             # 对应的 x 值

cat("拐点对应的x轴值:", inflection_x1, "\n")



plot(x1, y1, type = "l", col = "black")
fivenum(ss1)
table(ss1 < 0.02)  
table(ss1 < 0.02,EPi$orig.ident) 
table(ss1 < 0.02,EPi$sample_id) 
table(EPi$orig.ident)



# 根据 ss 值为每个细胞打标签
EPi$Label <- ifelse(ss1 < 0.02, "Normal", "Maglignant")
# 按照新的标签分组画小提琴图
# 创建数据框，用于绘制分组的小提琴图
DimPlot(EPi, group.by = "Label", label = TRUE, label.size = 4) +
  scale_color_manual(values = c("Normal"= "#A1D99B", "Maglignant" = "#CDAD00")) +
  theme_classic()
DimPlot(EPi, group.by = "Label", label = TRUE)
# 计算各组样本不同细胞群比例
cellratio1 <- prop.table(table(EPi$Label, EPi$sample_id), margin = 2)
cellratio1 <- as.data.frame(cellratio1)
colnames(cellratio1) <- c("type", "sample_id", "ratio")


Normal_ratio <- subset(cellratio1, type == "Normal")

ordered_orig.ident1 <- Normal_ratio$sample_id[order(Normal_ratio$ratio)]
cellratio1$sample_id <- factor(cellratio1$sample_id, levels = ordered_orig.ident1)
# 确保 cell_type 是因子，并且有适当的水平
cellratio1$type <- factor(cellratio1$type, levels = unique(cellratio1$type))
ggplot(cellratio1, aes(x = sample_id, y = ratio, fill = type)) +
  geom_bar(position = "fill", stat="identity", color = 'white', alpha = 0.8, width = 0.95) +
  scale_fill_manual(values = my_palette) +  # 使用生成的颜色
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic()     #如何修改代码 使得输出的条形图 按照classial 所占比例从低到高进行排列

cellratio1 <- prop.table(table(EPi$Label, EPi$sample_id),margin = 2)
cellratio1 <- as.data.frame(cellratio1)
colnames(cellratio1) <- c("Label", "Paitient", "Ratio")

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

Normal_ratio <- subset(cellratio1, Label == "Normal")
ordered_orig.ident1 <- Normal_ratio$Paitient[order(Normal_ratio$Ratio)]
cellratio1$Paitient <- factor(cellratio1$Paitient, levels = ordered_orig.ident1)
cellratio1$Label <- factor(cellratio1$Label, unique(cellratio1$Label))
# 基础堆叠条形图
p1 <- ggplot(cellratio1, aes(x = Paitient, y = Ratio, fill = Label)) +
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
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/t-n-Ratio01.pdf',height = 18,width = 15)


#绘制t-n umap图
umap = EPi@reductions$umap@cell.embeddings %>%  #坐标信息#提取umap数据的方式
  as.data.frame() %>% 
  cbind(cell_type = EPi@meta.data[["Label"]]) 
#umap$cell_type=paste0("C",umap$cell_type)
colnames(umap)[1:2]=c("UMAP_1","UMAP_2")
umap_data=umap
metadata_column=EPi$Label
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
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/T-N-UMAP01.pdf',height = 15,width = 16)

Idents(EPi)<-'Label'
#功能注释加以验证
EPi.markers.all  <-  Seurat::FindAllMarkers(EPi,
                                              only.pos  =  TRUE,
                                              min.pct  =  0.2,
                                              logfc.threshold  =  0.5)
#跟据这14个群   分别进行go kegg  功能富集分析   鉴定细胞功能  辅助注释
EPi.markers1 <- EPi.markers.all %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 50, wt = avg_log2FC)
#  prepare  data  from  seurat  object
st.data  <-  prepareDataFromscRNA(object  =  EPi,
                                  diffData  =  EPi.markers1,
                                  showAverage  =  TRUE)
enrich  <-  enrichCluster(object  =  st.data,
                          OrgDb  =  org.Hs.eg.db,
                          type  =  "MF",
                          organism  =  "hsa",
                          pvalueCutoff  =  0.5,
                          topn  =  15,
                          seed  =  5201314)
#  check
head(enrich)


#add gene  name
markGenes  =  unique(EPi.markers1$gene)[sample(1:length(unique(EPi.markers1$gene)),10,
                                                 replace  =  F)]#随机抽样筛选50个基因
#  line  plot
visCluster(object  =  st.data,
           plot.type  =  "line")


#  heatmap  plot
#pdf('sc1.pdf',height  =  10,width  =  6,onefile  =  F)
visCluster(object  =  st.data,
           plot.type  =  "heatmap",
           column_names_rot  =  45,
           markGenes  =  markGenes,
           cluster.order  =  c(1:2))
#dev.off()

colors <- jjAnno::useMyCol("stallion", n = length(table(enrich$group)))
# 根据 table(enrich$group) 的分布，重复每种颜色
go.col <- rep(colors, times = table(enrich$group))

#  add  bar  plot
pdf('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/EPI注释/T-N-MF.pdf',height  =  20,width  =  16,onefile  =  F)
# Use visCluster with correct arguments
visCluster(
  object = st.data,                # 输入数据（矩阵或数据框）
  plot.type = "both",            # 仅绘制热图
  column_names_rot = 45,            # 列标签旋转45度
  show_row_dend = FALSE,            # 不显示行聚类树状图
  show_column_dend = FALSE,         # 不显示列聚类树状图
  markGenes = markGenes,            # 需要标注的基因列表（如差异基因）
  markGenes.side = "left",          # 基因标注在左侧
  annoTerm.data = enrich,           # 功能注释数据（如GO/KEGG富集结果）
  go.col = go.col,                  # 功能注释颜色映射
  add.line = FALSE,                 # 不添加辅助线条
  add.bar = TRUE,                  # 不添加条形图
  cluster.order = c(1:2)           # 指定聚类顺序（按编号1~11排列）
)
dev.off()

