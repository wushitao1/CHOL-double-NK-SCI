## ============================================================
## Script: 03_TNK_subclustering_DN_NKT.R
## Purpose: T/NK subset re-clustering and fine annotation; identifies CD4-CD8- DN NKT (clusters 16,19); subtype ratios; labels merged back to full object
## NOTE: replace the hard-coded base path '/home/data/t150557/...' with your own data directory before running.
## ============================================================

###提取T 细胞亚群进行亚分群 分析
T_NK<-subset(seu.obj,cell_type=='T&NK')

T_NK = T_NK %>% NormalizeData() %>%  
  FindVariableFeatures() %>%  
  ScaleData(features = rownames(.)) %>%  
  RunPCA(pc.genes = VariableFeatures(.))  %>%
  RunHarmony("orig.ident") %>%
  FindNeighbors(dims = 1:20, reduction = "harmony") %>% 
  FindClusters(resolution = 2) %>% 
  RunUMAP(dims = 1:20,reduction = "harmony") %>% 
  RunTSNE(dims = 1:20,reduction = "harmony")

DimPlot(T_NK,pt.size = 0.5,label = TRUE)


# 标记基因可视化
# 中央记忆CD8+ T细胞 (Central Memory CD8+ T Cell, CD3+)
FeaturePlot(object = T_NK, features = c("CD8B", "CD8A", "CCR7",'SELL','IL7R'),reduction = 'tsne')
DotPlot(object = T_NK, features = c("CD8B", "CD8A", "CCR7",'SELL','IL7R'), group.by = "RNA_snn_res.2")

#NKT 
FeaturePlot(object = T_NK, features = c("KLRB1", "NKG7", "ZBTB16"))
DotPlot(object = T_NK, features = c("KLRB1", "NKG7", "ZBTB16"), group.by = "RNA_snn_res.2")



DotPlot(object = T_NK, features = c("CD8A", "CD8B",'CD4'), group.by = "RNA_snn_res.2")
#CD8+     0,1,4,5,8,9,10,11,12,13,14,17,18
#CD4+     2,15,
#CD4+ CD8+ 3,6,7,
#CD4- CD8-  16,19

#功能分类
genes<-list('Resident Memory T'=c("ANXA1",'CCL4','CCL4L2'),
            'Naïve T'=c('CCR7','SELL', 'TCF7', 'LEF1'),
            'Effector memory T'=c('GZMK','CST7','CRTAM','TUBA4A'),
            'NKT'=c('NKG7','DDX17','XIST','NKTR','MACF1'),
            'Cytotoxic T'=c('GNLY','FGFBP2','GZMB','FCGR3A'),
            "NK" = c("CCL5","SLC30A1","GZMH","XCL1"),
            "TM" = c('CD69','S1PR1','ITGAE'))
DotPlot(object = T_NK, features = genes, group.by = "RNA_snn_res.2")

#NKT      0,1,5,6,16,19
#Naive T  3,7,15
#Resident Memory T 17
#Effector memory T  4,12,18
#Cytotoxic T 13,14,9,10,11
#NK 4
#TM 8,2


#细胞命名
CD8+ NKT  0,1,5
CD4+ CD8+ NKT 6
CD4- CD8- NKT 16,19
CD4+ CD8+ Naive T 3,7
CD4+ Naive T 15
CD8+ Resident Memory T 17
CD8+ Effector memory T 12
CD3+ Central Memory CD8+ T Cell 18
CD8+ Effector memory T 13,14,9,10,11
CD8+ NK 4
CD8+ TM 8
CD4+ TM 2


#
new.cluster.ids <- c("CD8+ NKT",#0
                     "CD8+ NKT",#1
                     "CD4+ TM", #2   
                     "CD4+ CD8+ Naive T", #3   
                     "CD8+ NK", #4 
                     "CD8+ NKT",#5
                     "CD4+ CD8+ NKT",#6
                     "CD4+ CD8+ Naive T",#7
                     "CD8+ TM" ,#8
                     "CD8+ Effector memory T", #9
                     "CD8+ Effector memory T",#10
                     "CD8+ Effector memory T",#11
                     "CD8+ Effector memory T",#12
                     "CD8+ Effector memory T",#13
                     "CD8+ Effector memory T",#14
                     'CD4+ Naive T',#15
                     'CD4- CD8- NKT',#16
                    'CD8+ Resident Memory T',#17
                    'CD3+ Central Memory CD8+ T Cell',#18
                    'CD4- CD8- NKT'#19
)
length(new.cluster.ids)
names(new.cluster.ids) <- levels(T_NK)
any(is.na(T_NK@active.ident))
T_NK <- RenameIdents(T_NK, new.cluster.ids)
T_NK$cell_type2 <- Idents(T_NK)


Tcell.markers.all  <-  Seurat::FindAllMarkers(T_NK,
                                              only.pos  =  TRUE,
                                              min.pct  =  0.2,
                                              logfc.threshold  =  0.5)
#跟据这14个群   分别进行go kegg  功能富集分析   鉴定细胞功能  辅助注释
Tcell.markers1 <- Tcell.markers.all %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 10, wt = avg_log2FC)
#  prepare  data  from  seurat  object
st.data  <-  prepareDataFromscRNA(object  =  T_NK,
                                  diffData  =  Tcell.markers1,
                                  showAverage  =  TRUE)
enrich  <-  enrichCluster(object  =  st.data,
                          OrgDb  =  org.Hs.eg.db,
                          type  =  "BP",
                          organism  =  "hsa",
                          pvalueCutoff  =  0.5,
                          topn  =  5,
                          seed  =  5201314)
#  check
head(enrich)


#add gene  name
markGenes  =  unique(Tcell.markers1$gene)[sample(1:length(unique(Tcell.markers1$gene)),20,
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
           cluster.order  =  c(1:11))
#dev.off()

colors <- jjAnno::useMyCol("stallion", n = length(table(enrich$group)))
# 根据 table(enrich$group) 的分布，重复每种颜色
go.col <- rep(colors, times = table(enrich$group))

#  add  bar  plot
pdf('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/T-NK注释/T-NK-sc2.pdf',height  =  20,width  =  16,onefile  =  F)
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
  cluster.order = c(1:11)           # 指定聚类顺序（按编号1~11排列）
)
dev.off()

dev.new()
umap = T_NK@reductions$umap@cell.embeddings %>%  #坐标信息#提取umap数据的方式
  as.data.frame() %>% 
  cbind(cell_type = T_NK@meta.data[["cell_type2"]]) 
#umap$cell_type=paste0("C",umap$cell_type)
colnames(umap)[1:2]=c("UMAP_1","UMAP_2")
umap_data=umap
metadata_column=T_NK$cell_type2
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
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/T-NK注释/T-NK-UMAP01.pdf',height = 15,width = 16)


#绘制细胞比例
cellratio1 <- prop.table(table(T_NK$cell_type2, T_NK$sample_id),margin = 2)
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

Normal_ratio <- subset(cellratio1, Cell_type == "CD4- CD8- NKT")
ordered_orig.ident1 <- Normal_ratio$Paitient[order(Normal_ratio$Ratio)]
cellratio1$Paitient <- factor(cellratio1$Paitient, levels = ordered_orig.ident1)
cellratio1$Cell_type <- factor(cellratio1$Cell_type, levels = c( "CD8+ NKT","CD4+ TM","CD4+ CD8+ Naive T", 'CD8+ NK', "CD4+ CD8+ NKT", "CD8+ TM","CD8+ Effector memory T", "CD4+ Naive T",
                                                                 'CD8+ Resident Memory T','CD3+ Central Memory CD8+ T Cell','CD4- CD8- NKT'))
# 基础堆叠条形图
p1 <- ggplot(cellratio1, aes(x = Paitient, y = Ratio, fill = Cell_type)) +
  geom_bar(position = "fill", stat = "identity", color = 'white', alpha = 0.8, width = 0.95) +
  scale_fill_manual(values = c(
    "CD8+ NKT" = "#843C39", "CD4+ TM" = "#8C6D31",
    "CD4+ CD8+ Naive T" = "#FF69B4", 'CD8+ NK' = "#3182BD", "CD4+ CD8+ NKT" = "#CDB5CD",
    "CD8+ TM" = "#BD9E39", "CD8+ Effector memory T" = "#E7BA52",  "CD4+ Naive T" = "#31A354",'CD4- CD8- NKT'="#E41A1C",'CD8+ Resident Memory T'="#8B8B00",'CD3+ Central Memory CD8+ T Cell'='#9ECAE1')) +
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
ggsave('/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/T-NK注释/T-NKRatio01.pdf',height = 18,width = 15)

saveRDS(T_NK,'/home/data/t150557/单细胞测序/胆管癌/GSE138709复现/GSE138709复现/figure/T-NK注释/T-NK.RDS')
###将t-nk的细胞注释名称替换到 seu.obj 
library(Seurat)

# 加载数据
seu_meta <- seu.obj@meta.data
T_NK_meta <- T_NK@meta.data
# 统一为字符型（避免因子水平冲突）
seu_meta$cell_type <- as.character(seu_meta$cell_type)
T_NK_meta$cell_type2 <- as.character(T_NK_meta$cell_type2)
# 合并共有行名的 cell_type2 到 cell_type
common <- intersect(rownames(T_NK_meta), rownames(seu_meta))
seu_meta[common, "cell_type"] <- T_NK_meta[common, "cell_type2"]
# 重新定义因子水平
all_cell_types <- unique(c(seu_meta$cell_type, T_NK_meta$cell_type2))
seu_meta$cell_type <- factor(seu_meta$cell_type, levels = all_cell_types)
# 更新到 Seurat 对象
seu.obj@meta.data <- seu_meta
# 验证结果
DimPlot(seu.obj, group.by = "cell_type", label = TRUE)

