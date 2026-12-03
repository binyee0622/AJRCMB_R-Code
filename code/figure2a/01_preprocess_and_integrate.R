rm(list = ls())
library(Seurat)
library(harmony)


setwd("D:/bioinformatics/COPD/copd_cs8m_njp")
dir1 = c('D://bioinformatics//COPD//copd_cs8m_njp//Con_8m_NJP//Con_8m_NJP')
dir2 = c('D://bioinformatics//COPD//copd_cs8m_njp//COPD_8m_NJP//COPD_8m_NJP')
names(dir1) = c('control-8m')
names(dir2) = c('copd-8m')
counts1 <- Read10X(data.dir = dir1)
counts2 <- Read10X(data.dir = dir2)
scRNA1 = CreateSeuratObject(counts1, min.cells=1)
scRNA2 = CreateSeuratObject(counts2, min.cells=1)


scRNA1[["percent.mt"]]  <- PercentageFeatureSet(scRNA1, pattern = "^MT-")
scRNA1[["percent.rbp"]] <- PercentageFeatureSet(scRNA1, pattern = "^RP[SL]")
scRNA2[["percent.mt"]]  <- PercentageFeatureSet(scRNA2, pattern = "^MT-")
scRNA2[["percent.rbp"]] <- PercentageFeatureSet(scRNA2, pattern = "^RP[SL]")
VlnPlot(scRNA1, ncol = 4,
        features = c("nFeature_RNA","nCount_RNA","percent.mt","percent.rbp"))
VlnPlot(scRNA2, ncol = 4,
        features = c("nFeature_RNA","nCount_RNA","percent.mt","percent.rbp"))
table(rownames(scRNA1) %in% rownames(scRNA2)) 
#过滤细胞
scRNA1 <- subset(scRNA1, subset = nFeature_RNA > 500 & nFeature_RNA < 8000 & percent.mt < 15)
scRNA2 <- subset(scRNA2, subset = nFeature_RNA > 500 & nFeature_RNA < 8000 & percent.mt < 15)
#整合并寻找高变基因
pbmc_list <- list()
pbmc_list[["control"]] <- scRNA1
pbmc_list[["copd"]] <- scRNA2

for (i in 1:length(pbmc_list)) {
  pbmc_list[[i]] <- NormalizeData(pbmc_list[[i]], verbose = F)
  pbmc_list[[i]] <- FindVariableFeatures(pbmc_list[[i]], selection.method = "vst", nfeatures = 2000, verbose = F)
}
#寻找anchor
pbmc_anchors <- FindIntegrationAnchors(object.list = pbmc_list, dims = 1:30)
#合并
pbmc_seurat <- IntegrateData(anchorset = pbmc_anchors, dims = 1:30)
rm(pbmc_list)
rm(pbmc_anchors)

pbmc_seurat

DefaultAssay(pbmc_seurat) <- "integrated"
pbmc_seurat <- ScaleData(pbmc_seurat, verbose = F)
pbmc_seurat <- RunPCA(pbmc_seurat, npcs = 30, verbose = F)
colnames(pbmc_seurat@meta.data)

pbmc_seurat <- RunHarmony(pbmc_seurat, group.by.vars = "orig.ident")
# 用 Harmony 替代 PCA
seurat_obj <- RunTSNE(pbmc_seurat,
                      reduction = "harmony",
                      dims = 1:30,
                      min.dist = 0.01,
                      spread = 0.8,
                      n.neighbors = 25)
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:20)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.1)


DimPlot(seurat_obj, reduction = "tsne", group.by = "orig.ident")
DimPlot(seurat_obj, reduction = "tsne", group.by = "seurat_clusters", label = TRUE)
library(SingleR)
library(celldex)
library(SummarizedExperiment)
ref <- celldex::MouseRNAseqData()
seurat_obj[["RNA"]] <- JoinLayers(seurat_obj[["RNA"]])
Layers(seurat_obj[["RNA"]])   # 确认此时应只剩 "counts" 和 "data"

# 3. 用LayerData()正确提取带基因名/细胞名的表达矩阵
expr_matrix <- LayerData(seurat_obj, assay = "RNA", layer = "data")
head(rownames(expr_matrix))   # 检查基因名是否存在

# 4. 运行SingleR
singleR_results <- SingleR(
  test = expr_matrix,
  ref = ref,
  labels = ref$label.main     # 想要更细分类可以换成 label.fine
)

# 5. 注释结果写回Seurat对象（务必按细胞顺序匹配）
seurat_obj$SingleR.label <- singleR_results$labels[match(colnames(seurat_obj), rownames(singleR_results))]

# 按分组和细胞亚群统计细胞数
cell_counts <- seurat_obj@meta.data %>%
  group_by(group, SingleR.label) %>%
  summarise(n = n(), .groups = "drop")

# 方式一：以cell type为x轴，按group分组对比数量
ggplot(cell_counts, aes(x = SingleR.label, y = n, fill = group)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_bw() +
  labs(x = "Cell Type", y = "Cell Count", fill = "Group") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



### 可视化
install.packages("ggstatsplot")
install.packages("ggsci")
install.packages("ggplot2")
install.packages("DimPlot")
packageDescription("DimPlot")

install.packages("rliger")
install.packages("RColorBrewer")

library(ggstatsplot)
library(ggsci)
library(ggplot2)
library(DimPlot)
library(RColorBrewer)
library(reshape2)
library(rliger)
p1 <- DimPlot(pbmc_seurat, reduction = "umap") + 
  scale_color_npg()+
  plot_annotation(title = "NJP cells, after integration")

p2 <- DimPlot(pbmc_seurat, reduction = "umap", split.by = "orig.ident") +
  scale_color_npg()+
  NoLegend()

p1 + p2

#寻找cluster
pbmc_seurat <- FindNeighbors(pbmc_seurat, dims = 1:30, k.param = 10, verbose = F)#dims和resolution 共同决定cluster的数量
pbmc_seurat <- FindClusters(pbmc_seurat, resolution = 0.1)

ncluster <- length(unique(pbmc_seurat[[]]$seurat_clusters))

mycol <- colorRampPalette(brewer.pal(8, "Set2"))(ncluster)

DimPlot(pbmc_seurat,
        cols = mycol,
        label = T,repel = T) + 
  NoLegend()
#各个类在两个数据集中各有多少细胞
count_table <- table(pbmc_seurat@meta.data$seurat_clusters, pbmc_seurat@meta.data$orig.ident)
count_table

#### 可视化
count_table %>% 
  as.data.frame() %>% 
  ggbarstats(x = Var2, 
             y = Var1,
             counts = Freq)+
  scale_fill_npg()
#保存rds
saveRDS(pbmc_seurat, file = "COPD-8M-NJP.rds")

pbmc_seurat<- readRDS(file = "D:/bioinformatics/COPD/copd_cs8m_njp/COPD-8M-NJP.rds")
#读取数据，分析各cluster的差异基因
pbmc_seurat<- readRDS(file = "D:/bioinformatics/COPD/copd_cs8m_njp/COPD-8M-NJP.rds")
#寻找所有类群的Makers基因
library(Seurat)
pbmc.markers <- FindAllMarkers(pbmc_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
install.packages("dplyr")
library(dplyr)
library(rlang)
markers_df = pbmc.markers %>% group_by(cluster) %>%  slice_max(n = 66, order_by = avg_log2FC)
write.table(markers_df,file="cluster marker genes1.txt",quote=F,sep="\t",row.names=F,col.names=T)

library(ggplot2)
#install.packages("cowplot")
library(cowplot)
cols = c("gray", "coral2")
plot9 <- FeaturePlot(pbmc_seurat, features = 'Gabra1',cols = cols, pt.size = 1)+  
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))#加边框 
plot9

# 如果"condition"列不存在，创建它；如果存在，直接更新它
pbmc_seurat$condition <- pbmc_seurat$orig.ident

# 查看meta.data，确保"condition"列已添加
head(pbmc_seurat@meta.data)

# 假设实验组和对照组的标签在metadata中的"condition"列
pbmc_seurat$group <- ifelse(pbmc_seurat$condition == "copd-8m", "copd-8m", "control-8m")

# 首先，确保对照组和实验组在Cluster 0中的细胞是分开的
cluster0_cells <- WhichCells(pbmc_seurat, idents = 0)

# 获取Cluster 0中对照组和实验组的细胞
control_cells <- cluster0_cells[pbmc_seurat$group[cluster0_cells] == "control-8m"]
copd_cells <- cluster0_cells[pbmc_seurat$group[cluster0_cells] == "copd-8m"]
rm(list = c("cluster0_markers"))
# 然后，进行差异分析
cluster0_markers <- FindMarkers(
  pbmc_seurat,
  ident.1 = copd_cells,  # 对照组细胞
  ident.2 = control_cells,      # 实验组细胞
  min.pct = 0.05,
  logfc.threshold = 0.25,
  p.adjust.methods = "fdr",
  assay = "RNA"
)


cluster0_markers$p_val_adj <- ifelse(cluster0_markers$p_val_adj == 0, 1e-300, cluster0_markers$p_val_adj)#数据中较多0时再变化赋值
# 查看调整后的结果
head(cluster0_markers)
write.table(cluster0_markers,file="cluster DEG genes3copdvscon.txt",quote=F,sep="\t",row.names=F,col.names=T)
##







# 标签添加
# 普通火山图
# 普通火山图
logFC = 1.5
P.Value = 0.05
k1 <- (cluster0_markers$p_val < P.Value) & (cluster0_markers$avg_log2FC < -logFC)
k2 <- (cluster0_markers$p_val < P.Value) & (cluster0_markers$avg_log2FC > logFC)
cluster0_markers <- mutate(cluster0_markers, change = ifelse(k1, "down", ifelse(k2, "up", "stable")))



# 再加个基因列，方便后续加标签
cluster0_markers$symbol <- rownames(cluster0_markers)

p <- ggplot(data = cluster0_markers, 
            aes(x = avg_log2FC, y = -log10(p_val_adj))) +  # 设置x轴为logFC，y轴为-P.Value的对数值
  geom_point(alpha = 0.4, size = 3.5, 
             aes(color = change)) +      # 添加散点，根据change列着色
  ylab("-log10(Pvalue)") +               # 设置y轴标签
  scale_color_manual(values = c("blue4", "grey", "red3")) +  # 设置颜色映射，蓝色表示下调，灰色表示稳定，红色表示上调
    theme_bw()  # 使用网格白底主题
p


# 创建一个新的列label，并初始化为NA
head(cluster0_markers)
cluster0_markers$label <- NA  

cluster0_markers[cluster0_markers$symbol %in% c("Bmpr1b", "Bmpr2","Bmpr1a"), c("symbol", "avg_log2FC", "p_val")]#检查bmpr2等目的基因是否在cluster0—markers里面
grep("rna_Bmpr", cluster0_markers$symbol, value = TRUE)#模糊搜索带有Bmpr的基因

# 根据symbol的值，为特定基因添加标签信息
cluster0_markers$label[which(cluster0_markers$symbol == "Reg3g")] <- "Reg3g"
cluster0_markers$label[which(cluster0_markers$symbol == "Bpifa1")] <- "Bpifa1"
cluster0_markers$label[which(cluster0_markers$symbol == "Bpifa2")] <- "Bpifa2"
cluster0_markers$label[which(cluster0_markers$symbol == "Tmem178")] <- "Tmem178"
cluster0_markers$label[which(cluster0_markers$symbol == "Gpnmb")] <- "Gpnmb"
cluster0_markers$label[which(cluster0_markers$symbol == "Lcn2")] <- "Lcn2"
cluster0_markers$label[which(cluster0_markers$symbol == "Syt12")] <- "Syt12"
cluster0_markers$label[which(cluster0_markers$symbol == "Camp")] <- "Camp"
cluster0_markers$label[which(cluster0_markers$symbol == "Syt6")] <- "Syt6"
cluster0_markers$label[which(cluster0_markers$symbol == "Gabra1")] <- "Gabra1"
cluster0_markers$label[which(cluster0_markers$symbol == "Oprd1")] <- "Oprd1"
cluster0_markers$label[which(cluster0_markers$symbol == "Scn4b")] <- "Scn4b"
cluster0_markers$label[which(cluster0_markers$symbol == "Dbh")] <- "Dbh"
# 在普通火山图p的基础上，添加标签，并使用geom_label_repel函数进行标签的绘制
# 安装包（如果尚未安装）
install.packages("ggrepel")

# 加载包
library(ggrepel)
p0 <- p + geom_label_repel(data = cluster0_markers, aes(label = label),
                           size = 4,                           # 设置标签大小
                           box.padding = unit(0.5, "lines"),   # 设置标签内边距
                           point.padding = unit(0.8, "lines"), # 设置标签与点的距离
                           segment.color = "black",            # 设置标签边界线颜色
                           show.legend = FALSE,                # 不显示图例
                           max.overlaps = 10000)               # 设置标签重叠的最大次数
p0

# 绘制小提琴图筛选显著差异基因，p值小于0.05，logFC大于0.25
head(pbmc_seurat@meta.data)


#rm(list = c("significant_genes"))
significant_genes <- cluster0_markers %>%
  filter(p_val < 0.05 & abs(avg_log2FC) > 1.2)#差异倍数可调小
write.table(significant_genes,file="cluster0 DEG genes.txt",quote=F,sep="\t",row.names=F,col.names=T)
# 获取top 10显著基因
top_genes2 <- head(significant_genes[order(significant_genes$avg_log2FC), ], 10)
head(top_genes2)
# 获取显著基因的名字
significant_gene_names <- significant_genes$gene
# 按照显著差异基因绘制小提琴图
# 查看是否有 'bmpr2' 基因在 RNA assay 中
if ("Bmpr2" %in% rownames(pbmc_seurat[["RNA"]])) {
  print("bmpr2 基因存在于RNA数据中")
} else {
  print("bmpr2 基因不在RNA数据中")
}
# 选择Cluster 0中的细胞
cluster0_cells <- WhichCells(pbmc_seurat, idents = 0)

# 创建一个新的Seurat对象，包含Cluster 0中的细胞
cluster0_seurat <- subset(pbmc_seurat, cells = cluster0_cells)

# 绘制目标基因bmpr2的小提琴图
VlnPlot(
  cluster0_seurat, 
  features = "Bmpr2", # 目标基因
  assay = "RNA",
  group.by = "condition",  # 按照group列进行分组（对照组和实验组）
  pt.size = 0.5        # 可选：调整散点大小
)
pbmc_seurat[["RNA"]]@meta.features 
# 查看原始计数数据中的 bmpr2 基因的表达情况
head(pbmc_seurat[["RNA"]]@counts["Bmpr2", ])
# 查看归一化后的数据中的 bmpr2 基因的表达情况
head(pbmc_seurat[["RNA"]]@data["Actb", ])
# 查看另一个常见基因的表达情况
head(pbmc_seurat[["RNA"]]@counts["Actb", ])

VlnPlot(pbmc_seurat, features = "Bmpr2", pt.size = 0.1, assay = "RNA", group.by = "condition") + 
  ggtitle("Bmpr1a") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1), 
    panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid")
  ) +# 旋转x轴标签
  scale_fill_manual(values = c("control-8m" = "#6699CC", "copd-8m" = "#003366"))

