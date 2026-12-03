#获取map2+单细胞子集
# 假设 Seurat 对象名为 pbmc_seurat（你的内存中已存在）
sce <- pbmc_seurat#来自copd-cs-8m

# 方式 A: 如果 metadata 中已有注释，如 "cell_type" 或 "annotation"
expr_df <- FetchData(pbmc_seurat, vars = c("Map2", "orig.ident"))
colnames(expr_df) <- c("Map2", "orig.ident")
# 过滤掉不表达的细胞
map2_cells <- rownames(expr_df)[expr_df$Map2 > 0]
length(map2_cells)

# Subset
neurons <- subset(sce, cells = map2_cells)

# 标准单细胞处理流程（如果在原对象已经做过 Normalize/Scale，你可以跳部分步骤）
# 这里提供完整流程，确保结果一致
DefaultAssay(neurons) <- "RNA"  # 或你的默认 assay

if(ncol(neurons@assays$RNA@data) == 0){
  message("未标准化，正在运行 NormalizeData")
  neurons <- NormalizeData(neurons)
} else {
  message("已经标准化，跳过 NormalizeData")
}

# 如果数据未标准化（如果原对象已 NormalizeData，可跳过）
if(is.null(neurons@assays$RNA@data) || ncol(neurons@assays$RNA@data)==0){
  neurons <- NormalizeData(neurons)
}
neurons <- FindVariableFeatures(neurons, nfeatures = 3000)
neurons <- ScaleData(neurons, features = VariableFeatures(neurons), verbose = FALSE)
neurons <- RunPCA(neurons, features = VariableFeatures(neurons), verbose = FALSE)
ElbowPlot(neurons)  # 选择合适的 PC 数，如 1:20
neurons <- FindNeighbors(neurons, dims = 1:15)
neurons <- FindClusters(neurons, resolution = 0.3)  # 试试 0.2-1.0 调整集群颗粒度
neurons <- RunUMAP(neurons, dims = 1:15)
DimPlot(neurons, label=TRUE) + ggtitle("Map2+ neurons: UMAP after re-clustering")
# 每个cluster的细胞数量-----------若想删除低丰度的cluster
table(neurons$seurat_clusters)

# 找出细胞数量 >= 50 的cluster
clusters_to_keep <- names(which(table(neurons$seurat_clusters) >= 50))

# 保留这些cluster
neurons_filtered <- subset(neurons, idents = clusters_to_keep)

#方法2 获取小鼠的 KEGG 基因集 (属于 C2 类别中的子集)
# 获取小鼠的 GO 基因集 (BP: 生物学过程)
library(clusterProfiler)
library(org.Mm.eg.db)
library(AnnotationDbi)

# 1. 执行KEGG富集分析
kegg_paths <- enrichKEGG(
  gene = keys(org.Mm.eg.db, keytype = "ENTREZID"),
  organism = "mmu",
  pvalueCutoff = 1,
  qvalueCutoff = 1
)

# 2. 获取KEGG通路信息
kegg_info <- keggList("pathway", "mmu")

# 3. 创建通路ID到名称的映射
kegg_id2name <- data.frame(
  ID = names(kegg_info),
  Name = unname(kegg_info),
  stringsAsFactors = FALSE
)

# 清理名称：去掉物种信息后缀
kegg_id2name$clean_Name <- gsub("\\s*-\\s*Mus musculus.*$", "", kegg_id2name$Name)
kegg_id2name$clean_ID <- gsub("path:", "", kegg_id2name$ID)

# 4. 获取基因集列表
kegg_list <- kegg_paths@geneSets

# 5. 筛选感兴趣的通路
search_pattern <- "NEURON|SYNAP|AXON|IMMUNE|CYTOKINE|INFLAM"
kegg_names_to_keep <- grep(
  search_pattern,
  kegg_id2name$clean_Name,
  value = TRUE,
  ignore.case = TRUE
)

kegg_ids_to_keep <- kegg_id2name$clean_ID[kegg_id2name$clean_Name %in% kegg_names_to_keep]

# 6. 提取匹配的通路
selected_kegg_list <- kegg_list[kegg_ids_to_keep]
selected_kegg_list <- selected_kegg_list[!sapply(selected_kegg_list, is.null)]

if (length(selected_kegg_list) > 0) {
  cat("成功提取", length(selected_kegg_list), "个通路\n\n")
  
  # 7. 创建ID到清理后名称的映射
  id_to_clean_name <- setNames(kegg_id2name$clean_Name, kegg_id2name$clean_ID)
  
  # 8. 将Entrez ID转换为基因符号的函数
  entrez_to_symbol <- function(entrez_ids) {
    symbols <- mapIds(
      org.Mm.eg.db,
      keys = as.character(entrez_ids),
      column = "SYMBOL",
      keytype = "ENTREZID",
      multiVals = "first"
    )
    return(unname(symbols[!is.na(symbols)]))  # 移除NA值
  }
  
  # 9. 创建最终的命名列表（与您展示的格式一致）
  selected_gene_sets_list <- list()
  
  for (pathway_id in names(selected_kegg_list)) {
    # 获取通路名称
    pathway_name <- id_to_clean_name[pathway_id]
    if (is.na(pathway_name) || pathway_name == "") {
      orig_name <- kegg_id2name$Name[kegg_id2name$clean_ID == pathway_id][1]
      pathway_name <- gsub("\\s*-\\s*Mus musculus.*$", "", orig_name)
    }
    
    # 转换基因ID为符号
    entrez_ids <- selected_kegg_list[[pathway_id]]
    gene_symbols <- entrez_to_symbol(entrez_ids)
    
    # 使用通路名称作为列表元素名称
    selected_gene_sets_list[[pathway_name]] <- gene_symbols
  }
  
  # 10. 查看结果（前几个通路）
  cat("提取的通路列表（前5个）:\n")
  print(head(names(selected_gene_sets_list), 5))
}
# 转换为 GSVA 需要的列表格式
exp_matrix <- as.matrix(GetAssayData(neurons_filtered, slot = "data"))
library(GSVA)
# 将你的表达矩阵和基因集列表包装进 gsvaParam
pp <- gsvaParam(
  exprData = exp_matrix, 
  geneSets = selected_gene_sets_list, 
  kcdf = "Gaussian",      # 单细胞标准化数据通常选 Gaussian
  minSize = 10,           # 过滤掉太小的基因集
  maxSize = 500           # 过滤掉太大的基因集
)

# 3. 运行 GSVA
gsva_es <- gsva(pp)
saveRDS(gsva_es,"gsva_es.rds")
# 4. (可选) 将结果转回普通矩阵以便后续画图
gsva_es <- as.matrix(gsva_es)
# 提取 Metadata
meta <- data.frame(
  Group = neurons_filtered$orig.ident, 
  row.names = colnames(neurons_filtered)
)

# 确保矩阵列名顺序一致
gsva_es <- gsva_es[, rownames(meta)]
gsva_es <- as.matrix(gsva_es)
library(limma)
# 1. 创建设计矩阵 (假设 Group 里是 "copd-8m" 和 "control-8m")
design <- model.matrix(~ 0 + factor(meta$Group))
colnames(design) <- c("control", "copd") 

# 2. 差异计算
fit <- lmFit(gsva_es, design)
contrast.matrix <- makeContrasts(copd - control, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# 3. 筛选 Top 50 通路
# 3. 提取所有统计结果
res <- topTable(fit2, coef = 1, number = Inf)
up_10 <- rownames(res[res$logFC > 0, ][order(res[res$logFC > 0, ]$logFC, decreasing = TRUE), ])[1:10]
down_10 <- rownames(res[res$logFC < 0, ][order(res[res$logFC < 0, ]$logFC, decreasing = FALSE), ])[1:10]

# 合并通路
target_pathways <- c(up_10, down_10)
library(ComplexHeatmap)
library(circlize)


# 检查目标通路是否都在矩阵里
target_pathways <- target_pathways[!is.na(target_pathways)]
all(target_pathways %in% rownames(gsva_es))
plot_data <- gsva_es[target_pathways, ]
plot_data <- t(scale(t(plot_data))) # 行归一化

# 2. 设置颜色和注释
col_fun <- colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B"))
ha <- HeatmapAnnotation(
  Group = meta$Group,
  col = list(Group = c("copd-8m" = "#E41A1C", "control-8m" = "#377EB8")),
  show_legend = TRUE
)
up_actual <- up_10[!is.na(up_10)]     # 可能是 10 个
down_actual <- down_10[!is.na(down_10)] # 只有 2 个

# 2. 合并真实的通路名
target_pathways <- c(up_actual, down_actual)
plot_data <- gsva_es[target_pathways, ]
plot_data <- t(scale(t(plot_data)))
# 根据实际的长度 (如 10 和 2) 来生成切分标签
split_vec <- rep(c("Up-regulated", "Down-regulated"), 
                 times = c(length(up_actual), length(down_actual)))
# 3. 绘制热图
Heatmap(plot_data, 
        name = "Z-score",
        col = col_fun,
        top_annotation = ha,
        cluster_rows = FALSE, 
        show_column_names = FALSE,
        row_names_gp = gpar(fontsize = 8),
        # 使用动态生成的 split_vec
        row_split = split_vec, 
        column_title = "Top Pathways: COPD vs Control",
        use_raster = TRUE
)
# ------------------- 2. 差异比较小提琴图/箱线图（最爱放主图）--------------------
library(tidyverse)
library(ggpubr)

key_pathways <- c(
  "Synaptic vesicle cycle", 
  "Axon guidance",
  "Dopaminergic synapse", 
  "Cholinergic synapse",
  "Glutamatergic synapse",
  "Adipocytokine signaling pathway", 
  "GABAergic synapse",
  "Serotonergic synapse", 
  "Viral protein interaction with cytokine and cytokine receptor",
  "Cytokine-cytokine receptor interaction",
  "Inflammatory bowel disease"
)

# 防御式检查
stopifnot(all(key_pathways %in% rownames(gsva_es)))

plot_df <- as.data.frame(t(gsva_es[key_pathways, ]))
plot_df$Group <- meta$Group

plot_df_long <- plot_df %>%
  pivot_longer(cols = -Group, names_to = "Pathway", values_to = "Score")

ggplot(plot_df_long, aes(Group, Score, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  facet_wrap(~Pathway, scales = "free_y", ncol = 3) +
  stat_compare_means(method = "t.test", label = "p.signif") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.text = element_text(size = 8)
  )


valid_pathways <- rownames(gsva_es)
common_pathways <- intersect(valid_pathways, names(selected_gene_sets_list))

length(common_pathways)
head(common_pathways)

target_pathway <- "Axon guidance"
stopifnot(target_pathway %in% rownames(gsva_es))
stopifnot(target_pathway %in% names(selected_gene_sets_list))
pathway_genes <- selected_gene_sets_list[[target_pathway]]

length(pathway_genes)
head(pathway_genes)
library(readr)

interaction_data_tsv <- read_tsv(
  file = "string_interactions2.tsv",
  show_col_types = FALSE # 打开tsv表格去除node1前面的#
)
ppi_1hop <- interaction_data_tsv %>%
  filter(
    node1 %in% pathway_genes | node2 %in% pathway_genes
  ) %>%
  filter(combined_score >= 400)   # 可调

filtered_interactions <- interaction_data_tsv %>%
  filter(
    node1 %in% pathway_genes |
      node2 %in% pathway_genes
  )
library(igraph)

# 1. 从数据框构建图对象
#   - directed = FALSE 建立无向图（通常用于共表达或 PPI）
#   - 如果 interaction_data 有 Weight 列，可以添加 edge.attr = TRUE
g <- graph_from_data_frame(d = filtered_interactions, 
                           
                           directed = FALSE)

# 2. 检查图的概况
print(g)
# 结果应显示 V (Vertices, 顶点数) 和 E (Edges, 边数)
# 您可以继续运行以下代码：
# -----------------------------------------------------

# 1. 计算度中心性
deg_centrality <- degree(g, mode = "all")
deg_df <- data.frame(
  GeneID = names(deg_centrality),
  Degree = deg_centrality
)

# 2. 计算介数中心性
bet_centrality <- betweenness(g, directed = FALSE)
bet_df <- data.frame(
  GeneID = names(bet_centrality),
  Betweenness = bet_centrality
)

# 3. 合并并排序，识别 Hub Genes
centrality_df <- full_join(deg_df, bet_df, by = "GeneID")
critical_genes_ranked <- centrality_df %>%
  arrange(desc(Betweenness))

head(critical_genes_ranked, 30)
write.csv(critical_genes_ranked, 
          "Cytokine-cytokine receptor interaction.csv", 
          row.names = FALSE)
#可视化
library(tidygraph) 

# 1. 重新计算并附加所有节点的中心性分数
#    这一步假设您之前只对结果进行了截取，现在我们需要完整的向量
V(g)$Degree <- degree(g, mode = "all")
V(g)$Betweenness <- betweenness(g, directed = FALSE)

# 2. 标记 Top 20 基因，用于在图中突出显示和标注
top_10_genes <- head(critical_genes_ranked$GeneID, 30)
V(g)$is_hub <- ifelse(V(g)$name %in% top_10_genes, TRUE, FALSE)
library(ggraph)
library(ggplot2)

# 将 igraph 对象转换为 ggraph 兼容的 tidygraph 对象
g_tidy <- as_tbl_graph(g)

# 绘制网络图
ggraph(g_tidy, layout = 'fr') + # 使用 'fr' (Force-directed) 布局，让节点像弹簧一样互相拉扯/排斥，形成自然的聚类
  
  # 绘制边 (Edges)
  geom_edge_fan(
    aes(alpha = combined_score), # 边的透明度由 combined_score (权重) 决定
    show.legend = FALSE, 
    width = 0.3, 
    color = "grey60"
  ) +
  
  # 绘制节点 (Nodes)
  geom_node_point(
    aes(size = Degree,                 
        # === 核心修改在这里 ===
        # 对 Betweenness 应用 log10 转换，压缩数值范围
        color = log2(Betweenness + 1), 
        fill = log2(Betweenness + 1)),
    shape = 21,                        
    stroke = 0.8,
    alpha = 0.9
  ) +
  
  # 标注 Top 10 Hub 基因
  geom_node_text(
    aes(label = ifelse(is_hub, name, NA_character_)), # 仅标注被标记为 hub 的基因
    repel = TRUE,                                    # 使用 repel 避免标签重叠
    fontface = "bold", 
    size = 4,
    bg.colour = "white"
  ) +
  
  # 设置节点大小的比例尺
  scale_size_continuous(range = c(2, 10)) + 
  # 设置节点颜色的比例尺 (使用 viridis 包的颜色)
  scale_color_viridis_c(option = "magma") +
  scale_fill_viridis_c(option = "magma") +
  
  # 修改颜色比例尺的标题，以反映 log 转换
  labs(
    title = "KEGG Neuroactive Ligand-Receptor Interaction Network Hub Analysis",
    subtitle = "节点大小: Degree Centrality",
    color = "log10(Betweenness)",  # 更新图例标题
    fill = "log10(Betweenness)"    # 更新图例标题
  ) +
  theme_graph()
# -----------------------------------------------------
