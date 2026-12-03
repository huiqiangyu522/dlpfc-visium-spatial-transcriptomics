# 从项目根目录运行：Rscript scripts/03_expression_clustering.R 151507
# 交互运行时可直接使用第 02 步过滤后的 spe。
library(SpatialExperiment)
library(scrapper)
library(ggspavis)
library(ggplot2)
library(patchwork)
library(pheatmap)

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("用法：Rscript scripts/03_expression_clustering.R 切片编号")
if (length(args) == 1L) {
  spe <- readRDS(file.path("work", paste0(args[1], "_qc.rds")))
} else if (!exists("spe")) {
  stop("请先读入第 02 步的 QC 对象，或在命令行提供切片编号。")
}
sample_id <- unique(sub("^sample_", "", as.character(spe$sample_id)))
stopifnot(length(sample_id) == 1L, !is.na(sample_id), nzchar(sample_id))
if (length(args) && sample_id != args[1]) stop("输入对象与指定的切片编号不一致。")
fig_dir <- file.path("results", "figures", sample_id)
tab_dir <- file.path("results", "tables", sample_id)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("work", showWarnings = FALSE)

# Normalization
# calculate logcounts using library size factors
spe <- normalizeRnaCounts.se(spe)

summary(sf <- sizeFactors(spe))

size_factor_table <- data.frame(barcode = colnames(spe), size_factor = sf)
write.table(size_factor_table, file.path(tab_dir, "size_factors.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
sf_hist <- hist(sf, breaks=20, plot=FALSE)
png(file.path(fig_dir, "size_factors.png"), width = 6, height = 4.5,
    units = "in", res = 220)
tryCatch(plot(sf_hist, main="Histogram of size factors", xlab="sf"), finally = dev.off())
if (interactive()) plot(sf_hist, main="Histogram of size factors", xlab="sf")

assayNames(spe)

# Feature selection (HVGs)
# remove mitochondrial genes
is_mito <- grepl("(^MT-)|(^mt-)", rowData(spe)$gene_name)
spe <- spe[!is_mito, ]
dim(spe)

# fit mean-variance relationship and select top HVGs
spe <- chooseRnaHvgs.se(
  spe,
  top=ceiling(0.1 * nrow(spe)),
  more.var.args=list(use.min.width=TRUE))

# select top HVGs
hvg <- rownames(spe)[rowData(spe)$hvg]
length(hvg)
hvg_table <- data.frame(gene_id = hvg, gene_name = rowData(spe)$gene_name[match(hvg, rownames(spe))])
write.table(hvg_table, file.path(tab_dir, "highly_variable_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)


# 降维
# using 'scrapper' package
set.seed(123)
spe <- runPca.se(spe, features=hvg, number=50)

colnames(reducedDim(spe, "PCA")) <- paste0(
  "PC", seq_len(ncol(reducedDim(spe, "PCA"))))
spe <- runUmap.se(spe, reddim.type="PCA")
colnames(reducedDim(spe, "UMAP")) <- paste0("UMAP", 1:2)

# embeddings are matrices with
# rows = cells, columns = dims.
sapply(reducedDims(spe), dim)

# Clustering聚类
# graph-based clustering
set.seed(123)
spe <- clusterGraph.se(
  spe,
  num.neighbors=10,
  method="leiden",
  resolution=1,
  reddim.type="PCA",
  output.name="label")
table(spe$label)

# store cluster labels in column 'label' in colData
colLabels(spe) <- factor(spe$label)
cluster_sizes <- as.data.frame(table(cluster = spe$label), responseName = "n_spots")
write.table(cluster_sizes, file.path(tab_dir, "cluster_sizes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# plot cluster labels & annotated reference labels in space
n_clusters <- nlevels(colLabels(spe))
cluster_palette <- if (n_clusters <= 7) "libd_layer_colors" else grDevices::hcl.colors(n_clusters, "Dark 3")
p_spatial <- plotCoords(spe, annotate="label", pal=cluster_palette) +
  plotCoords(spe, annotate="ground_truth", pal="libd_layer_colors")
ggsave(file.path(fig_dir, "spatial_clusters_and_layers.png"), plot = p_spatial,
       width = 11, height = 5, dpi = 220)
if (interactive()) print(p_spatial)

# plot cluster labels in UMAP dimensions
p_umap <- plotDimRed(spe, plot_type="UMAP", annotate="label", pal=cluster_palette)
ggsave(file.path(fig_dir, "umap_clusters.png"), plot = p_umap,
       width = 6, height = 5, dpi = 220)
if (interactive()) print(p_umap)

cluster_layers <- table(cluster = spe$label, layer = spe$ground_truth, useNA = "ifany")
write.table(as.data.frame(cluster_layers, responseName = "n"),
            file.path(tab_dir, "cluster_by_layer.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Marker genes
# using scrapper package
mgs <- scoreMarkers.se(spe, groups=spe$label)
saveRDS(mgs, file.path("work", paste0(sample_id, "_marker_scores.rds")))
top <- lapply(mgs, \(df) rownames(df)[df$cohens.d.min.rank <= 2])
top_table <- do.call(rbind, lapply(names(top), function(k) {
  genes <- top[[k]]
  df <- mgs[[k]]
  data.frame(cluster = rep(k, length(genes)), gene_id = genes,
             gene_name = rowData(spe)$gene_name[match(genes, rownames(spe))],
             cohens.d.min.rank = df$cohens.d.min.rank[match(genes, rownames(df))])
}))
write.table(top_table, file.path(tab_dir, "top_markers_by_cluster.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
length(top <- unique(unlist(top)))

pbs <- aggregateAcrossCells.se(
  spe[top, ], factors=spe$label, assay.type="logcounts")

means <- t(t(assay(pbs, "sums")) / pbs$counts)

# use gene symbols as feature names
mtx <- t(means)
colnames(mtx) <- rowData(pbs)$gene_name
heatmap_means <- data.frame(gene_id = rownames(pbs), gene_name = rowData(pbs)$gene_name,
                            as.matrix(means), check.names = FALSE)
write.table(heatmap_means, file.path(tab_dir, "marker_mean_logcounts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# plot using pheatmap package
p_markers <- pheatmap(mat=mtx, scale="column", silent=TRUE)
ggsave(file.path(fig_dir, "marker_heatmap.png"), plot = p_markers$gtable,
       width = max(8, 2 + 0.25 * ncol(mtx)), height = max(4.5, 2 + 0.4 * nrow(mtx)),
       limitsize = FALSE, dpi = 220)
if (interactive()) print(p_markers)

table(spe$label, useNA = "ifany")
table(spe$ground_truth, useNA = "ifany")

saveRDS(spe, file.path("work", paste0(sample_id, "_clustered.rds")))
