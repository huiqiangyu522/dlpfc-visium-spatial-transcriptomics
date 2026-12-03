# 从项目根目录运行：Rscript scripts/02_spatial_qc.R 151507
# 交互运行时可直接使用第 01 步已读入的 spe。
library(SpatialExperiment)
library(scrapper)
library(ggspavis)
library(ggplot2)
library(patchwork)

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("用法：Rscript scripts/02_spatial_qc.R 切片编号")
if (length(args) == 1L) {
  spe <- readRDS(file.path("work", paste0(args[1], "_input.rds")))
} else if (!exists("spe")) {
  stop("请先读入单张切片的 spe，或在命令行提供切片编号。")
}
sample_id <- unique(sub("^sample_", "", as.character(spe$sample_id)))
stopifnot(length(sample_id) == 1L, !is.na(sample_id), nzchar(sample_id))
if (length(args) && sample_id != args[1]) stop("输入对象与指定的切片编号不一致。")
fig_dir <- file.path("results", "figures", sample_id)
tab_dir <- file.path("results", "tables", sample_id)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("work", showWarnings = FALSE)
n_input <- ncol(spe)

# subset to keep only spots over tissue
spe_tissue <- spe[, spe$in_tissue == 1]
dim(spe_tissue)

spe <- spe_tissue

# identify mitochondrial genes
nms <- rowData(spe)$gene_name
is_mito <- grepl("(^MT-)|(^mt-)", nms)
# grepl() 是 R 中用来逐个检查字符串是否匹配某个模式的函数。输入有几个字符串，就返回几个 TRUE 或 FALSE
table(is_mito)

nms[is_mito]

# calculate per-spot QC metrics and store in colData
spe <- quickRnaQc.se(spe, subsets=list(mito=is_mito))

names(colData(spe))

plot_qc_histograms <- function(spe) {
  has_cells <- "cell_count" %in% names(colData(spe)) && any(is.finite(spe$cell_count))
  old_par <- par(mfrow = c(1, if (has_cells) 4 else 3))
  on.exit(par(old_par))
  hist(spe$sum, xlab="sum", main="UMIs per spot")
  hist(spe$detected, xlab="detected", main="Genes per spot")
  hist(spe$subset.proportion.mito, xlab="proportion mito", main="Proportion mito UMIs")
  if (has_cells) hist(spe$cell_count, xlab="no. cells", main="No. cells per spot")
}
png(file.path(fig_dir, "qc_distributions.png"), width = 14, height = 4.2,
    units = "in", res = 220)
tryCatch(plot_qc_histograms(spe), finally = dev.off())
if (interactive()) plot_qc_histograms(spe)

# select global QC thresholds
spe$qc_lib_size <- spe$sum < 600
spe$qc_detected <- spe$detected < 400
spe$qc_mito <- spe$subset.proportion.mito > 0.28

# tabulate flagged cells
cd <- colData(spe)
qc <- grep("^qc", names(cd))
sapply(cd[qc], table)

# plot spatial distributions of discarded spots
p1 <- plotObsQC(spe, 
                plot_type="spot", 
                annotate="qc_lib_size") + 
  ggtitle("Library size (< threshold)")
p2 <- plotObsQC(spe, 
                plot_type="spot", 
                annotate="qc_detected") +
  ggtitle("Detected genes (< threshold)")
p3 <- plotObsQC(spe, 
                plot_type="spot", 
                annotate="qc_mito") + 
  ggtitle("Mito proportion (> threshold)")

p_flags <- wrap_plots(p1, p2, p3, nrow=1, guides="collect") & labs(col="discard")
ggsave(file.path(fig_dir, "qc_flags_spatial.png"), plot = p_flags,
       width = 13, height = 4.8, dpi = 220)
if (interactive()) print(p_flags)


# number of identified spots for each metric
ex <- cbind(spe$qc_lib_size, spe$qc_detected, spe$qc_mito)
apply(ex, 2, sum)

# combined set of identified spots
spe$discard <- rowSums(ex) > 0
table(spe$discard)

# check spatial pattern of discarded spots
p_discard <- plotObsQC(spe, plot_type="spot", annotate="discard")
ggsave(file.path(fig_dir, "qc_discard_spatial.png"), plot = p_discard,
       width = 6, height = 5, dpi = 220)
if (interactive()) print(p_discard)

# 在过滤前保存组织内所有 spot，包括随后剔除的点。
qc_cols <- c("sum", "detected", "subset.proportion.mito", "cell_count",
             "qc_lib_size", "qc_detected", "qc_mito", "discard")
qc_metrics <- as.data.frame(colData(spe)[, intersect(qc_cols, names(colData(spe))), drop = FALSE])
qc_metrics <- data.frame(barcode = colnames(spe), qc_metrics, check.names = FALSE)
write.table(qc_metrics, file.path(tab_dir, "qc_spot_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc_summary <- data.frame(
  sample_id = sample_id, input_spots = n_input, tissue_spots = ncol(spe),
  low_umi = sum(spe$qc_lib_size), low_genes = sum(spe$qc_detected),
  high_mito = sum(spe$qc_mito), discarded = sum(spe$discard), retained = sum(!spe$discard)
)
write.table(qc_summary, file.path(tab_dir, "qc_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# filter out low-quality spots
spe <- spe[, !spe$discard]
dim(spe)
saveRDS(spe, file.path("work", paste0(sample_id, "_qc.rds")))
