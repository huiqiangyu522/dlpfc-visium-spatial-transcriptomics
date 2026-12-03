# Run after step 04 on each section. Cluster IDs are local to their section.
# Rscript scripts/05_compare_sections.R 151673 151507
library(ggplot2)
ids <- commandArgs(trailingOnly = TRUE)
if (!length(ids)) ids <- c("151673", "151507")
if (length(ids) != 2L || anyDuplicated(ids)) stop("Provide two distinct section IDs.")

root <- file.path("results", "layer_evaluation")
out <- file.path("results", "section_comparison", paste(ids, collapse = "_vs_"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
layers <- c(paste0("L", 1:6), "WM")

# Within each section, describe the cluster distribution of every manual layer.
# Column denominators here are different from the row denominators in the 04 heatmap.
compare_layers <- function(id) {
  # 文件路径以及判断文件存在
  path <- file.path(root, id, "cluster_layer_counts.tsv")
  if (!file.exists(path)) stop("Run step 04 for section ", id, " first: ", path)
  # 读取文件，对layer传入因子
  d <- read.delim(path, colClasses = c(cluster = "character", layer = "character"))
  d$layer <- factor(d$layer, levels = layers)
  # 转换为交叉计数表
  n <- xtabs(n ~ cluster + layer, d)
  totals <- colSums(n)
  # 计算比例，2表示按列计算，除以总数
  p <- sweep(n, 2, ifelse(totals > 0, totals, NA_real_), "/")

  # Sum of the smaller proportions. 0 = disjoint clusters, 1 = same distribution.
  # 计算小比例之和，作为相似度
  pairs <- lapply(seq_len(length(layers) - 1L), function(i) {
    a <- layers[i]
    b <- layers[i + 1L]
    data.frame(section = id, pair = paste(a, b, sep = "/"), n_a = unname(totals[a]),
               n_b = unname(totals[b]), overlap = sum(pmin(p[, a], p[, b])))
  })
  # 以行合并
  do.call(rbind, pairs)
}
# 两个切片数据合并
comparison <- do.call(rbind, lapply(ids, compare_layers))
comparison$pair <- factor(comparison$pair, levels = unique(comparison$pair))
comparison$section <- factor(comparison$section, levels = ids)
write.table(comparison, file.path(out, "adjacent_layer_overlap.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
print(comparison, row.names = FALSE)

# Missing scores mean at least one layer had no annotated spots on that section.
comparison$display <- ifelse(is.na(comparison$overlap), "NA", sprintf("%.2f", comparison$overlap))
g <- ggplot(comparison, aes(pair, section, fill = overlap)) +
  geom_tile(color = "white") +
  geom_text(aes(label = display, color = overlap > 0.55), show.legend = FALSE) +
  scale_color_manual(values = c("TRUE" = "white", "FALSE" = "black"), na.value = "gray40") +
  scale_fill_gradient(low = "#f4f8fa", high = "#16557a", limits = c(0, 1), na.value = "grey85") +
  labs(title = "Do adjacent layers occupy the same expression clusters?",
       x = "Adjacent manual layers", y = "Tissue section", fill = "Overlap") +
  theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
ggsave(file.path(out, "adjacent_layer_overlap.png"), g, width = 8, height = 3.4, dpi = 220)
