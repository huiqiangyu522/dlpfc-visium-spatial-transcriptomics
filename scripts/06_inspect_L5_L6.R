# 在项目根目录运行：Rscript scripts/06_inspect_L5_L6.R 151673 151507
# 输入为 04 导出的两份 spot_labels.tsv。每行对应一个通过 QC 的 spot。
library(ggplot2)
library(patchwork)

ids <- commandArgs(trailingOnly = TRUE)
if (!length(ids)) ids <- c("151673", "151507")
if (length(ids) != 2L || anyDuplicated(ids)) {
  stop("请提供两个不同的切片编号，例如 151673 151507。")
}

focus_layers <- c("L5", "L6")
# 两张切片使用与 04 人工分层图一致的 L5、L6 颜色。
layer_colors <- c(L5 = "#168a98", L6 = "#4768b1")

plot_section <- function(id) {
  # 1. 读取一张切片的组织坐标、人工层和表达簇。
  path <- file.path("results", "layer_evaluation", id, "spot_labels.tsv")
  if (!file.exists(path)) stop("找不到 ", path, "。请先对该切片运行 04。")
  spots <- read.delim(path, stringsAsFactors = FALSE)
  required <- c("barcode", "x", "y", "cluster", "layer")
  missing_cols <- setdiff(required, names(spots))
  if (length(missing_cols)) {
    stop(path, " 缺少列：", paste(missing_cols, collapse = ", "))
  }
  if (anyDuplicated(spots$barcode) || anyNA(spots$barcode) ||
      !all(is.finite(spots$x)) || !all(is.finite(spots$y))) {
    stop(id, " 的 barcode 重复或缺失，或组织坐标无效，请检查输入。")
  }

  # 2. 保留完整切片作为底图，仅给人工标注为 L5/L6 的 spot 着色。
  spots$cluster <- factor(spots$cluster)
  focus <- spots[spots$layer %in% focus_layers, , drop = FALSE]
  focus$layer <- factor(focus$layer, levels = focus_layers)
  counts <- table(focus$layer)
  if (any(counts == 0L)) stop(id, " 缺少人工标注为 L5 或 L6 的 spot。")
  if (anyNA(focus$cluster)) stop(id, " 的 L5/L6 spot 缺少表达簇编号。")

  # 两幅图共用所有 spot 的坐标范围。原始图像的 y 坐标向下增大。
  tissue_map <- ggplot(spots, aes(x = x, y = y)) +
    geom_point(colour = "grey88", size = 0.60) +
    scale_y_reverse() + coord_fixed() +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "bottom",
      plot.margin = margin(6, 8, 6, 8)
    ) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 3)))

  # 3. 左图看人工层边界，右图看同一批 spot 在哪些位置共享表达簇。
  layer_map <- tissue_map +
    geom_point(data = focus, aes(colour = layer), size = 0.85) +
    scale_colour_manual(values = layer_colors) +
    labs(title = paste(id, "| Manual layers"), colour = "Layer")

  cluster_map <- tissue_map +
    geom_point(data = focus, aes(colour = cluster), size = 0.85) +
    scale_colour_discrete(limits = levels(spots$cluster),
                          breaks = levels(droplevels(focus$cluster))) +
    labs(title = paste(id, "| Expression clusters"), colour = "Cluster")

  message(sprintf("%s  L5 = %d spots, L6 = %d spots", id, counts["L5"], counts["L6"]))
  list(layer_map, cluster_map)
}

# 4. 按命令行顺序排成两行。每行两幅图的 spot 位置一一对应。
first <- plot_section(ids[1])
second <- plot_section(ids[2])
figure <- wrap_plots(c(first, second), ncol = 2, byrow = TRUE) +
  plot_annotation(
    title = "Spatial distribution of L5 and L6",
    caption = "Gray points show the remaining QC-passed spots. Cluster IDs are local to each section."
  )

out <- file.path("results", "section_comparison", paste(ids, collapse = "_vs_"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
output_file <- file.path(out, "L5_L6_spatial_comparison.png")
ggsave(output_file, plot = figure, width = 10, height = 9, dpi = 300, bg = "white")
message("已保存：", output_file)
