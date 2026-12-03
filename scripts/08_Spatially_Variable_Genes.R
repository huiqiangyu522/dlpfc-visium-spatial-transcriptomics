
library(spdep)
rank_spatial_genes <- function(spe) {
  # 获取坐标
  coord_cols <- c("pxl_col_in_fullres", "pxl_row_in_fullres")
  xy <- SpatialExperiment::spatialCoords(spe)[, coord_cols, drop = FALSE]
  
  stopifnot(nrow(xy) == ncol(spe), nrow(xy) > 2L,
            all(is.finite(xy)), anyDuplicated(xy, MARGIN = 1L) == 0L)
  
  # 只用坐标建图。每张切片估计自己的 spot 间距
  nearest <- spdep::knearneigh(xy, k = 1)$nn[, 1L]
  spacing <- median(sqrt(rowSums((xy - xy[nearest, , drop = FALSE])^2)))
  # 指定范围
  nb <- spdep::dnearneigh(xy, d1 = 0, d2 = 1.25 * spacing)
  
  degree <- spdep::card(nb)
  print(table(degree))
  # 选择邻居数大于0的
  keep_spot <- degree > 0L
  stopifnot(sum(keep_spot) > 2L)
  # style = "B" 给每对邻居相同的权重
  weights <- spdep::nb2listw(subset(nb, keep_spot), style = "B")
  # 统计总数
  n <- sum(keep_spot)
  # 计算 Moran’s I 所需的空间权重
  weight_sum <- spdep::Szero(weights)
  
  # 用原始计数过滤，再用 logcounts 打分
  raw <- SummarizedExperiment::assay(spe, "counts", withDimnames = FALSE)
  sf <- SingleCellExperiment::sizeFactors(spe)
  stopifnot(length(sf) == ncol(raw), all(is.finite(sf) & sf > 0))
  
  if (!all(keep_spot)) {
    raw <- raw[, keep_spot, drop = FALSE]
    sf <- sf[keep_spot]
  }
  
  n_detected <- MatrixGenerics::rowSums(raw >= 3L)
  genes <- which(n_detected >= ceiling(0.01 * n))
  stopifnot(length(genes) > 0L)
  
  moran_i <- vapply(genes, function(i) {
    x <- log2(1 + as.numeric(raw[i, ]) / sf)
    if (all(x == x[1L])) return(NA_real_)
    
    spdep::moran(x, listw = weights, n = n, S0 = weight_sum)$I
  }, numeric(1))
  
  result <- data.frame(
    gene_id = rownames(spe)[genes],
    n_spots_ge3 = n_detected[genes],
    moran_i = moran_i
  )
  result[order(result$moran_i, decreasing = TRUE, na.last = NA), ]
}

spe_151507 <- readRDS("work/151507_clustered.rds")
svg_151507 <- rank_spatial_genes(spe_151507)
head(svg_151507, 10)


spe_151673 <- readRDS("work/151673_clustered.rds")
svg_151673 <- rank_spatial_genes(spe_151673)

head(svg_151673, 10)

svg_shared <- merge(
  svg_151507, svg_151673,
  by = "gene_id",
  suffixes = c("_151507", "_151673")
)

nrow(svg_shared)  # 两张切片都有 Moran's I 分数的基因数

cor(svg_shared$moran_i_151507, svg_shared$moran_i_151673,
    method = "spearman")


# Moran's I 越大，名次越靠前
svg_shared$rank_151507 <- rank(-svg_shared$moran_i_151507, ties.method = "min")
svg_shared$rank_151673 <- rank(-svg_shared$moran_i_151673, ties.method = "min")

# 取两个名次中较大的一个，例如第 10 和第 12 名取 12
svg_shared$worst_rank <- pmax(svg_shared$rank_151507, svg_shared$rank_151673)
svg_shared$mean_rank <- (svg_shared$rank_151507 + svg_shared$rank_151673) / 2

top_n <- ceiling(0.10 * nrow(svg_shared))
svg_top_both <- subset(svg_shared, worst_rank <= top_n)

# 较差名次相同时，优先选平均名次更靠前的基因
svg_top_both <- svg_top_both[
  order(svg_top_both$worst_rank, svg_top_both$mean_rank), ]

head(svg_top_both[, c("gene_id",
                      "moran_i_151507", "moran_i_151673",
                      "rank_151507", "rank_151673")], 6)

# 将基因画会空间图
library(ggplot2)

sections <- list("151507" = spe_151507, "151673" = spe_151673)
layer_levels <- c(paste0("L", 1:6), "WM")

get_gene_spots <- function(spe, section, gene_id) {
  i <- match(gene_id, rownames(spe))
  if (is.na(i)) stop("找不到基因 ", gene_id, "，切片 ", section)
  
  xy <- SpatialExperiment::spatialCoords(spe)
  raw <- SummarizedExperiment::assay(spe, "counts", withDimnames = FALSE)
  sf <- SingleCellExperiment::sizeFactors(spe)
  
  layer <- spe$ground_truth
  if (is.null(layer)) layer <- spe$spatialLIBD
  layer <- sub("^Layer[[:space:]]*", "L", trimws(as.character(layer)),
               ignore.case = TRUE)
  
  umi <- as.numeric(raw[i, ])
  data.frame(
    section = section,
    x = xy[, "pxl_col_in_fullres"],
    y = xy[, "pxl_row_in_fullres"],
    layer = factor(layer, levels = layer_levels),
    logcounts = log2(1 + umi / sf),
    detected = umi > 0
  )
}

plot_svg <- function(gene_id) {
  d <- do.call(rbind, lapply(names(sections), function(id) {
    get_gene_spots(sections[[id]], id, gene_id)
  }))
  
  # 同一基因的两张切片共用色阶
  expr_limits <- c(0, max(d$logcounts))
  
  panels <- lapply(split(d, d$section), function(z) {
    base <- ggplot(z, aes(x, y)) +
      scale_y_reverse() + coord_fixed() + theme_void()
    
    p_layer <- base +
      geom_point(aes(colour = layer), size = 0.65) +
      scale_colour_discrete(drop = FALSE, na.value = "grey85") +
      labs(title = paste(z$section[1], "| Manual layers"), colour = "Layer")
    
    p_expr <- base +
      geom_point(aes(colour = logcounts), size = 0.65) +
      scale_colour_viridis_c(limits = expr_limits) +
      labs(title = paste(z$section[1], "| Expression"), colour = "logcounts")
    
    list(p_layer, p_expr)
  })
  
  p <- patchwork::wrap_plots(unlist(panels, recursive = FALSE), ncol = 2)
  ref <- sections[["151507"]]
  i <- match(gene_id, rownames(ref))
  gene_symbol <- as.character(SummarizedExperiment::rowData(ref)$gene_name[i])
  
  # 如果没有可用的基因符号，标题就显示 Ensembl ID
  title <- gene_id
  if (length(gene_symbol) == 1L && !is.na(gene_symbol) && nzchar(gene_symbol)) {
    title <- gene_symbol
  }
  
  list(
    plot = p + patchwork::plot_annotation(title = title),
    spots = d
  )
}

g_MOBP <- plot_svg("ENSG00000168314")
g_MOBP$plot
layer_summary <- aggregate(
  cbind(logcounts, detected) ~ section + layer,
  data = g_MOBP$spots,
  FUN = mean
)

subset(layer_summary, layer %in% c("L5", "L6", "WM"))


# 寻找5/6层差异基因
# 复用前面定义的 get_gene_spots() 和 sections
l5l6_delta <- function(gene_id, section) {
  d <- get_gene_spots(sections[[section]], section, gene_id)
  layer_means <- tapply(d$logcounts, d$layer, mean)
  unname(layer_means["L6"] - layer_means["L5"])
}

l5l6 <- data.frame(
  gene_id = svg_shared$gene_id,
  delta_151507 = vapply(svg_shared$gene_id, l5l6_delta, numeric(1),
                        section = "151507"),
  delta_151673 = vapply(svg_shared$gene_id, l5l6_delta, numeric(1),
                        section = "151673")
)

# 两个差值都为正表示两张切片均偏向 L6，都为负表示均偏向 L5
l5l6 <- subset(l5l6, delta_151507 * delta_151673 > 0)
l5l6$min_abs_delta <- pmin(abs(l5l6$delta_151507), abs(l5l6$delta_151673))
l5l6 <- l5l6[order(l5l6$min_abs_delta, decreasing = TRUE), ]

head(l5l6, 6)

g_PCP4 <- plot_svg("ENSG00000183036")
g_PCP4$plot
layer_summary <- aggregate(
  cbind(logcounts, detected) ~ section + layer,
  data = g_PCP4$spots,
  FUN = mean
)

subset(layer_summary, layer %in% c("L5", "L6", "WM"))

# 保存第 08 步空间变异基因结果
svg_dir <- file.path("results", "SVG")
dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)

# 为结果表添加基因符号，保留 Ensembl ID 作为匹配依据
add_gene_symbol <- function(tbl, spe) {
  gene_names <- as.character(SummarizedExperiment::rowData(spe)$gene_name)
  tbl$gene_symbol <- gene_names[match(tbl$gene_id, rownames(spe))]
  tbl[, c("gene_id", "gene_symbol",
          setdiff(names(tbl), c("gene_id", "gene_symbol"))), drop = FALSE]
}

# 保存两张主图。每张图包含两张切片的人工分层和基因表达
marker_results <- list(MOBP = g_MOBP, PCP4 = g_PCP4)

for (gene in names(marker_results)) {
  ggplot2::ggsave(
    filename = file.path(svg_dir, paste0(gene, "_spatial_expression.png")),
    plot = marker_results[[gene]]$plot,
    width = 11, height = 8.5, units = "in", dpi = 300, bg = "white"
  )
}

# 汇总两张主图对应的各层表达、检测比例和 spot 数
marker_layer_summary <- do.call(rbind, lapply(names(marker_results), function(gene) {
  d <- marker_results[[gene]]$spots
  d <- d[!is.na(d$layer), , drop = FALSE]
  
  layer_means <- aggregate(
    cbind(mean_logcounts = logcounts, detection_rate = detected) ~ section + layer,
    data = d, FUN = mean
  )
  layer_sizes <- aggregate(
    logcounts ~ section + layer,
    data = d, FUN = length
  )
  names(layer_sizes)[3L] <- "n_spots"
  
  out <- merge(layer_means, layer_sizes, by = c("section", "layer"))
  out$gene_symbol <- gene
  out[, c("gene_symbol", "section", "layer", "n_spots",
          "mean_logcounts", "detection_rate")]
}))

# 汇总两张切片的排名一致性和共同高排名基因数量
comparison_summary <- data.frame(
  n_genes_151507 = nrow(svg_151507),
  n_genes_151673 = nrow(svg_151673),
  n_shared_genes = nrow(svg_shared),
  spearman_rho = cor(
    svg_shared$moran_i_151507, svg_shared$moran_i_151673,
    method = "spearman"
  ),
  top_rank_cutoff = top_n,
  n_top_in_both = nrow(svg_top_both)
)

# 正差值表示 L6 平均表达更高，负差值表示 L5 平均表达更高
l5l6_export <- transform(
  l5l6,
  higher_layer = ifelse(delta_151507 > 0, "L6", "L5")
)

# 保存完整排名、跨切片比较、候选筛选和分层汇总
tables <- list(
  moran_rank_151507 = add_gene_symbol(
    transform(svg_151507, rank = rank(-moran_i, ties.method = "min")),
    spe_151507
  ),
  moran_rank_151673 = add_gene_symbol(
    transform(svg_151673, rank = rank(-moran_i, ties.method = "min")),
    spe_151673
  ),
  shared_gene_ranks = add_gene_symbol(svg_shared, spe_151507),
  top_genes_in_both_sections = add_gene_symbol(svg_top_both, spe_151507),
  cross_section_summary = comparison_summary,
  L5_L6_candidates = add_gene_symbol(l5l6_export, spe_151507),
  marker_layer_summary = marker_layer_summary
)

for (name in names(tables)) {
  write.table(
    tables[[name]],
    file = file.path(svg_dir, paste0(name, ".tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}
