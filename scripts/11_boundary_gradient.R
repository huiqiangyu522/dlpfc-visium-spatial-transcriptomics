#!/usr/bin/env Rscript
# 从项目根目录运行：
# Rscript scripts/11_boundary_gradient.R 151507 151673
# 可选参数：--out-dir=results/boundary_gradient --bin-um=100 --min-spots=10

args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat("Rscript scripts/11_boundary_gradient.R [151507] [151673]\n",
      "  [--out-dir=results/boundary_gradient] [--bin-um=100] [--min-spots=10]\n",
      sep = "")
  quit(save = "no")
}

option <- function(name, default) {
  matches <- args[startsWith(args, paste0(name, "="))]
  if (length(matches) > 1L) stop("参数重复：", name)
  if (!length(matches)) return(default)
  value <- substring(matches, nchar(name) + 2L)
  if (!nzchar(value)) stop("参数不能为空：", name)
  value
}

sections <- c("151507", "151673")
ids <- args[!startsWith(args, "--")]
if (!length(ids)) ids <- sections
if (anyDuplicated(ids) || !all(ids %in% sections)) {
  stop("请提供不同的切片编号 151507 或 151673。")
}
flags <- args[startsWith(args, "--")]
if (any(!grepl("^--(out-dir|bin-um|min-spots)=", flags))) {
  stop("未知参数。请使用 --help 查看用法。")
}
out_dir <- option("--out-dir", "results/boundary_gradient")
bin_width <- suppressWarnings(as.numeric(option("--bin-um", 100)))
min_spots <- suppressWarnings(as.numeric(option("--min-spots", 10)))
if (!is.finite(bin_width) || bin_width <= 0 || !is.finite(min_spots) ||
    min_spots < 1 || min_spots != floor(min_spots)) {
  stop("--bin-um 必须为正数，--min-spots 必须为正整数。")
}
if (!file.exists("spatial_transcriptomics.Rproj")) {
  stop("请从空间转录组项目根目录运行。")
}

packages <- c("SpatialExperiment", "SummarizedExperiment", "SingleCellExperiment",
              "spdep", "igraph", "ggplot2", "patchwork")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("缺少 R 包：", paste(missing, collapse = ", "))
library(ggplot2)

focus_layers <- c("L5", "L6", "WM")
boundary_pairs <- list("L5/L6" = c("L5", "L6"), "L6/WM" = c("L6", "WM"))
spot_pitch_um <- 100
neighbor_multiplier <- 1.25
feature_labels <- c(Oligo = "Estimated Oligo weight", MOBP = "MOBP logcounts",
                    PCP4 = "PCP4 logcounts")

read_tsv <- function(path, fields, character_fields) {
  if (!file.exists(path)) stop("缺少输入文件：", path)
  classes <- setNames(rep("character", length(character_fields)), character_fields)
  d <- read.delim(path, colClasses = classes, check.names = FALSE)
  missing_fields <- setdiff(fields, names(d))
  if (length(missing_fields)) {
    stop(path, " 缺少列：", paste(missing_fields, collapse = ", "))
  }
  d
}

check_barcodes <- function(x, source) {
  if (!length(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
    stop(source, " 的 barcode 为空、缺失或重复。")
  }
}

same_values <- function(x, y) {
  isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-8))
}

read_section <- function(id, weights) {
  label_path <- file.path("results", "layer_evaluation", id, "spot_labels.tsv")
  spots <- read_tsv(label_path, c("barcode", "x", "y", "layer"), c("barcode", "layer"))
  spots <- spots[, c("barcode", "x", "y", "layer")]
  xy <- as.matrix(spots[, c("x", "y")])
  check_barcodes(spots$barcode, label_path)
  if (!is.numeric(xy) || any(!is.finite(xy)) || anyDuplicated(xy, MARGIN = 1L)) {
    stop(id, " 的 spot 坐标无效或重复。")
  }

  w <- weights[weights$section %in% id, ]
  check_barcodes(w$barcode, paste(id, "RCTD"))
  w_index <- match(spots$barcode, w$barcode)
  if (anyNA(w_index) || nrow(w) != nrow(spots)) {
    stop(id, " 的第 04 步和第 09 步 barcode 不一致。")
  }
  w <- w[w_index, ]
  if (!same_values(as.matrix(w[, c("x", "y")]), xy) ||
      !identical(w$layer, spots$layer)) {
    stop(id, " 的第 04 步和第 09 步坐标或人工层不一致。")
  }
  estimated <- w$rctd_status %in% "estimated"
  if (any(!is.finite(w$Oligo[estimated]) | w$Oligo[estimated] < 0 |
          w$Oligo[estimated] > 1)) {
    stop(id, " 有效 RCTD spot 的 Oligo 权重超出 0–1。")
  }
  spots$rctd_status <- w$rctd_status
  spots$Oligo <- ifelse(estimated, w$Oligo, NA_real_)

  input <- file.path("work", paste0(id, "_clustered.rds"))
  if (!file.exists(input)) stop("缺少第 03 步对象：", input)
  spe <- readRDS(input)
  if (!inherits(spe, "SpatialExperiment")) stop(input, " 不是 SpatialExperiment。")
  count_index <- match(spots$barcode, colnames(spe))
  coords <- SpatialExperiment::spatialCoords(spe)
  coord_names <- c("pxl_col_in_fullres", "pxl_row_in_fullres")
  if (anyNA(count_index) || anyDuplicated(colnames(spe)) || ncol(spe) != nrow(spots) ||
      !all(coord_names %in% colnames(coords)) ||
      !same_values(coords[count_index, coord_names], xy)) {
    stop(id, " 的第 03 步和第 04 步 spot 或坐标不一致。")
  }
  symbols <- SummarizedExperiment::rowData(spe)$gene_name
  size_factors <- SingleCellExperiment::sizeFactors(spe)[count_index]
  if (length(size_factors) != nrow(spots) || any(!is.finite(size_factors) | size_factors <= 0)) {
    stop(id, " 缺少有效的 size factor。")
  }
  counts <- SummarizedExperiment::assay(spe, "counts", withDimnames = FALSE)
  for (gene in c("MOBP", "PCP4")) {
    row <- which(symbols %in% gene)
    if (length(row) != 1L) stop(id, " 中的基因符号 ", gene, " 缺失或重复。")
    spots[[gene]] <- log2(1 + as.numeric(counts[row, count_index]) / size_factors)
  }
  spots$section <- id
  spots
}

make_edges <- function(spots) {
  xy <- as.matrix(spots[, c("x", "y")])
  nearest <- spdep::knearneigh(xy, k = 1)$nn[, 1L]
  pitch_px <- median(sqrt(rowSums((xy - xy[nearest, , drop = FALSE])^2)))
  um_per_pixel <- spot_pitch_um / pitch_px
  nb <- spdep::dnearneigh(xy, d1 = 0, d2 = neighbor_multiplier * pitch_px)
  from <- rep(seq_along(nb), lengths(nb))
  to <- unlist(nb, use.names = FALSE)
  keep <- from < to
  from <- from[keep]
  to <- to[keep]
  edges <- data.frame(
    from = from, to = to,
    length_um = sqrt(rowSums((xy[from, , drop = FALSE] - xy[to, , drop = FALSE])^2)) *
      um_per_pixel
  )
  list(edges = edges, pitch_px = pitch_px, um_per_pixel = um_per_pixel)
}

measure_boundary <- function(spots, geometry, boundary, pair) {
  id <- spots$section[1L]
  layer_index <- match(spots$layer, focus_layers)
  included <- which(!is.na(layer_index))
  side <- ifelse(layer_index < match(pair[2L], focus_layers), -1, 1)
  edges <- geometry$edges
  edges <- edges[edges$from %in% included & edges$to %in% included, ]
  from_layer <- spots$layer[edges$from]
  to_layer <- spots$layer[edges$to]
  forward <- from_layer == pair[1L] & to_layer == pair[2L]
  reverse <- from_layer == pair[2L] & to_layer == pair[1L]
  crossing <- edges[forward | reverse, ]
  if (!nrow(crossing)) stop(id, " 的 ", boundary, " 没有直接相邻的跨界 spot。")

  shallow <- c(edges$from[forward], edges$to[reverse])
  deep <- c(edges$to[forward], edges$from[reverse])
  boundary_edges <- data.frame(
    section = id, boundary = boundary,
    shallow_barcode = spots$barcode[shallow], deep_barcode = spots$barcode[deep],
    x = (spots$x[shallow] + spots$x[deep]) / 2,
    y = (spots$y[shallow] + spots$y[deep]) / 2
  )

  # 用一个虚拟起点表示所有跨界边中点。到边两端的距离均为半条边。
  # 从边界沿同一侧的组织邻接边行走，保留被 QC 缺口隔开的 spot 为 NA。
  internal <- edges[side[edges$from] == side[edges$to], ]
  graph_edges <- rbind(
    data.frame(from = as.character(internal$from), to = as.character(internal$to),
               weight = internal$length_um),
    data.frame(from = ".boundary", to = as.character(c(crossing$from, crossing$to)),
               weight = rep(crossing$length_um / 2, 2L))
  )
  vertices <- data.frame(name = c(".boundary", as.character(included)))
  graph <- igraph::graph_from_data_frame(graph_edges, directed = FALSE, vertices = vertices)
  distance <- as.numeric(igraph::distances(graph, v = ".boundary",
                                          to = as.character(included)))
  distance[!is.finite(distance)] <- NA_real_
  points <- spots[included, ]
  points$boundary <- boundary
  points$signed_distance_um <- distance * side[included]
  qc <- data.frame(
    section = id, boundary = boundary, median_nearest_px = geometry$pitch_px,
    um_per_pixel = geometry$um_per_pixel, n_boundary_edges = nrow(boundary_edges),
    n_spots = nrow(points), n_reachable = sum(!is.na(distance)),
    n_unreachable = sum(is.na(distance))
  )
  list(points = points, boundary_edges = boundary_edges, qc = qc)
}

summarize_bins <- function(points) {
  d <- do.call(rbind, lapply(names(feature_labels), function(feature) {
    data.frame(points[, c("section", "boundary", "signed_distance_um")],
               feature = feature, value = points[[feature]])
  }))
  d <- d[is.finite(d$signed_distance_um) & is.finite(d$value), ]
  d$bin <- floor(d$signed_distance_um / bin_width)
  groups <- split(d, d[c("section", "boundary", "feature", "bin")], drop = TRUE)
  bins <- do.call(rbind, lapply(groups, function(z) {
    data.frame(z[1L, c("section", "boundary", "feature", "bin")],
               bin_lower_um = z$bin[1L] * bin_width,
               bin_upper_um = (z$bin[1L] + 1) * bin_width,
               bin_center_um = (z$bin[1L] + 0.5) * bin_width,
               n_spots = nrow(z), mean = mean(z$value), median = median(z$value))
  }))
  compare_group <- interaction(bins$boundary, bins$feature, bins$bin, drop = TRUE)
  bins$shared_support <- as.logical(ave(
    bins$n_spots, compare_group,
    FUN = function(n) length(n) == length(ids) && all(n >= min_spots)
  ))
  bins[order(bins$boundary, bins$feature, bins$bin, match(bins$section, ids)), ]
}

plot_maps <- function(sections_data, points, edges) {
  limit <- max(abs(points$signed_distance_um), na.rm = TRUE)
  panels <- lapply(ids, function(id) {
    lapply(names(boundary_pairs), function(boundary) {
      base <- sections_data[[id]]
      p <- points[points$section == id & points$boundary == boundary, ]
      e <- edges[edges$section == id & edges$boundary == boundary, ]
      ggplot(base, aes(x, y)) +
        geom_point(colour = "grey90", size = 0.65) +
        geom_point(data = p, aes(colour = signed_distance_um), size = 0.85) +
        geom_point(data = e, colour = "#232323", size = 0.55) +
        scale_colour_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                               limits = c(-limit, limit), na.value = "grey70") +
        scale_y_reverse() + coord_equal() + theme_void() +
        labs(title = paste(id, "|", boundary), colour = "Signed distance (µm)")
    })
  })
  patchwork::wrap_plots(unlist(panels, recursive = FALSE), ncol = 2, guides = "collect") +
    patchwork::plot_annotation(caption = "Dark dots mark midpoints of adjacent spots across the boundary.")
}

plot_trends <- function(bins) {
  d <- bins[bins$shared_support, ]
  if (!nrow(d)) {
    return(ggplot() + theme_void() +
             annotate("text", x = 0, y = 0, label = "No distance bins meet the shared support threshold."))
  }
  d$feature <- factor(d$feature, levels = names(feature_labels), labels = feature_labels)
  d <- d[order(d$bin), ]
  series <- interaction(d$section, d$boundary, d$feature, drop = TRUE)
  d$segment <- ave(d$bin, series, FUN = function(b) cumsum(c(TRUE, diff(b) != 1L)))
  ggplot(d, aes(bin_center_um, mean, colour = section,
                group = interaction(section, segment))) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_line(data = d[duplicated(interaction(series, d$segment)) |
                         duplicated(interaction(series, d$segment), fromLast = TRUE), ]) +
    geom_point(aes(size = n_spots)) +
    facet_grid(feature ~ boundary, scales = "free_y") +
    scale_colour_manual(values = c("151507" = "#2166ac", "151673" = "#b2182b")) +
    theme_minimal() +
    theme(legend.position = "bottom") +
    labs(x = "Signed distance to boundary (µm)", y = "Bin mean", colour = "Section",
         size = "Spots", caption = paste("Bins with at least", min_spots, "spots in each requested section."))
}

write_tsv <- function(d, name) {
  write.table(d, file.path(out_dir, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}

weights <- read_tsv("results/RCTD/spot_weights_and_layers.tsv",
                    c("section", "barcode", "x", "y", "layer", "rctd_status", "Oligo"),
                    c("section", "barcode", "layer", "rctd_status"))
sections_data <- setNames(lapply(ids, read_section, weights = weights), ids)
measured <- lapply(sections_data, function(spots) {
  geometry <- make_edges(spots)
  Map(function(name, pair) measure_boundary(spots, geometry, name, pair),
      names(boundary_pairs), boundary_pairs)
})
measured <- unlist(measured, recursive = FALSE)
points <- do.call(rbind, lapply(measured, `[[`, "points"))
edges <- do.call(rbind, lapply(measured, `[[`, "boundary_edges"))
qc <- do.call(rbind, lapply(measured, `[[`, "qc"))
bins <- summarize_bins(points)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv(points, "spot_gradients.tsv")
write_tsv(edges, "boundary_edges.tsv")
write_tsv(qc, "boundary_qc.tsv")
write_tsv(bins, "distance_bins.tsv")
ggsave(file.path(out_dir, "boundary_distance_maps.png"), plot_maps(sections_data, points, edges),
       width = 10, height = 4.2 * length(ids), dpi = 240, bg = "white")
ggsave(file.path(out_dir, "boundary_feature_trends.png"), plot_trends(bins),
       width = 10, height = 8, dpi = 240, bg = "white")
print(qc, row.names = FALSE)
message("边界梯度结果已保存至 ", normalizePath(out_dir))
