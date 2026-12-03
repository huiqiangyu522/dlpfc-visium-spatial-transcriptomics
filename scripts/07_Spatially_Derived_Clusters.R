# 在项目根目录运行。两张切片分别建图、降维和聚类，最后汇总比较。
# Rscript scripts/07_Spatially_Derived_Clusters.R 151673 151507
# 如需复核原参数网格，在命令末尾加 --grid。最终参数始终为 0.2 / 0.05。
library(SpatialExperiment)
library(Banksy)
library(ggplot2)
library(patchwork)
if (!requireNamespace("mclust", quietly = TRUE)) stop("计算 ARI 需要安装 mclust。")

args <- commandArgs(trailingOnly = TRUE)
run_grid <- "--grid" %in% args
ids <- args[args != "--grid"]
if (!length(ids)) ids <- c("151673", "151507")
if (length(ids) != 2L || anyDuplicated(ids) || !all(grepl("^[0-9]+$", ids))) {
  stop("用法：Rscript scripts/07_Spatially_Derived_Clusters.R 151673 151507 [--grid]")
}
inputs <- file.path("work", paste0(ids, "_clustered.rds"))
if (!all(file.exists(inputs))) stop("缺少第 03 步输出：", paste(inputs[!file.exists(inputs)], collapse = ", "))

final_lambda <- 0.2
final_resolution <- 0.05
lambdas <- if (run_grid) c(0.2, 0.4, 0.6) else final_lambda
resolutions <- if (run_grid) c(0.05, 0.10, 0.15) else final_resolution
n_pcs <- 50L
k_geom <- 18L
k_neighbors <- 10L
seed <- 123L
layers <- c(paste0("L", 1:6), "WM")
layer_colors <- c(L1 = "#b03a2e", L2 = "#dd7f19", L3 = "#bea82d", L4 = "#378451",
                  L5 = "#168a98", L6 = "#4768b1", WM = "#86468a")
# 两张切片 × 三个面板，单位为英寸。
figure_width <- 16
figure_height <- 10

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

manual_layers <- function(spe) {
  for (field in intersect(c("ground_truth", "spatialLIBD"), names(colData(spe)))) {
    x <- trimws(as.character(colData(spe)[[field]]))
    x[x %in% c("", "NA")] <- NA_character_
    if (all(is.na(x))) next
    x <- sub("^Layer[[:space:]]*([1-6])$", "L\\1", x, ignore.case = TRUE)
    unknown <- setdiff(unique(x[!is.na(x)]), layers)
    if (length(unknown)) stop(field, " 有未识别的分层标签：", paste(unknown, collapse = ", "))
    return(factor(x, levels = layers))
  }
  stop("找不到有效的人工分层，请检查 ground_truth 或 spatialLIBD。")
}

# 每种方法都在同一批有人工标注的 spot 上评估。其余 spot 仍保留在底图和输出对象中。
evaluate <- function(spots, labels, id, method, lambda = NA_real_, resolution = NA_real_) {
  keep <- !is.na(spots$layer)
  n <- table(cluster = droplevels(factor(labels[keep])), layer = spots$layer[keep])
  sizes <- colSums(n)
  if (any(sizes[c("L5", "L6")] == 0L)) stop(id, " 缺少 L5 或 L6 标注。")
  by_layer <- sweep(n, 2L, ifelse(sizes > 0, sizes, NA_real_), "/")
  by_cluster <- sweep(n, 1L, rowSums(n), "/")
  focus <- data.frame(section = id, method = method, cluster = rownames(n),
                      n_L5 = as.integer(n[, "L5"]), n_L6 = as.integer(n[, "L6"]),
                      fraction_of_L5 = as.numeric(by_layer[, "L5"]),
                      fraction_of_L6 = as.numeric(by_layer[, "L6"]))
  # 与 05 相同：每个簇取两层占比的较小值，跨簇相加。
  focus$overlap_contribution <- pmin(focus$fraction_of_L5, focus$fraction_of_L6)
  metrics <- data.frame(section = id, method = method, lambda = lambda, resolution = resolution,
                        n_total = nrow(spots), n_evaluated = sum(keep),
                        n_unannotated = sum(!keep), n_clusters_all = length(unique(labels)),
                        n_clusters_evaluated = nrow(n), n_L5 = unname(sizes["L5"]),
                        n_L6 = unname(sizes["L6"]),
                        ARI = mclust::adjustedRandIndex(labels[keep], spots$layer[keep]),
                        overlap_L5_L6 = sum(focus$overlap_contribution))
  composition <- as.data.frame(n, responseName = "n", stringsAsFactors = FALSE)
  composition <- data.frame(section = id, method = method, composition,
                            pct_in_cluster = 100 * as.vector(by_cluster),
                            pct_in_layer = 100 * as.vector(by_layer))
  list(metrics = metrics, composition = composition, focus = focus)
}

# 所有面板均使用完整组织轮廓；聚焦图只对 L5/L6 着色。簇编号仅在各自方法和切片内有意义。
map_panel <- function(spots, field, title, focus_only = FALSE) {
  shown <- if (focus_only) spots[spots$layer %in% c("L5", "L6"), , drop = FALSE] else spots
  shown <- shown[!is.na(shown[[field]]), , drop = FALSE]
  color_levels <- levels(spots[[field]])
  visible_levels <- color_levels[color_levels %in% shown[[field]]]
  colors <- if (field == "layer") layer_colors else
    setNames(scales::hue_pal()(length(color_levels)), color_levels)
  ggplot(spots, aes(x, y)) +
    geom_point(colour = "grey88", size = 0.55) +
    geom_point(data = shown, aes(colour = .data[[field]]), size = 0.78) +
    scale_colour_manual(values = colors, breaks = visible_levels) +
    scale_y_reverse() + coord_fixed() +
    labs(title = title, colour = if (field == "layer") "Layer" else "Cluster") +
    guides(colour = guide_legend(ncol = 6, byrow = TRUE, override.aes = list(size = 2.6))) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12), legend.position = "bottom",
          legend.key.width = grid::unit(0.32, "cm"), legend.text = element_text(size = 9),
          plot.margin = margin(6, 6, 4, 6))
}

run_section <- function(id, input) {
  message("开始分析 ", id)
  spe <- readRDS(input)
  if (!inherits(spe, "SpatialExperiment")) stop(input, " 不是 SpatialExperiment。")
  observed <- unique(sub("^sample_", "", as.character(spe$sample_id)))
  if (!identical(observed, id)) stop(input, " 中的 sample_id 与切片编号不符。")
  barcodes <- colnames(spe)
  if (is.null(barcodes) || anyNA(barcodes) || any(!nzchar(barcodes)) || anyDuplicated(barcodes)) {
    stop(id, " 的 spot barcode 缺失或重复。")
  }
  if (!"label" %in% names(colData(spe)) || anyNA(spe$label) ||
      any(!nzchar(trimws(as.character(spe$label))))) stop(id, " 缺少完整的 03 表达聚类标签。")
  coords <- spatialCoords(spe)
  axes <- c("pxl_col_in_fullres", "pxl_row_in_fullres")
  if (!all(axes %in% colnames(coords))) stop(id, " 缺少全分辨率 Visium 像素坐标。")
  xy <- coords[, axes, drop = FALSE]
  if (nrow(xy) != length(barcodes) || !all(is.finite(xy))) stop(id, " 组织坐标缺失或无效。")
  # SPE 的空间坐标按对象列顺序存储；部分数据源保留了另一套坐标行名。
  if (!is.null(rownames(xy)) && setequal(rownames(xy), barcodes)) xy <- xy[barcodes, , drop = FALSE]
  rownames(xy) <- barcodes
  spots <- data.frame(barcode = barcodes, x = xy[, 1], y = xy[, 2],
                      cluster = factor(spe$label), layer = manual_layers(spe), row.names = NULL)
  baseline <- evaluate(spots, spots$cluster, id, "Leiden")

  # 沿用原 07 的 HVG、03 的 size factor 和 log2(1 + count/sf)。
  # 只把 HVG 的 counts 实体化，以兼容延迟矩阵并限制内存。
  hvg <- which(rowData(spe)$hvg %in% TRUE)
  sf <- sizeFactors(spe)
  if (!"counts" %in% assayNames(spe) || min(length(hvg), ncol(spe)) <= n_pcs ||
      length(sf) != ncol(spe) || any(!is.finite(sf) | sf <= 0)) {
    stop(id, " 请检查 03 对象的 counts、HVG、spot 数和 size factor。")
  }
  counts_hvg <- as.matrix(assay(spe, "counts", withDimnames = FALSE)[hvg, , drop = FALSE])
  dimnames(counts_hvg) <- list(rownames(spe)[hvg], barcodes)
  working <- SpatialExperiment(assays = list(logcounts = log2(1 + sweep(counts_hvg, 2, sf, "/"))),
                               spatialCoords = xy, sample_id = id)
  rm(counts_hvg)
  set.seed(seed)
  neighbors <- Banksy::computeBanksy(working, assay_name = "logcounts",
                                     compute_agf = TRUE, k_geom = k_geom)
  rm(working)
  dir <- file.path("results", "banksy", id)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  grid_metrics <- list()
  grid_labels <- data.frame(barcode = barcodes)
  for (lam in lambdas) {
    # 每个 lambda 使用自己的 PCA；同一 lambda 的不同分辨率复用该 PCA。
    pca_args <- list(se = neighbors, use_agf = TRUE, lambda = lam, npcs = n_pcs, seed = seed)
    if ("lazy" %in% names(formals(Banksy::runBanksyPCA))) pca_args$lazy <- FALSE
    pcs <- do.call(Banksy::runBanksyPCA, pca_args)
    for (res in resolutions) {
      message(sprintf("  %s | lambda %.2f | resolution %.2f", id, lam, res))
      # pcs 中没有历史聚类列；每次只运行一个组合，直接获取该次真实返回的标签。
      fit <- Banksy::clusterBanksy(pcs, use_agf = TRUE, lambda = lam, npcs = n_pcs,
                                   algo = "leiden", k_neighbors = k_neighbors,
                                   resolution = res, seed = seed)
      run_name <- Banksy::clusterNames(fit)
      idx <- match(barcodes, colnames(fit))
      if (length(run_name) != 1L || ncol(fit) != length(idx) || anyNA(idx) ||
          anyDuplicated(colnames(fit))) stop(id, " BANKSY 结果列或 barcode 不符合预期。")
      labels <- factor(colData(fit)[[run_name]][idx])
      if (anyNA(labels)) stop(id, " 的 BANKSY 聚类存在缺失标签。")
      ev <- evaluate(spots, labels, id, "BANKSY", lam, res)
      key <- sprintf("lambda_%.2f_res_%.2f", lam, res)
      grid_metrics[[key]] <- ev$metrics
      grid_labels[[key]] <- labels
      if (lam == final_lambda && res == final_resolution) {
        final <- ev
        spots$banksy_cluster <- labels
        spe$banksy_cluster <- labels
        # 工作对象是只含 HVG 的新 SPE，此处应只有当前 lambda 的一套 PCA。
        pc_idx <- match(barcodes, colnames(pcs))
        stopifnot(length(reducedDimNames(pcs)) == 1L, !anyNA(pc_idx))
        embedding <- reducedDim(pcs, 1L, withDimnames = FALSE)[pc_idx, , drop = FALSE]
        rownames(embedding) <- barcodes
        reducedDim(spe, "BANKSY_PCA") <- embedding
        metadata(spe)$banksy_final <- list(lambda = lam, resolution = res, use_agf = TRUE,
                                           k_geom = k_geom, k_neighbors = k_neighbors,
                                           npcs = n_pcs, n_hvg = length(hvg), seed = seed,
                                           cluster_column = run_name,
                                           Banksy_version = as.character(packageVersion("Banksy")))
      }
      rm(fit)
    }
    rm(pcs)
  }
  rm(neighbors, pca_args)
  if (run_grid) {
    write_tsv(do.call(rbind, grid_metrics), file.path(dir, "parameter_grid_metrics.tsv"))
    write_tsv(grid_labels, file.path(dir, "parameter_grid_labels.tsv"))
    comparison <- lapply(c("lambda_0.20_res_0.05", "lambda_0.60_res_0.10"), function(key) {
      spots$candidate <- grid_labels[[key]]
      map_panel(spots, "candidate", gsub("_", " ", key, fixed = TRUE))
    })
    ggsave(file.path(dir, "parameter_comparison.png"), wrap_plots(comparison, ncol = 2),
           width = 11, height = 5.2, dpi = 300, bg = "white")
  }

  scores <- rbind(baseline$metrics, final$metrics)
  write_tsv(spots, file.path(dir, "banksy_spot_labels.tsv"))
  write_tsv(scores, file.path(dir, "method_metrics.tsv"))
  write_tsv(rbind(baseline$composition, final$composition), file.path(dir, "cluster_layer_composition.tsv"))
  write_tsv(rbind(baseline$focus, final$focus), file.path(dir, "L5_L6_cluster_contributions.tsv"))

  # 保留 03 的全部基因、assay、图像和表达聚类，同时保存最终 BANKSY 标签与 PCA。
  rds_path <- file.path("work", paste0(id, "_banksy.rds"))
  tmp <- tempfile(pattern = paste0(id, "_banksy_"), tmpdir = dirname(rds_path))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(spe, tmp)
  if (!file.rename(tmp, rds_path)) stop("无法写入 ", rds_path)
  message("已保存 ", rds_path)
  list(spots = spots, scores = scores)
}

# 逐张计算，避免并发载入两个大对象。参数和评估口径统一，簇编号仍属于各自切片。
sections <- Map(run_section, ids, inputs)
out <- file.path("results", "banksy", paste(ids, collapse = "_vs_"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
scores <- do.call(rbind, lapply(sections, function(section) section$scores))
rownames(scores) <- NULL
write_tsv(scores, file.path(out, "method_comparison.tsv"))
print(scores, row.names = FALSE, digits = 4)

# 两种图都使用两行三列；同一切片的三列使用相同的坐标范围和纵横比。
for (focus_only in c(FALSE, TRUE)) {
  panels <- list()
  for (i in seq_along(ids)) {
    s <- sections[[i]]$spots
    titles <- paste(ids[i], "|", c("Manual layers", "Expression Leiden", "BANKSY"))
    panels <- c(panels, list(map_panel(s, "layer", titles[1], focus_only),
                             map_panel(s, "cluster", titles[2], focus_only),
                             map_panel(s, "banksy_cluster", titles[3], focus_only)))
  }
  if (focus_only) {
    title <- "Spatial distribution of L5 and L6"
    filename <- "L5_L6_spatial_comparison.png"
    caption <- "Gray: other QC-passed spots. Cluster IDs are local to each section and method."
  } else {
    title <- "Cortical layers and cluster assignments"
    filename <- "whole_section_spatial_comparison.png"
    caption <- "Gray on manual maps: unannotated spots. Cluster IDs are local to each section and method."
  }
  fig <- wrap_plots(panels, ncol = 3, nrow = 2, byrow = TRUE) +
    plot_annotation(title = title, subtitle = sprintf("BANKSY: lambda %.2f, resolution %.2f",
                                                       final_lambda, final_resolution),
                    caption = caption)
  ggsave(file.path(out, filename), plot = fig, width = figure_width, height = figure_height,
         units = "in", dpi = 300, bg = "white")
}
message("两张切片的比较结果：", out)
