# 在项目根目录运行 Rscript 10_CellChat.R，也可只传入 151507 或 151673。
# 安装 SpatialCellChat 的说明见 https://github.com/jinworks/CellChat
# 本脚本推断经典 Visium 的分泌信号，并使用 RCTD 的完整细胞类型组成。
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

remotes::install_local(
  path.expand("~/Downloads/SpatialCellChat-main.tar.gz"),
  upgrade = "never"
)

library(SpatialCellChat)
packageVersion("SpatialCellChat")
section_ids <- c("151507", "151673")
args <- commandArgs(trailingOnly = TRUE)
sections <- if (length(args)) unique(args) else section_ids
if (!all(sections %in% section_ids)) stop("请使用切片编号 151507 或 151673。")

packages <- c("SpatialCellChat", "SpatialExperiment", "SummarizedExperiment",
              "SingleCellExperiment", "Matrix", "FNN", "future", "ggplot2", "patchwork")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("缺少 R 包 ", paste(missing, collapse = ", "))
library(ggplot2)
future::plan(future::sequential)

out_dir <- "results/CellChat"
weights_path <- "results/RCTD/spot_weights_and_layers.tsv"
cell_types <- c("Astro", "EndoMural", "Micro", "Oligo", "OPC", "Excit", "Inhib")
focus_layers <- c("L5", "L6")
focus_type <- "Oligo"
settings <- list(
  spacing_um = 100, spot_diameter_um = 55,
  range_um = 250, scale_distance = 0.015,
  nboot = 100L, seed = 123L, alpha = 0.05,
  min_spot_links = 10L, min_sender_receiver_spots = 10L,
  database_class = "Secreted Signaling",
  spatial_cellchat_version = as.character(utils::packageVersion("SpatialCellChat"))
)

if (!file.exists(weights_path)) stop("找不到 ", weights_path)
weights_table <- read.delim(weights_path, check.names = FALSE, stringsAsFactors = FALSE,
                            colClasses = c(section = "character", barcode = "character",
                                           layer = "character"))
required <- c("section", "barcode", "x", "y", "layer", "rctd_status", cell_types)
if (!all(required %in% names(weights_table))) {
  stop("RCTD spot 表缺少列 ", paste(setdiff(required, names(weights_table)), collapse = ", "))
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(data, path) {
  write.table(data, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

human_db <- SpatialCellChat::subsetDB(SpatialCellChat::CellChatDB.human,
                                      search = settings$database_class, key = "annotation")
db_genes <- unique(SpatialCellChat::extractGene(human_db))

read_input <- function(id, spe_path) {
  spots <- weights_table[weights_table$section %in% id &
                           weights_table$rctd_status %in% "estimated", required, drop = FALSE]
  if (!nrow(spots) || anyNA(spots$barcode) || any(!nzchar(spots$barcode)) ||
      anyDuplicated(spots$barcode)) {
    stop(id, " 没有可用的 RCTD spot，或 barcode 缺失或重复。")
  }

  proportions <- as.matrix(spots[, cell_types, drop = FALSE])
  rownames(proportions) <- spots$barcode
  if (!is.numeric(proportions) || any(!is.finite(proportions)) ||
      any(proportions < 0) || any(abs(rowSums(proportions) - 1) > 1e-6)) {
    stop(id, " 的 RCTD 比例无效。请使用归一化后的第 09 步输出。")
  }
  spe <- readRDS(spe_path)
  expr_idx <- match(spots$barcode, colnames(spe))
  if (anyNA(expr_idx) || anyDuplicated(colnames(spe))) {
    stop(id, " 的 RCTD barcode 与表达对象未能一一对应。")
  }
  xy <- SpatialExperiment::spatialCoords(spe)
  xy_names <- c("pxl_col_in_fullres", "pxl_row_in_fullres")
  if (!all(xy_names %in% colnames(xy))) stop(id, " 缺少全分辨率 Visium 像素坐标。")
  xy <- as.matrix(xy[expr_idx, xy_names, drop = FALSE])
  if (any(!is.finite(xy)) || anyDuplicated(as.data.frame(xy)) ||
      !isTRUE(all.equal(unname(xy), unname(as.matrix(spots[, c("x", "y")])),
                         tolerance = 1e-8))) {
    stop(id, " 的表达对象和 RCTD 表空间坐标不一致，或坐标无效。")
  }
  dimnames(xy) <- list(spots$barcode, c("x", "y"))

  # 经典 Visium 相邻 spot 中心距离为 100 µm，每张切片独立估计像素尺度。
  nearest_px <- as.numeric(FNN::get.knn(xy, k = 1L)$nn.dist)
  spacing_px <- median(nearest_px)
  ratio <- settings$spacing_um / spacing_px
  scale <- data.frame(section = id, method = "Visium 100 um spot pitch",
                      median_nearest_px = spacing_px, um_per_pixel = ratio,
                      min_nearest_um = min(nearest_px) * ratio,
                      median_nearest_um = spacing_px * ratio,
                      interaction_range_um = settings$range_um,
                      tolerance_um = settings$spot_diameter_um / 2,
                      model_scale_distance = settings$scale_distance)
  if (scale$min_nearest_um * settings$scale_distance < 1) {
    stop(id, " 存在很近的 spot。请核对像素坐标后再调整 scale_distance。")
  }

  # 用原始 counts 合并重复 gene symbol，再按 03 的 size factors 重建 logcounts。
  # 只实现 CellChatDB 所需的行，避免读取整块密集表达矩阵。
  annotation <- SummarizedExperiment::rowData(spe)
  if (is.null(annotation$gene_name)) stop(id, " 的 rowData 缺少 gene_name。")
  symbols <- trimws(as.character(annotation$gene_name))
  gene_idx <- which(!is.na(symbols) & symbols %in% db_genes)
  if (!length(gene_idx)) stop(id, " 的 gene_name 与 CellChatDB 无匹配。")
  sf <- SingleCellExperiment::sizeFactors(spe)[expr_idx]
  if (length(sf) != nrow(spots) || any(!is.finite(sf) | sf <= 0)) {
    stop(id, " 缺少有效的 size factors，请检查第 03 步保存的对象。")
  }
  raw <- SummarizedExperiment::assay(spe, "counts", withDimnames = FALSE)
  raw_db <- Matrix::Matrix(as.matrix(raw[gene_idx, expr_idx, drop = FALSE]), sparse = TRUE)
  gene_ids <- unique(symbols[gene_idx])
  collapse <- Matrix::sparseMatrix(i = match(symbols[gene_idx], gene_ids),
                                   j = seq_along(gene_idx), x = 1,
                                   dims = c(length(gene_ids), length(gene_idx)))
  counts <- collapse %*% raw_db
  norm <- log1p(counts %*% Matrix::Diagonal(x = 1 / sf)) / log(2)
  dimnames(norm) <- list(gene_ids, spots$barcode)
  norm <- norm[Matrix::rowSums(norm) > 0, , drop = FALSE]
  if (!nrow(norm)) stop(id, " 在 CellChatDB 匹配基因中没有检测到表达。")
  message(sprintf("%s  %d spots，%d 个检测到的信号基因，%.4f µm/px",
                  id, nrow(spots), nrow(norm), ratio))
  list(spots = spots, proportions = proportions, coords = xy, norm = norm, scale = scale)
}

network_edges <- function(chat, interaction, index) {
  lr_names <- dimnames(chat@net$prob.cell)[[3L]]
  k <- match(interaction, lr_names)
  matrices <- chat@net$tmp$prob.cell
  if (is.na(k) || length(matrices) != length(lr_names)) {
    stop("找不到已保存的 spot 级网络 ", interaction)
  }
  m <- matrices[[k]][index, index, drop = FALSE]
  diag(m) <- 0
  Matrix::drop0(m)
}

get_interactions <- function(chat, id, input) {
  prob <- chat@net$prob
  pval <- chat@net$pval
  dims <- dimnames(prob)
  stopifnot(identical(dim(prob), dim(pval)), identical(dims[[1L]], cell_types),
            identical(dims[[2L]], cell_types))
  i <- arrayInd(which(is.finite(prob) & prob > 0), dim(prob))
  d <- data.frame(source = dims[[1L]][i[, 1L]], target = dims[[2L]][i[, 2L]],
                  interaction = dims[[3L]][i[, 3L]], prob = prob[i], p_value = pval[i])
  d$section <- rep(id, nrow(d))
  db <- chat@DB$interaction
  db_index <- match(d$interaction, rownames(db))
  d$ligand <- db$ligand[db_index]
  d$receptor <- db$receptor[db_index]
  d$pathway <- db$pathway_name[db_index]
  d$candidate <- is.finite(d$p_value) & d$p_value < settings$alpha
  d$l5_l6_score <- rep(NA_real_, nrow(d))

  # 仅汇总两个端点均位于 L5/L6 的异 spot 边。由全切片模型提供原始边权重。
  idx <- which(input$spots$layer %in% focus_layers)
  w <- input$proportions[idx, , drop = FALSE]
  candidates <- split(which(d$candidate), d$interaction[d$candidate])
  if (length(idx) >= 2L) {
    for (candidate_rows in candidates) {
      edges <- network_edges(chat, d$interaction[candidate_rows[1L]], idx)
      local <- as.matrix(crossprod(w, as.matrix(edges %*% w)))
      d$l5_l6_score[candidate_rows] <- local[cbind(
        match(d$source[candidate_rows], cell_types),
        match(d$target[candidate_rows], cell_types)
      )]
    }
  }
  d[order(!d$candidate, -d$prob, d$p_value),
    c("section", "source", "target", "interaction", "ligand", "receptor",
      "pathway", "prob", "p_value", "candidate", "l5_l6_score")]
}

save_candidate_plot <- function(d, id, section_dir) {
  top <- head(d[d$candidate, , drop = FALSE], 15L)
  if (!nrow(top)) {
    message(id, " 无达到名义 p 值阈值的候选通讯。")
    return(invisible(NULL))
  }
  top$pair <- paste(top$source, top$target, sep = " → ")
  top$lr <- paste(top$ligand, top$receptor, sep = " → ")
  top$lr <- factor(top$lr, levels = rev(unique(top$lr)))
  p <- ggplot(top, aes(pair, lr)) +
    geom_point(aes(size = prob, colour = p_value)) +
    scale_colour_viridis_c(direction = -1, limits = c(0, settings$alpha)) +
    labs(title = paste(id, "| Top candidate interactions"), x = "Sender → Receiver",
         y = "Ligand → Receptor", size = "Model score", colour = "Nominal p") +
    theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  ggsave(file.path(section_dir, "candidate_interactions.png"), p,
         width = 9.5, height = 6.5, dpi = 250, bg = "white")
}

fit_section <- function(id) {
  section_dir <- file.path(out_dir, id)
  dir.create(section_dir, recursive = TRUE, showWarnings = FALSE)
  spe_path <- file.path("work", paste0(id, "_clustered.rds"))
  if (!file.exists(spe_path)) stop("找不到 ", spe_path)
  fit_path <- file.path(section_dir, "spatialcellchat.rds")
  signature <- list(config = settings, types = cell_types, layers = focus_layers,
                    inputs = file.info(c(spe_path, weights_path))[, c("size", "mtime")])
  fit <- if (file.exists(fit_path)) readRDS(fit_path) else NULL

  if (is.null(fit) || !identical(fit$signature, signature)) {
    rm(fit)
    gc()
    input <- read_input(id, spe_path)
    dominant <- cell_types[max.col(input$proportions, ties.method = "first")]
    meta <- data.frame(dominant = factor(dominant), samples = factor(id),
                       layer = input$spots$layer, row.names = input$spots$barcode)
    chat <- SpatialCellChat::createSpatialCellChat(
      object = input$norm, meta = meta, group.by = "dominant",
      datatype = "spatial", coordinates = input$coords,
      spatial.factors = list(ratio = input$scale$um_per_pixel, tol = input$scale$tolerance_um)
    )
    chat@DB <- human_db
    chat <- SpatialCellChat::subsetData(chat)
    # 使用观测到的归一化表达，并用空间变异筛选候选信号分子。
    set.seed(settings$seed)
    chat <- SpatialCellChat::identifyOverExpressedGenes(
      chat, selection.method = "meringue", do.grid = FALSE
    )
    chat <- SpatialCellChat::identifyOverExpressedInteractions(chat, variable.both = FALSE)
    if (!NROW(chat@LR$LRsig)) stop(id, " 筛选后没有候选配体受体对。请检查基因符号与表达矩阵。")

    chat <- SpatialCellChat::computeCommunProb(
      chat, distance.use = TRUE, interaction.range = settings$range_um,
      scale.distance = settings$scale_distance, contact.dependent = FALSE
    )
    chat <- SpatialCellChat::filterProbability(chat)
    chat <- SpatialCellChat::filterCommunication(
      chat, min.cells = NULL, min.links = settings$min_spot_links,
      min.cells.sr = settings$min_sender_receiver_spots
    )

    # 元数据因子显式保留 7 个水平。spot 的完整比例始终用于分组汇总。
    spot_names <- rownames(input$proportions)
    spot_dims <- dimnames(chat@net$prob.cell)
    stopifnot(identical(rownames(chat@images$coordinates), spot_names),
              identical(spot_dims[[1L]], spot_names), identical(spot_dims[[2L]], spot_names))
    chat@meta$rctd_group <- factor(dominant, levels = cell_types)
    set.seed(settings$seed)
    chat <- SpatialCellChat::computeAvgCommunProb_Visium(
      chat, cell.type.decomposition = input$proportions, group.by = "rctd_group",
      avg.type = "avg", nboot = settings$nboot, do.permutation = TRUE,
      seed.use = settings$seed, colocalization.use = FALSE
    )
    chat@idents <- chat@meta$rctd_group
    interactions <- get_interactions(chat, id, input)
    fit <- list(signature = signature, chat = chat, interactions = interactions,
                scale = input$scale, spots = input$spots, proportions = input$proportions)

    staged <- tempfile(tmpdir = section_dir, fileext = ".rds")
    on.exit(unlink(staged), add = TRUE)
    saveRDS(fit, staged)
    if (!file.rename(staged, fit_path)) stop("无法保存 ", fit_path)
  } else {
    message(id, " 复用已保存的通讯模型。")
  }

  write_tsv(fit$interactions, file.path(section_dir, "positive_interactions.tsv"))
  write_tsv(fit$interactions[fit$interactions$candidate, , drop = FALSE],
            file.path(section_dir, "candidate_interactions.tsv"))
  write_tsv(fit$scale, file.path(section_dir, "spatial_scale.tsv"))
  save_candidate_plot(fit$interactions, id, section_dir)
  fit$interactions
}

choose_focus <- function(d) {
  hits <- d[d$candidate & is.finite(d$l5_l6_score) & d$l5_l6_score > 0, , drop = FALSE]
  if (!nrow(hits)) return(hits)
  hits$key <- paste(hits$source, hits$target, hits$interaction, sep = "|")
  hits$rank <- ave(-hits$prob, hits$section, FUN = function(x) rank(x, ties.method = "min"))
  preferred <- (hits$source == focus_type | hits$target == focus_type) & hits$source != hits$target
  if (length(sections) == 2L) {
    shared <- names(which(table(hits$key) == length(sections)))
    if (length(shared)) {
      common <- hits[hits$key %in% shared, , drop = FALSE]
      rank_sum <- ave(common$rank, common$key, FUN = sum)
      prefer <- (common$source == focus_type | common$target == focus_type) &
        common$source != common$target
      selected <- common$key[order(!prefer, rank_sum, common$key)[1L]]
      return(common[common$key == selected, , drop = FALSE])
    }
  }
  hits <- hits[order(!preferred, hits$rank, hits$key), , drop = FALSE]
  hits[!duplicated(hits$section), , drop = FALSE]
}

make_focus_plots <- function(candidate) {
  id <- candidate$section
  section_dir <- file.path(out_dir, id)
  fit <- readRDS(file.path(section_dir, "spatialcellchat.rds"))
  idx <- which(fit$spots$layer %in% focus_layers)
  spots <- fit$spots[idx, c("barcode", "x", "y", "layer"), drop = FALSE]
  background <- fit$spots[, c("x", "y"), drop = FALSE]
  edges <- network_edges(fit$chat, candidate$interaction, idx)
  sender <- fit$proportions[idx, candidate$source]
  receiver <- fit$proportions[idx, candidate$target]
  rm(fit)
  outgoing <- sender * as.numeric(edges %*% receiver)
  incoming <- receiver * as.numeric(Matrix::crossprod(edges, sender))
  scale_max <- max(outgoing, incoming)
  scores <- data.frame(section = id, interaction = candidate$interaction,
                       source = candidate$source, target = candidate$target, spots,
                       outgoing_score = outgoing, incoming_score = incoming)
  write_tsv(scores, file.path(section_dir, "l5_l6_spot_scores.tsv"))

  directions <- expand.grid(from_layer = focus_layers, to_layer = focus_layers,
                            stringsAsFactors = FALSE)
  direction_scores <- t(vapply(seq_len(nrow(directions)), function(i) {
    from <- spots$layer == directions$from_layer[i]
    to <- spots$layer == directions$to_layer[i]
    layer_edges <- edges[from, to, drop = FALSE]
    c(n_spot_links = Matrix::nnzero(layer_edges),
      weighted_sum = sum(sender[from] * as.numeric(layer_edges %*% receiver[to])))
  }, c(n_spot_links = 0, weighted_sum = 0)))
  directions <- cbind(directions, direction_scores)
  directions <- data.frame(section = id, interaction = candidate$interaction,
                           source = candidate$source, target = candidate$target, directions)
  write_tsv(directions, file.path(section_dir, "l5_l6_direction_scores.tsv"))

  title <- paste(id, "|", candidate$source, "→", candidate$target)
  subtitle <- paste(candidate$ligand, "→", candidate$receptor)
  map_score <- function(score, role) {
    spots$score <- score / scale_max
    ggplot(background, aes(x, y)) +
      geom_point(colour = "grey87", size = 0.65) +
      geom_point(data = spots, aes(fill = score, colour = layer),
                 shape = 21, size = 1, stroke = 0.22) +
      scale_y_reverse() + coord_fixed() +
      scale_fill_viridis_c(limits = c(0, 1), name = "Within-section score") +
      scale_colour_manual(values = c(L5 = "#168593", L6 = "#425FA7"), name = "Manual layer") +
      labs(title = title, subtitle = paste(role, "|", subtitle)) + theme_void(base_size = 11)
  }
  list(out = map_score(outgoing, "Sender"), in_map = map_score(incoming, "Receiver"))
}

tables <- lapply(sections, function(id) {
  d <- fit_section(id)
  gc()
  d
})
interactions <- do.call(rbind, tables)
selected <- choose_focus(interactions)
write_tsv(selected, file.path(out_dir, "l5_l6_selected_candidates.tsv"))

if (nrow(selected)) {
  plots <- lapply(seq_len(nrow(selected)), function(i) {
    pair <- make_focus_plots(selected[i, , drop = FALSE])
    gc()
    pair
  })
  panel <- patchwork::wrap_plots(
    c(lapply(plots, `[[`, "out"), lapply(plots, `[[`, "in_map")),
    ncol = length(plots), guides = "collect"
  ) & theme(legend.position = "bottom")
  ggsave(file.path(out_dir, "l5_l6_spatial_communication.png"), panel,
         width = if (length(plots) == 2L) 11 else 6, height = 9, dpi = 250, bg = "white")
} else {
  message("没有同时满足候选阈值和 L5/L6 空间支持的通讯。请查看各切片的候选表。")
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
