library(BiocParallel)
library(CARDspa)
library(DropletUtils)
library(ggplot2)
library(ggspavis)
library(OSTA.data)
library(patchwork)
library(pheatmap)
library(scran)
library(scater)
library(spacexr)
library(SpatialExperiment)
library(VisiumIO)

#BiocManager::install("HDF5Array")

#BiocManager::install("spacexr")
library(HDF5Array)
library(spacexr)
# 1. 读取两张待解卷积的 Visium 切片
section_ids <- c("151507", "151673")
query_paths <- file.path("work", paste0(section_ids, "_qc.rds"))

missing_paths <- query_paths[!file.exists(query_paths)]
if (length(missing_paths) > 0L) {
  stop("找不到第 02 步的 QC 文件：", paste(missing_paths, collapse = ", "))
}

queries <- setNames(lapply(query_paths, readRDS), section_ids)

# 检查两张切片的基因数、spot 数和 assay
lapply(queries, dim)
lapply(queries, SummarizedExperiment::assayNames)

# 2. 读取 DLPFC snRNA-seq 参考
# 从项目根目录运行
ref_zip <- "work/sce_DLPFC_annotated.zip"
ref_dir <- file.path("data", "reference")
ref_path <- file.path(ref_dir, "sce_DLPFC_annotated")

stopifnot(file.exists(ref_zip))
dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(file.path(ref_path, "se.rds"))) {
  utils::unzip(ref_zip, exdir = ref_dir)
}

ref <- HDF5Array::loadHDF5SummarizedExperiment(ref_path)

dim(ref)
head(SummarizedExperiment::rowData(ref)$gene_id)

# 3. 保留有明确粗粒度细胞类型标签的参考细胞核
cell_types <- ref$cellType_broad_hc
stopifnot("counts" %in% SummarizedExperiment::assayNames(ref),
          !is.null(cell_types))

keep_ref <- !is.na(cell_types) & cell_types != "Ambiguous"
ref <- ref[, keep_ref]
ref$cellType_broad_hc <- droplevels(factor(ref$cellType_broad_hc))

table(ref$cellType_broad_hc)

# 4. 查看两边的基因标识，准备下一步对齐
head(rownames(queries[["151507"]]))
head(rownames(ref))
head(SummarizedExperiment::rowData(ref)$gene_id)


# 建立 Ensembl ID 到原始行号的索引
ensembl_index <- function(ids, label) {
  ids <- sub("\\.[0-9]+$", "", trimws(as.character(ids)))
  valid <- !is.na(ids) & grepl("^ENSG[0-9]+$", ids)
  duplicate <- duplicated(ids) | duplicated(ids, fromLast = TRUE)
  keep <- valid & !duplicate
  
  if (!any(keep)) stop(label, " 没有可用的 Ensembl 基因 ID。")
  message(label, "：保留 ", sum(keep), " 个唯一 ID，排除 ", sum(!keep), " 行。")
  setNames(which(keep), ids[keep])
}

ref_idx <- ensembl_index(
  SummarizedExperiment::rowData(ref)$gene_id, "DLPFC reference"
)
query_idx <- Map(function(spe, id) {
  ensembl_index(rownames(spe), id)
}, queries, names(queries))
# Reduce(intersect, ...) 依次取交集
shared_genes <- Reduce(
  intersect,
  c(list(names(ref_idx)), lapply(query_idx, names))
)
if (!length(shared_genes)) stop("参考与两张切片没有共同的 Ensembl 基因 ID。")
message("三者共同基因数：", length(shared_genes))

# 取共同基因，并保留取交集前的总 UMI
prepare_counts <- function(obj, idx) {
  raw <- SummarizedExperiment::assay(obj, "counts", withDimnames = FALSE)
  nUMI <- MatrixGenerics::colSums(raw)
  
  counts <- raw[unname(idx[shared_genes]), , drop = FALSE]
  dimnames(counts) <- list(shared_genes, colnames(obj))
  
  cd <- SummarizedExperiment::colData(obj)
  cd$nUMI <- unname(nUMI)
  list(counts = counts, colData = cd)
}

ref_input <- prepare_counts(ref, ref_idx)
ref_aligned <- SummarizedExperiment::SummarizedExperiment(
  assays = list(counts = ref_input$counts),
  colData = ref_input$colData
)

coord_cols <- c("pxl_col_in_fullres", "pxl_row_in_fullres")

queries_aligned <- Map(function(spe, idx) {
  input <- prepare_counts(spe, idx)
  xy <- SpatialExperiment::spatialCoords(spe)[, coord_cols, drop = FALSE]
  colnames(xy) <- c("x", "y")
  
  SpatialExperiment::SpatialExperiment(
    assays = list(counts = input$counts),
    colData = input$colData,
    spatialCoords = xy
  )
}, queries, query_idx)

# 确认两张切片的基因 ID 和顺序都与参考一致
stopifnot(all(vapply(queries_aligned, function(spe) {
  identical(rownames(spe), rownames(ref_aligned))
}, logical(1))))

lapply(queries_aligned, dim)
table(ref_aligned$cellType_broad_hc)

# 对两张切片运行 createRctd()
# 从已经对齐 Ensembl ID 的参考中，按细胞类型抽样
set.seed(123)
max_ref_per_type <- 500L

ref_by_type <- split(
  seq_len(ncol(ref_aligned)),
  ref_aligned$cellType_broad_hc,
  drop = TRUE
)

keep_ref <- sort(unlist(lapply(ref_by_type, function(idx) {
  idx[sample.int(length(idx), size = min(length(idx), max_ref_per_type))]
}), use.names = FALSE))

ref_small <- ref_aligned[, keep_ref]
print(table(ref_small$cellType_broad_hc))

# 先验证 151507；跑通后把这一行改为 "151673" 再运行
sections_to_run <- "151507"

out_dir <- file.path("work", "rctd")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
gc()

for (id in sections_to_run) {
  rctd_input <- spacexr::createRctd(
    spatial_experiment = queries_aligned[[id]],
    reference_experiment = ref_small,
    cell_type_col = "cellType_broad_hc"
  )
  
  rctd_result <- spacexr::runRctd(
    rctd_input,
    rctd_mode = "full",
    max_cores = 1
  )
  
  saveRDS(rctd_result, file.path(out_dir, paste0(id, "_rctd.rds")))
  rm(rctd_input, rctd_result)
  gc()
}

  rctd_result <- spacexr::runRctd(
    rctd_input,
    rctd_mode = "full",
    max_cores = 1
  )

saveRDS(rctd_result, "work/rctd/151507_rctd.rds")
names(rctd_data)
# 预期输出 "151507" "151673"

# 下载检查Q_mat_1.rds
q_file <- normalizePath(
  "data/reference/rctd_model/Q_mat_1.rds",
  mustWork = TRUE
)
stopifnot(!is.null(readRDS(q_file)))

get_rctd_cache_request <- function() {
  cache_loader <- getFromNamespace("cache_Q_all", "spacexr")
  cache_ns <- asNamespace("BiocFileCache")
  
  trace(
    "bfcadd", signature = "BiocFileCache", where = cache_ns,
    tracer = quote(stop(errorCondition(
      "已取得 RCTD 缓存请求",
      class = "rctd_cache_request",
      cache = x, keys = rname, urls = fpath
    ))),
    print = FALSE
  )
  on.exit(untrace(
    "bfcadd", signature = "BiocFileCache", where = cache_ns
  ), add = TRUE)
  
  tryCatch(cache_loader(), rctd_cache_request = identity)
}

request <- get_rctd_cache_request()
stopifnot(inherits(request, "rctd_cache_request"))

i <- match(basename(q_file), basename(request$urls))
if (is.na(i)) {
  stop("当前请求的文件是：", paste(basename(request$urls), collapse = ", "))
}

cache_path <- BiocFileCache::bfcadd(
  request$cache,
  rname = request$keys[[i]],
  fpath = request$urls[[i]],
  download = FALSE
)
stopifnot(file.copy(q_file, unname(cache_path), overwrite = FALSE))
print(cache_path)

# 运行Rctd
rctd_result <- spacexr::runRctd(
  rctd_input,
  rctd_mode = "full",
  max_cores = 1
)
saveRDS(rctd_result, "work/rctd/151507_rctd.rds")
dim(SummarizedExperiment::assay(rctd_result, "weights"))


# 
fetch_rctd_model <- function(url) {
  dest <- file.path("data/reference/rctd_model", basename(url))
  if (isTRUE(file.size(dest) > 0)) {
    message("复用本地文件：", basename(dest))
    return(dest)
  }
  
  part <- paste0(dest, ".part")
  message("下载或续传：", basename(dest))
  
  for (attempt in seq_len(8L)) {
    status <- system2("curl", c(
      "-fL", "--http1.1", "-C", "-", "--connect-timeout", "30",
      "-o", shQuote(part), shQuote(url)
    ))
    if (status == 0L) {
      stopifnot(isTRUE(file.size(part) > 0), file.rename(part, dest))
      return(dest)
    }
    if (!status %in% c(5L, 6L, 7L, 18L, 28L, 35L, 52L, 55L, 56L)) break
    Sys.sleep(3)
  }
  
  stop("下载中断，已保留续传文件：", part, "（curl 状态码 ", status, "）")
}

run_rctd_with_resume <- function(input) {
  cache_dir <- "data/reference/rctd_model/bioc_cache"
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  old_cache <- Sys.getenv("BFC_CACHE", unset = NA_character_)
  Sys.setenv(BFC_CACHE = normalizePath(cache_dir, mustWork = TRUE))
  on.exit({
    if (is.na(old_cache)) Sys.unsetenv("BFC_CACHE")
    else Sys.setenv(BFC_CACHE = old_cache)
  }, add = TRUE)
  
  ns <- asNamespace("BiocFileCache")
  trace(
    "bfcadd", signature = "BiocFileCache", where = ns, print = FALSE,
    tracer = quote({
      if (isTRUE(download) && length(fpath) > 0L &&
          all(grepl("^https://[^/]+/.*/BiocRCTD/[^/]+\\.rds$", fpath))) {
        rctd_local <- vapply(fpath, .GlobalEnv$fetch_rctd_model, character(1))
        download <- FALSE
      }
    }),
    exit = quote({
      if (exists("rctd_local", inherits = FALSE)) {
        paths <- returnValue()
        if (!is.null(paths)) {
          stopifnot(all(file.copy(unname(rctd_local), unname(paths),
                                  overwrite = TRUE)))
        }
      }
    })
  )
  on.exit(untrace("bfcadd", signature = "BiocFileCache", where = ns), add = TRUE)
  
  spacexr::runRctd(input, rctd_mode = "full", max_cores = 1)
}

stopifnot(isTRUE(file.size("data/reference/rctd_model/Q_mat_1.rds") > 0))
rctd_result <- run_rctd_with_resume(rctd_input)

# 运行rctd
Sys.setenv(BFC_CACHE = normalizePath(
  "~/R/spatial_transcriptomics/data/reference/rctd_model/rctd_cache",
  mustWork = TRUE
))

rctd_result <- spacexr::runRctd(
  rctd_input,
  rctd_mode = "full",
  max_cores = 1
)

# 检查
cache_dir <- normalizePath(
  "~/R/spatial_transcriptomics/data/reference/rctd_model/rctd_cache",
  mustWork = TRUE
)

BiocFileCache::setBFCOption("CACHE", cache_dir)

cache <- BiocFileCache::BiocFileCache(ask = FALSE)
actual_cache <- normalizePath(BiocFileCache::bfccache(cache), mustWork = TRUE)
message("当前缓存目录：", actual_cache)
stopifnot(identical(actual_cache, cache_dir))

model_url <- getFromNamespace("remote_Q_mat_url", "spacexr")
ready <- vapply(seq_len(5L), function(i) {
  hit <- BiocFileCache::bfcquery(
    cache, model_url(i), field = "rname", exact = TRUE
  )
  if (nrow(hit) != 1L) return(FALSE)
  
  path <- unname(BiocFileCache::bfcpath(cache, hit$rid))
  if (!file.exists(path)) return(FALSE)
  
  tryCatch({
    readRDS(path)
    TRUE
  }, error = function(e) FALSE)
}, logical(1))

names(ready) <- sprintf("Q_mat_%d.rds", seq_len(5L))
print(ready)

if (!all(ready)) {
  stop("项目缓存中尚未就绪的文件：",
       paste(names(ready)[!ready], collapse = ", "))
}

rctd_result <- spacexr::runRctd(
  rctd_input,
  rctd_mode = "full",
  max_cores = 1
)

# 保存第一张切片，检查比例矩阵
w <- SummarizedExperiment::assay(rctd_result, "weights")

dir.create("work/rctd", recursive = TRUE, showWarnings = FALSE)
saveRDS(rctd_result, "work/rctd/151507_rctd.rds")

dim(w)
rownames(w)
head(round(as.matrix(w[, seq_len(min(5L, ncol(w))), drop = FALSE]), 3))

spot_sum <- colSums(as.matrix(w))
c(
  input_spots = ncol(queries_aligned[["151507"]]),
  result_spots = ncol(w),
  sum_near_one = sum(abs(spot_sum - 1) < 1e-6, na.rm = TRUE),
  sum_zero = sum(spot_sum == 0, na.rm = TRUE)
)

# 先画一张 Oligo 空间图
spacexr::plotCellTypeWeight(
  rctd_result,
  cell_type = "Oligo",
  size = 1,
  title = "151507 | Estimated Oligo proportion"
)

# 用同一个参考对象跑 151673
rctd_input_151673 <- spacexr::createRctd(
  spatial_experiment = queries_aligned[["151673"]],
  reference_experiment = ref_small,
  cell_type_col = "cellType_broad_hc"
)

rctd_result_151673 <- spacexr::runRctd(
  rctd_input_151673,
  rctd_mode = "full",
  max_cores = 1
)

saveRDS(rctd_result_151673, "work/rctd/151673_rctd.rds")



# summarize rctd
# Run from the spatial_transcriptomics project root.
# Run from the spatial_transcriptomics project root.
library(ggplot2)

sections <- c("151507", "151673")
layer_levels <- c(paste0("L", 1:6), "WM")
rctd_dir <- "work/rctd"
layer_dir <- "results/layer_evaluation"
out_dir <- "results/RCTD"
weight_tolerance <- 1e-6

layer_colours <- c(
  L1 = "#E64B61", L2 = "#347EB5", L3 = "#48A35A", L4 = "#8950A1",
  L5 = "#F2C94C", L6 = "#F17F25", WM = "#242424"
)

read_section <- function(id) {
  spot_path <- file.path(layer_dir, id, "spot_labels.tsv")
  rctd_path <- file.path(rctd_dir, paste0(id, "_rctd.rds"))
  input_paths <- c(spot_path, rctd_path)
  missing <- input_paths[!file.exists(input_paths)]
  if (length(missing)) stop("找不到输入文件 ", paste(missing, collapse = ", "))
  
  spots <- read.delim(spot_path, check.names = FALSE, stringsAsFactors = FALSE,
                      colClasses = c(barcode = "character", layer = "character"))
  required <- c("barcode", "x", "y", "layer")
  if (!all(required %in% names(spots))) {
    stop(spot_path, " 缺少列 ", paste(setdiff(required, names(spots)), collapse = ", "))
  }
  spots <- spots[, required, drop = FALSE]
  if (!nrow(spots) || anyNA(spots$barcode) || any(!nzchar(spots$barcode)) ||
      anyDuplicated(spots$barcode)) {
    stop(id, " 的 spot 标签表为空，或 barcode 缺失、重复。")
  }
  if (!is.numeric(spots$x) || !is.numeric(spots$y) ||
      any(!is.finite(spots$x) | !is.finite(spots$y))) {
    stop(id, " 的空间坐标缺失或无效。")
  }
  
  layer <- toupper(trimws(spots$layer))
  layer <- sub("^LAYER[[:space:]]*([1-6])$", "L\\1", layer)
  spots$layer <- factor(layer, levels = layer_levels)
  
  result <- readRDS(rctd_path)
  weights <- as.matrix(SummarizedExperiment::assay(result, "weights"))
  cell_types <- rownames(weights)
  barcodes <- colnames(weights)
  if (!is.numeric(weights) || !length(cell_types) || anyNA(cell_types) ||
      any(!nzchar(cell_types)) || anyDuplicated(cell_types) ||
      !length(barcodes) || anyNA(barcodes) || any(!nzchar(barcodes)) ||
      anyDuplicated(barcodes)) {
    stop(id, " 的 weights 缺少有效的细胞类型或 spot barcode。")
  }
  
  # 在单张切片内匹配 barcode，保持人工分层表中的 spot 顺序。
  result_index <- match(spots$barcode, barcodes)
  matched <- !is.na(result_index)
  if (!any(matched)) stop(id, " 的分层表和 RCTD 结果没有共同的 barcode。")
  n_extra <- sum(!barcodes %in% spots$barcode)
  if (n_extra) warning(id, " 有 ", n_extra, " 个 RCTD barcode 未出现在分层表中。",
                       call. = FALSE)
  
  invalid <- !is.finite(weights) | weights < -weight_tolerance
  tiny_negative <- is.finite(weights) & weights < 0 & weights >= -weight_tolerance
  weights[tiny_negative] <- 0
  weight_sums <- colSums(weights)
  usable <- colSums(invalid) == 0L & is.finite(weight_sums) &
    weight_sums > 0
  estimated <- matched & usable[result_index]
  
  # full 模式的权重可能未归一化。每个有效 spot 除以自身的权重和。
  if (any(usable)) {
    weights[, usable] <- sweep(weights[, usable, drop = FALSE],
                               2L, weight_sums[usable], `/`)
  }
  n_rescaled <- sum(abs(weight_sums[result_index[estimated]] - 1) > weight_tolerance)
  
  # 全零、异常权重及缺少 RCTD 结果的 spot 在图中用灰色表示。
  aligned <- t(weights[, result_index, drop = FALSE])
  rownames(aligned) <- NULL
  aligned[!estimated, ] <- NA_real_
  status <- ifelse(!matched, "not_in_result",
                   ifelse(estimated, "estimated", "no_valid_estimate"))
  spots <- data.frame(section = id, spots, rctd_status = status,
                      as.data.frame(aligned), check.names = FALSE, row.names = NULL)
  message(sprintf(paste0("%s  分层表 %d 个 spot，匹配 %d 个，有效估计 %d 个，",
                         "其中 %d 个归一化前的权重和偏离 1"),
                  id, nrow(spots), sum(matched), sum(estimated), n_rescaled))
  
  list(spots = spots, cell_types = cell_types)
}

by_section <- setNames(lapply(sections, read_section), sections)
cell_types <- by_section[[1L]]$cell_types
if (!all(vapply(by_section, function(x) setequal(x$cell_types, cell_types), logical(1)))) {
  stop("两张切片的 RCTD 细胞类型不同，请核对参考对象和注释列。")
}
if (!"Oligo" %in% cell_types) stop("weights 中找不到 Oligo。")
spots <- do.call(rbind, lapply(by_section, `[[`, "spots"))
if (!any(spots$rctd_status == "estimated")) {
  stop("两张切片均无可归一化的 RCTD 权重，请检查 work/rctd 中的原始 weights。")
}

# 对每个切片和人工层，计算有效 spot 的未加权平均比例。
summarize_layers <- function(d, id) {
  do.call(rbind, lapply(layer_levels, function(layer) {
    in_layer <- which(d$layer == layer)
    estimated <- in_layer[d$rctd_status[in_layer] == "estimated"]
    mean_weight <- if (length(estimated)) {
      colMeans(d[estimated, cell_types, drop = FALSE])
    } else {
      rep(NA_real_, length(cell_types))
    }
    
    data.frame(section = id, layer = layer, cell_type = cell_types,
               n_spots = length(in_layer), n_estimated = length(estimated),
               mean_weight = unname(mean_weight))
  }))
}

layer_summary <- do.call(rbind, lapply(sections, function(id) {
  summarize_layers(by_section[[id]]$spots, id)
}))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(data, filename) {
  write.table(data, file.path(out_dir, filename), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}
write_tsv(spots, "spot_weights_and_layers.tsv")
write_tsv(layer_summary, "cell_type_proportions_by_layer.tsv")

# 每张切片的人工分层图和 Oligo 图使用相同的组织坐标范围。
percent_label <- function(x) paste0(round(100 * x), "%")
spatial_panels <- lapply(sections, function(id) {
  d <- by_section[[id]]$spots
  base <- ggplot(d, aes(x, y)) +
    scale_y_reverse() + coord_fixed() + theme_void(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  manual <- base +
    geom_point(aes(colour = layer), size = 0.7) +
    scale_colour_manual(values = layer_colours, limits = layer_levels,
                        breaks = layer_levels, na.value = "grey85") +
    labs(title = paste(id, "| Manual layers"), colour = "Layer")
  
  oligo <- base +
    geom_point(aes(colour = Oligo), size = 0.7) +
    scale_colour_viridis_c(limits = c(0, 1), breaks = seq(0, 1, by = 0.25),
                           labels = percent_label, oob = scales::squish,
                           na.value = "grey85") +
    labs(title = paste(id, "| Oligo"), colour = "Estimated proportion")
  
  list(manual = manual, oligo = oligo)
})

spatial_plot <- patchwork::wrap_plots(
  c(lapply(spatial_panels, `[[`, "manual"), lapply(spatial_panels, `[[`, "oligo")),
  ncol = 2, guides = "collect"
) & theme(legend.position = "bottom")

ggsave(file.path(out_dir, "oligo_spatial_comparison.png"), spatial_plot,
       width = 10, height = 9, dpi = 300, bg = "white")

heat_data <- layer_summary
heat_data$section <- factor(heat_data$section, levels = sections)
heat_data$layer <- factor(heat_data$layer, levels = layer_levels)
heat_data$cell_type <- factor(heat_data$cell_type, levels = cell_types)

layer_plot <- ggplot(heat_data, aes(cell_type, layer, fill = mean_weight)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(
    label = ifelse(is.na(mean_weight), "", percent_label(mean_weight)),
    colour = ifelse(!is.na(mean_weight) & mean_weight < 0.45, "white", "black")
  ), size = 3) +
  facet_wrap(~section, nrow = 1) +
  scale_y_discrete(limits = rev(layer_levels), drop = FALSE) +
  scale_fill_viridis_c(limits = c(0, 1), labels = percent_label,
                       oob = scales::squish, na.value = "grey88") +
  scale_colour_identity() +
  labs(x = "Cell type", y = "Manual layer", fill = "Mean proportion") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        axis.text.x = element_text(angle = 35, hjust = 1))

ggsave(file.path(out_dir, "cell_type_proportions_by_layer.png"), layer_plot,
       width = 11, height = 4.8, dpi = 300, bg = "white")
