# Run in the project root. The optional second argument is a cluster to highlight.
# Rscript scripts/04_evaluate_layers.R work/151673_clustered.rds
# Input: a single post-QC SpatialExperiment saved after expression clustering.
library(SpatialExperiment)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "work/151673_clustered.rds"
focus <- if (length(args) >= 2) args[2] else NULL
spe <- readRDS(input)

# 1. Identify the section and read both sets of labels from the same spot order.
cd <- colData(spe)
required <- c("sample_id", "label", "ground_truth")
missing_cols <- setdiff(required, names(cd))
if (length(missing_cols)) stop("Missing colData fields: ", paste(missing_cols, collapse = ", "))
ids <- unique(as.character(cd$sample_id))
if (length(ids) != 1L || is.na(ids) || !nzchar(ids)) stop("Expected one tissue section.")
sample_id <- sub("^sample_", "", ids)
if (!grepl("^[[:alnum:]_-]+$", sample_id)) stop("Check sample_id: ", sample_id)
out <- file.path("results", "layer_evaluation", sample_id)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

layers <- c(paste0("L", 1:6), "WM")
layer <- trimws(as.character(cd$ground_truth))
layer[layer %in% c("", "NA")] <- NA_character_
layer <- sub("^Layer[[:space:]]*([1-6])$", "L\\1", layer, ignore.case = TRUE)
unknown <- setdiff(unique(stats::na.omit(layer)), layers)
if (length(unknown)) stop("Check unmapped reference labels: ", paste(unknown, collapse = ", "))
cluster <- factor(cd$label)
if (anyNA(cluster) || any(!nzchar(trimws(levels(cluster))))) stop("Missing cluster labels.")
if (!is.null(focus) && !focus %in% levels(cluster)) stop("Unknown cluster: ", focus)

xy <- spatialCoords(spe)
if (!all(c("pxl_col_in_fullres", "pxl_row_in_fullres") %in% colnames(xy))) {
  stop("Expected full-resolution Visium pixel coordinates. Check spatialCoords(spe).")
}
spots <- data.frame(barcode = colnames(spe), x = xy[, "pxl_col_in_fullres"],
                    y = xy[, "pxl_row_in_fullres"], cluster = cluster,
                    layer = factor(layer, levels = layers))
if (!any(!is.na(spots$layer))) stop("No annotated spots in this section.")
write_tsv <- function(x, file) {
  write.table(x, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# 2. Count only spots with a reference layer. Preserve the full set for the maps.
n <- with(spots, table(cluster, layer))  # table() omits missing reference labels
counts <- as.data.frame(n, responseName = "n")
n_annotated <- rowSums(n)
counts$n_annotated <- as.integer(n_annotated[as.character(counts$cluster)])
counts$pct_in_cluster <- NA_real_
ok <- counts$n_annotated > 0
counts$pct_in_cluster[ok] <- 100 * counts$n[ok] / counts$n_annotated[ok]
write_tsv(counts, "cluster_layer_counts.tsv")
write_tsv(spots, "spot_labels.tsv")

# A cluster with no reference labels has undefined proportions. Keep its audit row.
overview <- do.call(rbind, lapply(levels(cluster), function(k) {
  v <- setNames(as.integer(n[k, ]), colnames(n))
  v <- sort(v[v > 0], decreasing = TRUE)
  nt <- sum(spots$cluster == k)
  # Equal counts are displayed in reference-layer order; use the full table for ties.
  data.frame(cluster = k, n_total = nt, n_annotated = sum(v), n_missing = nt - sum(v),
             first_layer = if (length(v)) names(v)[1] else NA_character_,
             first_pct = if (length(v)) 100 * unname(v[1]) / sum(v) else NA_real_,
             second_layer = if (length(v) > 1) names(v)[2] else NA_character_,
             second_n = if (length(v) > 1) unname(v[2]) else 0,
             row.names = NULL)
}))
write_tsv(overview, "cluster_summary.tsv")
print(overview, row.names = FALSE)

# 3. Each non-empty row sums to 100%. Gray indicates an undefined percentage.
h <- ggplot(counts, aes(layer, cluster, fill = pct_in_cluster)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(is.na(pct_in_cluster), "", sprintf("%.0f", pct_in_cluster)),
                color = pct_in_cluster > 55), size = 3, show.legend = FALSE) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white"), na.value = "gray40") +
  scale_fill_gradient(low = "#f4f8fa", high = "#16557a", limits = c(0, 100), na.value = "grey85") +
  labs(title = paste(sample_id, " | Layers within expression clusters"),
       x = "Manual layer", y = "Expression cluster", fill = "% of labeled spots") +
  theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
ggsave(file.path(out, "cluster_layer_heatmap.png"), h, width = 8,
       height = max(4, 2 + 0.34 * nlevels(cluster)), dpi = 220)

# 4. Use original image coordinates for all maps, including unlabeled spots.
map_base <- ggplot(spots, aes(x, y)) + scale_y_reverse() + coord_equal() +
  theme_void(base_size = 11) + theme(plot.title = element_text(hjust = 0.5))
layer_colors <- c(L1 = "#b03a2e", L2 = "#dd7f19", L3 = "#bea82d", L4 = "#378451",
                  L5 = "#168a98", L6 = "#4768b1", WM = "#86468a")
layer_scale <- function() scale_colour_manual(values = layer_colors, na.value = "grey75")
ref_map <- map_base + geom_point(aes(colour = layer), size = 0.65) +
  layer_scale() + labs(title = "Manual layers", colour = "Layer")
cluster_map <- map_base + geom_point(aes(colour = cluster), size = 0.65) +
  labs(title = "Expression clusters", colour = "Cluster")
maps <- patchwork::wrap_plots(cluster_map, ref_map, nrow = 1)
ggsave(file.path(out, "cluster_vs_layer.png"), maps, width = 11, height = 5.5, dpi = 220)

if (!is.null(focus)) {
  chosen <- spots[spots$cluster == focus, , drop = FALSE]
  case_map <- map_base + geom_point(colour = "grey88", size = 0.55) +
    geom_point(data = chosen, aes(colour = layer), size = 0.95) +
    layer_scale() + labs(title = paste("Cluster", focus, "colored by manual layer"), colour = "Layer")
  ggsave(file.path(out, paste0("focus_", make.names(focus), ".png")), case_map,
         width = 6, height = 5.5, dpi = 220)
}

# Published example markers. Each panel has its own expression scale.
symbols <- as.character(rowData(spe)$gene_name)
if ("logcounts" %in% assayNames(spe)) {
  for (gene in c("PCP4", "MOBP")) {
    idx <- which(symbols == gene)
    if (length(idx) != 1L) {
      message("Skipping marker with missing or ambiguous symbol: ", gene)
      next
    }
    marker_spots <- spots
    marker_spots$expression <- as.numeric(assay(spe, "logcounts")[idx, ])
    g <- map_base + geom_point(data = marker_spots, aes(colour = expression), size = 0.8) +
      scale_colour_viridis_c() + labs(title = paste(sample_id, gene), colour = "logcounts")
    ggsave(file.path(out, paste0("marker_", gene, ".png")), g, width = 6, height = 5.5, dpi = 220)
  }
} else {
  message("Marker maps skipped: no logcounts assay.")
}
message("Evaluated ", sum(n), " of ", nrow(spots), " QC-passed spots. Output: ", out)
