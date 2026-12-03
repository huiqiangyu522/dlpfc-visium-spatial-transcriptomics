library(SpatialExperiment)
# 如果还没安装 BiocManager，先安装它
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
# 使用 BiocManager 安装 spatialLIBD
# BiocManager::install("spatialLIBD")

spe_all <- spatialLIBD::fetch_data(
  type = "spe",
  destdir = path.expand("~/Downloads")
)

spe <- spe_all[, spe_all$sample_id == "151507"]
dim(spe)

spe$ground_truth <- as.character(spe$spatialLIBD)
rm(spe_all)

spe_all <- spatialLIBD::fetch_data(
  type = "spe",
  destdir = path.expand("~/Downloads")
)

spe <- spe_all[, spe_all$sample_id == "151507"]
dim(spe)
# 核对切片、spot 数和人工分层
table(spe$sample_id)
table(spe$in_tissue, useNA = "ifany")
table(spe$ground_truth, useNA = "ifany")

dir.create("work", showWarnings = FALSE)
saveRDS(spe, file.path("work", paste0(sample_id, "_input.rds")))






library(SpatialExperiment)

sample_id <- "151507"
spe_all <- spatialLIBD::fetch_data(type = "spe")
spe <- spe_all[, spe_all$sample_id == sample_id]
spe$ground_truth <- as.character(spe$spatialLIBD)
rm(spe_all)

# 核对切片、spot 数和人工分层
table(spe$sample_id)
table(spe$in_tissue, useNA = "ifany")
table(spe$ground_truth, useNA = "ifany")

dir.create("work", showWarnings = FALSE)
saveRDS(spe, file.path("work", paste0(sample_id, "_input.rds")))
