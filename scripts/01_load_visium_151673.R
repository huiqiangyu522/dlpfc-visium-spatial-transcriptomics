library(SpatialExperiment)
library(STexampleData)
library(ggspavis)
library(patchwork)
library(scrapper)
library(pheatmap)
spe <- Visium_humanDLPFC()    # 首次运行需要联网下载

dim(spe)                      # 行是基因，列是 spot
table(spe$in_tissue)          # 0 表示组织外，1 表示组织内
head(spatialCoords(spe))      # 每个 spot 在组织图像上的像素坐标
imgData(spe)                  # 图像及其缩放比例

plotCoords(spe)

dir.create("work", showWarnings = FALSE)
spe <- STexampleData::Visium_humanDLPFC()
saveRDS(spe, "work/151673_input.rds")