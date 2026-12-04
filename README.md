# 人脑 DLPFC 的 Visium 空间转录组分析

本项目分析人脑背外侧前额叶皮层（DLPFC）的 **151507** 和 **151673** 两张 Visium 切片。我用人工分层评估表达 Leiden 与 BANKSY 聚类，聚焦 L5/L6 的细胞组成和潜在通讯，再用边界距离与 SpaceFlow 拟空间顺序查看深层皮层的连续变化。

[下载单文件 HTML 报告](reports/spatial_report.html) · [查看 R Markdown 源文件](reports/spatial_report.Rmd)

## 主要发现

- **表达聚类能定位部分层区。** 151507 的簇 3 中有 730/770 个 spot 标注为 L1。按各人工层内部的表达簇分布计算，L5/L6 的重叠度在 151507 为 **0.887**，是该切片最高的相邻层对，在 151673 为 **0.424**。两张切片都存在跨层共享簇，差异的幅度使这个局部值得对照。
- **BANKSY 的全切片和局部表现不同。** 用同一批有人工标注的 spot 和同一评估口径比较，BANKSY 使 151507 的 ARI 从 **0.320 升至 0.437**，151673 从 **0.333 升至 0.373**。L5/L6 重叠度在 151507 降至 **0.828**，在 151673 升至 **0.701**。
- **深层细胞组成的方向一致。** RCTD 估计的少突胶质细胞（Oligo）平均权重在两张切片均从 L5 到 L6 再到白质（WM）递增。SpatialCellChat 在两张切片均给出 **Excit → Oligo（PSAP–GPR37）** 候选，L5/L6 局部加权分数主要来自 L6 内部，提示潜在通讯。
- **Oligo 在 L6/白质边界附近的变化更明显。** 以边界两侧最近的 100 µm 分箱对照，两张切片的 Oligo 平均估计权重在 L5/L6 交界只增加约 **1 个百分点**，在 L6/白质交界增加约 **4–5 个百分点**。分箱曲线也显示 151673 的 Oligo 和 MOBP 信号在到达白质前已上升。 [距离图](results/boundary_gradient/boundary_distance_maps.png) · [梯度图](results/boundary_gradient/boundary_feature_trends.png)
- **拟空间顺序对两张切片的表现不同。** SpaceFlow 分数与人工层序的 Spearman 相关在 151507 为 **0.960**、151673 为 **−0.400**。151673 的 L6 分数低于 L5，进入白质后回升，说明这次拟合得到的顺序在该切片呈非单调变化。 [拟空间顺序图](results/spatial_pseudotime/pseudospatial_diagnostics.png)

![两张切片的 L5/L6 人工层、表达 Leiden 和 BANKSY 聚类](results/banksy/151673_vs_151507/L5_L6_spatial_comparison.png)

**代表图。** 上行为 151673，下行为 151507。每行从左到右为人工层、表达 Leiden 和 BANKSY。彩色点均为人工标注的 L5/L6 spot，灰点为其余通过 QC 的 spot。簇编号仅在各自切片和方法内有效。

## 数据获取与目录

- **Visium 数据**来自 Maynard 等人公开的 LIBD DLPFC 数据集。151507 从 `spatialLIBD::fetch_data(type = "spe")` 按切片编号提取，151673 由 `STexampleData::Visium_humanDLPFC()` 提供。两者在首次获取时需要联网。 [原始研究](https://doi.org/10.1038/s41593-020-00787-0) · [spatialLIBD](https://research.libd.org/spatialLIBD/reference/fetch_data.html) · [STexampleData](https://bioconductor.org/packages/release/data/experiment/html/STexampleData.html)
- **RCTD 参考**使用 LIBD 的 DLPFC snRNA-seq 对象。用 `DeconvoBuddies::fetch_deconvo_data("sce")` 获取完整参考，将返回的压缩包复制为 `work/sce_DLPFC_annotated.zip`。09 按需将其解压到 `data/reference/`，并读取子目录 `sce_DLPFC_annotated/` 中的 HDF5 对象。 [参考数据下载接口](https://research.libd.org/DeconvoBuddies/reference/fetch_deconvo_data.html)

| 路径 | 内容 |
| --- | --- |
| `scripts/` | 01–11 为 R 脚本，12 为 SpaceFlow 的 Python 脚本 |
| `work/` | 两张切片的各阶段 RDS、RCTD 拟合对象及参考压缩包 |
| `data/reference/` | 解压后的 snRNA-seq 参考和 RCTD 模型缓存 |
| `results/tables/`、`results/figures/` | 质控和表达聚类的表与图 |
| `results/layer_evaluation/`、`results/section_comparison/` | 簇×层计数、相邻层重叠度及 L5/L6 表达簇定位 |
| `results/banksy/`、`results/SVG/` | 空间聚类比较、Moran’s I 排名及候选基因 |
| `results/RCTD/`、`results/CellChat/` | spot 权重、分层组成及通讯候选与空间汇总 |
| `results/boundary_gradient/` | 有符号边界距离、距离分箱与基因表达及 Oligo 权重趋势 |
| `results/spatial_pseudotime/` | 逐 spot 拟空间分数、层序对照指标、诊断图及运行参数 |
| `reports/` | R Markdown 源文件及独立 HTML 报告 |

## 运行顺序

从项目根目录执行。已有 `work/*_input.rds` 时可从 02 开始。重跑 01 时，151507 在 RStudio 中运行脚本末尾以 `sample_id <- "151507"` 为标识的完整加载代码块（当前文件第 40–54 行）。151673 可直接执行下方命令。

```sh
Rscript scripts/01_load_visium_151673.R

for id in 151507 151673; do
  Rscript scripts/02_spatial_qc.R "$id"
  Rscript scripts/03_expression_clustering.R "$id"
done
Rscript scripts/04_evaluate_layers.R work/151507_clustered.rds 4
Rscript scripts/04_evaluate_layers.R work/151673_clustered.rds 5
Rscript scripts/05_compare_sections.R 151673 151507
Rscript scripts/06_inspect_L5_L6.R 151673 151507
Rscript scripts/07_Spatially_Derived_Clusters.R 151673 151507
Rscript scripts/08_Spatially_Variable_Genes.R
```

1. **02–04** 对每张切片分别质控、做表达 Leiden 聚类，再输出按人工层比较的列联表。**05–06** 比较所有相邻层的簇分布并在原组织坐标中定位 L5/L6，作为选取局部区域的依据。
2. **07–08** 用 BANKSY（`lambda = 0.2`、`resolution = 0.05`）与表达 Leiden 共用评估 spot，比较全切片 ARI 和局部重叠度。08 另用 Moran’s I 探索空间变异基因。
3. **09** 的 [`09_Deconvolution.R`](scripts/09_Deconvolution.R) 含交互式调试段。已有 `work/rctd/151507_rctd.rds` 和 `work/rctd/151673_rctd.rds` 时，从 `# summarize rctd` 到文件末尾执行汇总，依赖 04 的 spot 标签。需要重新拟合时，先运行参考对齐、抽样及 151507 拟合的第 1–178 行，再运行第 390–403 行拟合 151673。模型缓存位于 `data/reference/rctd_model/`。
4. **10** 读取 03 的表达对象和 09 的 `results/RCTD/spot_weights_and_layers.tsv`。该脚本会从 `~/Downloads/SpatialCellChat-main.tar.gz` 安装 SpatialCellChat，运行前需在该位置准备 R 源码包。 [SpatialCellChat 项目](https://github.com/jinworks/SpatialCellChat)

```sh
Rscript scripts/10_CellChat.R 151507 151673
```

5. **11** 用 03 的表达对象、04 的人工层与坐标、09 的 RCTD 权重计算 L5/L6 和 L6/WM 的边界梯度。**12** 用 03 的原始计数和空间坐标分别拟合两张切片，再与 04 的人工层序和 11 的有符号距离比较。

```sh
Rscript scripts/11_boundary_gradient.R 151507 151673
python scripts/12_spatial_pseudotime.py 151507 151673
```

12 需要已激活的 Python 3.12 环境及可调用的 `Rscript`。安装命令见脚本开头。训练使用表达和坐标，人工层用于统一分数的展示方向并做事后对照。运行设置记录在 `run_info.json`。 [脚本与依赖](scripts/12_spatial_pseudotime.py) · [运行记录](results/spatial_pseudotime/run_info.json) · [SpaceFlow](https://github.com/hongleir/SpaceFlow)

## 重新渲染报告

从根目录运行下列命令。报告依赖 R、`rmarkdown`、`knitr`、`jsonlite`、Pandoc 及 `results/` 中已保存的表、图和运行记录。渲染只读这些产物。

```sh
Rscript -e 'rmarkdown::render("reports/spatial_report.Rmd", knit_root_dir = normalizePath("."))'
```

如果使用 RStudio 自带的 Pandoc，可在 RStudio 的 Terminal 中执行。当前 Apple Silicon 环境从外部终端调用时，可用以下命令指定 Pandoc。

```sh
RSTUDIO_PANDOC="/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64" \
  Rscript -e 'rmarkdown::render("reports/spatial_report.Rmd", knit_root_dir = normalizePath("."))'
```

渲染生成 `reports/spatial_report.html`，下载后可直接用浏览器打开。分析基于两张成年脑切片和 spot 级混合表达。拟空间分数表示切片内顺序，发育或分化时序需要独立的时间或谱系证据。
