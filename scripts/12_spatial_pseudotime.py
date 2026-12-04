#!/usr/bin/env python3
"""在每张 DLPFC 切片上用 SpaceFlow 和 DPT 推断拟空间顺序。

从项目根目录运行：
    python scripts/12_spatial_pseudotime.py 151507 151673

建议在独立的 Python 3.12 环境安装依赖。SpaceFlow 1.0.4 使用 NetworkX 2 的接口。
    python -m pip install "networkx==2.8.8" "scanpy>=1.10,<1.12" \
        "torch>=2.6,<2.10" torch-geometric gudhi cmcrameri
    python -m pip install --no-deps "SpaceFlow==1.0.4"

需要 Rscript 及第 03 步使用的 Bioconductor 包，将 RDS 中的原始稀疏计数
转为临时 Matrix Market 文件。模型训练只用表达和坐标。人工层用于确定展示方向
及对照，第 11 步距离用于事后比较。0–1 分数表示切片内顺序。
"""

from __future__ import annotations

import argparse
from importlib.metadata import version
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.io import mmread
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist
from scipy.stats import rankdata, spearmanr
import torch
from SpaceFlow import SpaceFlow


SECTIONS = ("151507", "151673")
LAYERS = ("L1", "L2", "L3", "L4", "L5", "L6", "WM")
DISTANCE_COLUMN = "l5_l6_distance_um"
SPATIAL_NEIGHBORS = 10
DIFFUSION_NEIGHBORS = 20
LATENT_DIMENSIONS = 50

EXPORT_COUNTS = r"""
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(SpatialExperiment))
spe <- readRDS(args[1L])
if (!inherits(spe, "SpatialExperiment")) stop("第 03 步对象不是 SpatialExperiment。")
xy <- spatialCoords(spe)[, c("pxl_col_in_fullres", "pxl_row_in_fullres"), drop = FALSE]
counts <- SummarizedExperiment::assay(spe, "counts", withDimnames = FALSE)
if (!inherits(counts, "sparseMatrix")) stop("预期第 03 步保存稀疏 counts。")
keep <- Matrix::rowSums(counts > 0) >= 3L
if (!any(keep)) stop("没有基因在至少三个 spot 中检出。")
invisible(Matrix::writeMM(counts[keep, , drop = FALSE], file.path(args[2L], "counts.mtx")))
writeLines(rownames(spe)[keep], file.path(args[2L], "genes.txt"))
spots <- data.frame(barcode = colnames(spe), x = xy[, 1L], y = xy[, 2L])
write.table(spots, file.path(args[2L], "spots.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
"""


def positive_int(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("请提供正整数")
    return number


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="用 SpaceFlow 推断 DLPFC 切片的拟空间顺序。")
    parser.add_argument("sections", nargs="*", metavar="SECTION", help="151507、151673，默认两张")
    parser.add_argument("--out-dir", type=Path, default=Path("results/spatial_pseudotime"))
    parser.add_argument("--boundary-table", type=Path, help="可选的第 11 步 spot_gradients.tsv")
    parser.add_argument("--epochs", type=positive_int, default=150, help="训练轮数上限")
    parser.add_argument("--n-top-genes", type=positive_int, default=3000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--threads", type=positive_int, default=4, help="PyTorch CPU 线程数")
    args = parser.parse_args()
    args.sections = args.sections or list(SECTIONS)
    if len(set(args.sections)) != len(args.sections) or not set(args.sections) <= set(SECTIONS):
        parser.error("请提供不同的切片编号 151507 或 151673。")
    if not 0 <= args.seed < 2**32:
        parser.error("--seed 须为 0 至 2^32 - 1 的整数。")
    return args


def load_section(root: Path, section: str, scratch: Path) -> tuple[ad.AnnData, pd.DataFrame]:
    source = root / "work" / f"{section}_clustered.rds"
    labels = root / "results" / "layer_evaluation" / section / "spot_labels.tsv"
    for path in (source, labels):
        if not path.is_file():
            raise FileNotFoundError(f"缺少输入文件 {path}")

    export = scratch / "export_counts.R"
    export.write_text(EXPORT_COUNTS, encoding="utf-8")
    subprocess.run(["Rscript", "--vanilla", str(export), str(source), str(scratch)], check=True)

    obs = pd.read_csv(scratch / "spots.tsv", sep="\t", dtype={"barcode": str}).set_index("barcode")
    manual = pd.read_csv(labels, sep="\t", dtype={"barcode": str, "layer": str}).set_index("barcode")
    xy_columns = ["x", "y"]
    if (not obs.index.is_unique or not manual.index.is_unique or obs.index.hasnans
            or manual.index.hasnans or set(obs.index) != set(manual.index)):
        raise ValueError(f"{section} 的第 03 步与第 04 步 barcode 不一致。")
    manual = manual.reindex(obs.index)
    xy = obs[xy_columns].to_numpy(dtype=float)
    if (not np.isfinite(xy).all() or len(np.unique(xy, axis=0)) != len(xy)
            or not np.allclose(xy, manual[xy_columns].to_numpy(), atol=1e-8, rtol=0)):
        raise ValueError(f"{section} 的坐标无效、重复或与第 04 步不一致。")
    if not set(manual["layer"].dropna()) <= set(LAYERS):
        raise ValueError(f"{section} 有未识别的人工层。")

    genes = pd.Index((scratch / "genes.txt").read_text(encoding="utf-8").splitlines())
    counts = csr_matrix(mmread(scratch / "counts.mtx").T, dtype=np.float32)
    if (counts.shape != (len(obs), len(genes)) or not genes.is_unique
            or not np.isfinite(counts.data).all() or np.any(counts.data < 0)
            or np.any(np.asarray(counts.sum(axis=1)).ravel() <= 0)):
        raise ValueError(f"{section} 的稀疏计数、基因或 spot 数无效。")
    adata = ad.AnnData(counts, obs=pd.DataFrame(index=obs.index), var=pd.DataFrame(index=genes))
    adata.obsm["spatial"] = xy
    return adata, manual[xy_columns + ["layer"]]


def run_spaceflow(adata: ad.AnnData, args: argparse.Namespace, scratch: Path) -> np.ndarray:
    if adata.n_obs > 5000:
        raise ValueError("此流程使用完整空间正则项，当前限定每张切片至多 5000 个 spot。")
    if adata.n_obs <= DIFFUSION_NEIGHBORS or adata.n_vars < args.n_top_genes:
        raise ValueError("spot 或有效基因数不足，请核对输入及 --n-top-genes。")
    barcodes = adata.obs_names.copy()
    model = SpaceFlow.SpaceFlow(adata=adata)
    model.preprocessing_data(n_top_genes=args.n_top_genes, n_neighbors=SPATIAL_NEIGHBORS)
    if not model.adata_preprocessed.obs_names.equals(barcodes):
        raise ValueError("SpaceFlow 预处理改变了 spot 顺序。")
    # 1.0.4 加速分支对两个空间端点取了相同索引。小于等于 5000 个 spot
    # 时显式关闭加速，使用完整的空间正则项。
    embedding = model.train(
        embedding_save_filepath=str(scratch / "embedding.tsv"),
        spatial_regularization_strength=0.1,
        z_dim=LATENT_DIMENSIONS,
        epochs=args.epochs,
        random_seed=args.seed,
        regularization_acceleration=False,
    )
    if embedding is None or embedding.shape != (len(barcodes), LATENT_DIMENSIONS):
        raise ValueError("SpaceFlow 未生成预期维度的嵌入。")
    if not np.isfinite(embedding).all() or np.all(embedding == embedding[0]):
        raise ValueError("SpaceFlow 嵌入含无效值或没有变化。")
    return embedding


def diffusion_scores(embedding: np.ndarray, seed: int) -> tuple[np.ndarray, np.ndarray, int, int]:
    latent = ad.AnnData(embedding)
    sc.pp.neighbors(latent, n_neighbors=DIFFUSION_NEIGHBORS, use_rep="X", random_state=seed)
    sc.tl.diffmap(latent, random_state=seed)
    # 与 SpaceFlow 的 pSM 起点规则一致：选择到所有嵌入点距离之和最大的 spot。
    distances = cdist(embedding, embedding)
    root = int(distances.sum(axis=1).argmax())
    # 用起点的最近不同嵌入 spot 做一次起点敏感性检查。
    root_distances = distances[root].copy()
    root_distances[root_distances == 0] = np.inf
    alternate = int(root_distances.argmin())

    def score_from(index: int) -> np.ndarray:
        latent.uns["iroot"] = index
        sc.tl.dpt(latent)
        score = latent.obs["dpt_pseudotime"].to_numpy(dtype=float, copy=True)
        score[~np.isfinite(score)] = np.nan
        return score

    return score_from(root), score_from(alternate), root, alternate


def orient_toward_wm(score: np.ndarray, layers: pd.Series) -> tuple[np.ndarray, str]:
    shallow = score[layers.eq("L1").fillna(False).to_numpy() & np.isfinite(score)]
    deep = score[layers.eq("WM").fillna(False).to_numpy() & np.isfinite(score)]
    if not shallow.size or not deep.size or np.median(shallow) == np.median(deep):
        return score.copy(), "undetermined"
    if np.median(deep) < np.median(shallow):
        return 1 - score, "flipped"
    return score.copy(), "as_inferred"


def read_boundary_distances(path: Path) -> pd.DataFrame:
    gradient = pd.read_csv(path, sep="\t", dtype={"section": str, "barcode": str, "layer": str})
    columns = ["section", "barcode", "x", "y", "layer", "signed_distance_um"]
    required = set(columns + ["boundary"])
    missing = required - set(gradient.columns)
    if missing:
        raise ValueError(f"{path} 缺少列 {', '.join(sorted(missing))}")
    local = gradient.loc[gradient["boundary"] == "L5/L6", columns]
    if local.duplicated(["section", "barcode"]).any() or local[["section", "barcode"]].isna().any().any():
        raise ValueError(f"{path} 的 L5/L6 切片与 barcode 组合缺失或重复。")
    return local.rename(columns={"signed_distance_um": DISTANCE_COLUMN})


def add_boundary_distance(spots: pd.DataFrame, distances: pd.DataFrame | None) -> None:
    if distances is None:
        spots[DISTANCE_COLUMN] = np.nan
        return
    section = spots["section"].iloc[0]
    local = distances.loc[distances["section"] == section].set_index("barcode")
    indexed = spots.set_index("barcode")
    if not local.empty:
        expected = indexed.reindex(local.index)
        if (not expected["layer"].equals(local["layer"])
                or not np.allclose(expected[["x", "y"]], local[["x", "y"]], atol=1e-8, rtol=0)):
            raise ValueError(f"{section} 的边界距离表与当前坐标或人工层不一致，请重跑第 11 步。")
    spots[DISTANCE_COLUMN] = spots["barcode"].map(local[DISTANCE_COLUMN])


def rank_correlation(x: pd.Series, y: pd.Series) -> float:
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 3 or x[mask].nunique() < 2 or y[mask].nunique() < 2:
        return np.nan
    return float(spearmanr(x[mask], y[mask]).statistic)


def summarize(spots: pd.DataFrame) -> dict:
    scores = spots["pseudospatial_score"]
    layers = spots["layer"]
    level = layers.map({name: i for i, name in enumerate(LAYERS)})
    l5 = scores[layers == "L5"].dropna().to_numpy()
    l6 = scores[layers == "L6"].dropna().to_numpy()
    # 描述性指标：任取一个 L6 和一个 L5 spot，L6 排在后面的比例（同分计一半）。
    pair_fraction = np.nan
    if l5.size and l6.size:
        ranks = rankdata(np.concatenate((l5, l6)))
        pair_fraction = (ranks[l5.size:].sum() - l6.size * (l6.size + 1) / 2) / (l5.size * l6.size)
    local = layers.isin(["L5", "L6"])
    distance = spots[DISTANCE_COLUMN]
    return {
        "n_spots": len(spots),
        "n_finite_score": int(scores.notna().sum()),
        "n_annotated_with_score": int((level.notna() & scores.notna()).sum()),
        "n_L5_with_score": l5.size,
        "n_L6_with_score": l6.size,
        "spearman_manual_layer_order": rank_correlation(scores, level),
        "fraction_L6_score_above_L5": pair_fraction,
        "n_L5_L6_with_distance_and_score": int((local & distance.notna() & scores.notna()).sum()),
        "spearman_L5_L6_boundary_distance": rank_correlation(scores[local], distance[local]),
        "spearman_alternative_root": rank_correlation(scores, spots["alternative_root_score"]),
    }


def plot_diagnostics(spots: pd.DataFrame, ids: list[str], path: Path) -> None:
    fig, axes = plt.subplots(
        len(ids), 3, figsize=(13, 4 * len(ids)), squeeze=False, layout="constrained"
    )
    for section, (spatial, layers, gradient) in zip(ids, axes):
        data = spots[spots["section"] == section]
        valid = data[data["pseudospatial_score"].notna()]
        spatial.scatter(data["x"], data["y"], s=4, c="#dddddd", linewidths=0)
        points = spatial.scatter(valid["x"], valid["y"], s=6, c=valid["pseudospatial_score"],
                                 cmap="viridis", vmin=0, vmax=1, linewidths=0)
        spatial.set(title=f"{section} | Within-section order", aspect="equal")
        spatial.invert_yaxis()
        spatial.set_axis_off()
        fig.colorbar(points, ax=spatial, shrink=0.75, label="Score")

        grouped = [valid.loc[valid["layer"] == layer, "pseudospatial_score"] for layer in LAYERS]
        layers.boxplot(grouped, showfliers=False)
        layers.set(xticks=range(1, len(LAYERS) + 1), xticklabels=LAYERS,
                   ylim=(-0.03, 1.03), title="By manual layer", ylabel="Score")

        local = valid[valid["layer"].isin(["L5", "L6"]) & valid[DISTANCE_COLUMN].notna()]
        gradient.set(title="L5/L6 boundary comparison", xlabel="Signed distance (µm)",
                     ylabel="Score", ylim=(-0.03, 1.03))
        if local.empty:
            gradient.text(0.5, 0.5, "Boundary distances unavailable", ha="center",
                          transform=gradient.transAxes)
        else:
            gradient.axvline(0, linestyle="--", color="0.5")
            for layer, color in (("L5", "#2166ac"), ("L6", "#b2182b")):
                group = local[local["layer"] == layer]
                gradient.scatter(group[DISTANCE_COLUMN], group["pseudospatial_score"],
                                 s=8, alpha=0.35, linewidths=0, color=color, label=layer)
            gradient.legend(frameon=False)
    fig.savefig(path, dpi=240, facecolor="white")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    root = Path(__file__).resolve().parent.parent
    out_dir = root / args.out_dir
    boundary_path = root / (args.boundary_table or Path("results/boundary_gradient/spot_gradients.tsv"))
    distances = None
    if boundary_path.is_file():
        distances = read_boundary_distances(boundary_path)
    elif args.boundary_table is not None:
        raise FileNotFoundError(f"找不到指定的边界距离表 {boundary_path}")
    else:
        print("未找到第 11 步距离表，仍将推断拟空间顺序并比较人工层。", flush=True)

    torch.set_num_threads(args.threads)
    sections = []
    metrics = []
    for section in args.sections:
        print(f"开始 {section}", flush=True)
        with TemporaryDirectory(prefix=f"spaceflow-{section}-") as folder:
            scratch = Path(folder)
            adata, spots = load_section(root, section, scratch)
            barcodes = spots.index
            spots = spots.reset_index()
            spots.insert(0, "section", section)
            add_boundary_distance(spots, distances)
            embedding = run_spaceflow(adata, args, scratch)
        raw, alternate, root_index, alternate_index = diffusion_scores(embedding, args.seed)
        spots["raw_dpt_score"] = raw
        spots["pseudospatial_score"], orientation = orient_toward_wm(raw, spots["layer"])
        spots["alternative_root_score"], alt_orientation = orient_toward_wm(
            alternate, spots["layer"]
        )
        sections.append(spots)
        metrics.append({
            "section": section,
            "root_barcode": barcodes[root_index],
            "alternative_root_barcode": barcodes[alternate_index],
            "orientation_L1_to_WM": orientation,
            "alternative_orientation_L1_to_WM": alt_orientation,
            **summarize(spots),
        })

    out_dir.mkdir(parents=True, exist_ok=True)
    all_spots = pd.concat(sections, ignore_index=True)
    all_spots.to_csv(out_dir / "spot_pseudospatial_scores.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(metrics).to_csv(out_dir / "pseudospatial_metrics.tsv", sep="\t",
                                 index=False, na_rep="NA")
    annotated = all_spots[all_spots["layer"].notna()].copy()
    annotated["layer"] = pd.Categorical(annotated["layer"], categories=LAYERS, ordered=True)
    summary = annotated.groupby(["section", "layer"], observed=True)["pseudospatial_score"].agg(
        n_spots="size", n_with_score="count", median="median",
        q25=lambda x: x.quantile(0.25), q75=lambda x: x.quantile(0.75)
    )
    summary.to_csv(out_dir / "layer_score_summary.tsv", sep="\t", na_rep="NA")
    plot_diagnostics(all_spots, args.sections, out_dir / "pseudospatial_diagnostics.png")
    (out_dir / "run_info.json").write_text(json.dumps({
        "sections": args.sections, "seed": args.seed, "epochs_limit": args.epochs,
        "n_top_genes": args.n_top_genes, "torch_threads": args.threads,
        "spatial_neighbors": SPATIAL_NEIGHBORS, "diffusion_neighbors": DIFFUSION_NEIGHBORS,
        "latent_dimensions": LATENT_DIMENSIONS, "spatial_regularization_strength": 0.1,
        "regularization_acceleration": False,
        "boundary_table": str(args.boundary_table or "results/boundary_gradient/spot_gradients.tsv")
        if distances is not None else None,
        "versions": {name: version(name) for name in (
            "SpaceFlow", "scanpy", "anndata", "torch", "torch-geometric", "networkx",
            "gudhi", "numpy", "scipy"
        )},
    }, indent=2) + "\n", encoding="utf-8")
    print(f"拟空间顺序已保存至 {out_dir.resolve()}")


if __name__ == "__main__":
    main()
