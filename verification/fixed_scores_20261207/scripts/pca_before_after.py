from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CORE = Path("data/extracted/core")
FIG_DIR = Path("outputs/pca")

def read_expression(path: Path) -> pd.DataFrame:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
    frame = pd.read_csv(path, sep="\t", header=None, skiprows=1, index_col=0, low_memory=False)
    if len(header) == frame.shape[1] + 1:
        header = header[1:]
    if frame.shape[1] != len(header):
        raise ValueError(f"Unexpected matrix dimensions in {path}: {frame.shape[1]} values vs {len(header)} sample IDs")
    frame.columns = header
    return frame.apply(pd.to_numeric, errors="coerce").astype(np.float32)

def pca_via_sample_gram(expr_gene_by_sample: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    x = expr_gene_by_sample.to_numpy(dtype=np.float64).T
    x -= np.nanmean(x, axis=0, keepdims=True)
    sd = np.nanstd(x, axis=0, ddof=1, keepdims=True)
    keep = np.isfinite(sd[0]) & (sd[0] > 0)
    x = x[:, keep]
    sd = sd[:, keep]
    x /= sd
    x[~np.isfinite(x)] = 0.0
    n_samples = x.shape[0]
    gram = np.zeros((n_samples, n_samples), dtype=np.float64)
    for start in range(0, x.shape[1], 1500):
        chunk = x[:, start : start + 1500]
        gram += chunk @ chunk.T
    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = np.maximum(eigenvalues[order], 0)
    eigenvectors = eigenvectors[:, order]
    scores = eigenvectors[:, :2] * np.sqrt(eigenvalues[:2])[None, :]
    explained = eigenvalues[:2] / eigenvalues.sum()
    return scores, explained

def metadata_for_directory(directory: Path) -> pd.DataFrame:
    frames = []
    for pheno_path in sorted(directory.glob("GSE*.pheno.txt")):
        df = pd.read_csv(pheno_path, sep="\t")
        df = df.iloc[:, :2].copy()
        df.columns = ["SampleID", "Phenotype"]
        df["Dataset"] = pheno_path.name.split(".")[0]
        frames.append(df)
    return pd.concat(frames, ignore_index=True).drop_duplicates("SampleID")

def before_expression(directory: Path) -> pd.DataFrame:
    matrices = []
    common = None
    for path in sorted(directory.glob("GSE*.expr.txt")):
        frame = read_expression(path)
        common = frame.index if common is None else common.intersection(frame.index, sort=False)
        matrices.append(frame)
    common = list(common)
    return pd.concat([m.loc[common] for m in matrices], axis=1)

def make_s2() -> None:
    core = CORE
    configs = [
        ("COCONUT_1.TB.vs.Control", "TB vs Control"),
        ("COCONUT_2.TB.vs.LTBI", "TB vs LTBI"),
        ("COCONUT_3.LTBI.vs.Control", "LTBI vs Control"),
    ]
    fig, axes = plt.subplots(3, 2, figsize=(13.5, 15), dpi=180)
    phenotype_markers = {"TB": "o", "Control": "s", "LTBI": "^"}
    palette = ["#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#1F78B4"]
    for row, (dirname, comparison) in enumerate(configs):
        directory = core / dirname
        metadata = metadata_for_directory(directory).set_index("SampleID")
        for col, stage in enumerate(["Before COCONUT correction", "After COCONUT correction"]):
            expr = before_expression(directory) if col == 0 else read_expression(directory / "all_merge_expr.txt")
            sample_ids = [s for s in expr.columns if s in metadata.index]
            expr = expr.loc[:, sample_ids]
            meta = metadata.loc[sample_ids]
            scores, explained = pca_via_sample_gram(expr)
            ax = axes[row, col]
            datasets = list(dict.fromkeys(meta["Dataset"].tolist()))
            color_map = {d: palette[i % len(palette)] for i, d in enumerate(datasets)}
            for dataset in datasets:
                for phenotype in meta.loc[meta["Dataset"] == dataset, "Phenotype"].unique():
                    mask = (meta["Dataset"].to_numpy() == dataset) & (meta["Phenotype"].to_numpy() == phenotype)
                    ax.scatter(
                        scores[mask, 0],
                        scores[mask, 1],
                        s=22,
                        alpha=0.75,
                        color=color_map[dataset],
                        marker=phenotype_markers.get(str(phenotype), "o"),
                        edgecolors="none",
                        label=f"{dataset} | {phenotype}",
                    )
            ax.set_title(f"{comparison}: {stage}", fontsize=11, weight="bold")
            ax.set_xlabel(f"PC1 ({explained[0] * 100:.1f}% variance)")
            ax.set_ylabel(f"PC2 ({explained[1] * 100:.1f}% variance)")
            ax.grid(color="#EAEAEA", lw=0.6)
            for side in ["top", "right"]:
                ax.spines[side].set_visible(False)
            ax.text(-0.14, 1.05, chr(ord("A") + row * 2 + col), transform=ax.transAxes, fontsize=14, weight="bold")
            ax.legend(fontsize=6.5, frameon=False, loc="best", ncol=2, markerscale=0.8)
    fig.suptitle("PCA before and after COCONUT batch correction", fontsize=15, weight="bold")
    fig.tight_layout(rect=[0.01, 0.01, 0.99, 0.97])
    out = FIG_DIR / "Supplementary_Figure_S1_PCA_before_after_COCONUT.png"
    fig.savefig(out, dpi=300, facecolor="white", bbox_inches="tight")
    plt.close(fig)

def main():
    global CORE, FIG_DIR
    parser = argparse.ArgumentParser(description="Plot PCA before and after existing COCONUT correction.")
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    data = args.data_root.resolve()
    CORE = data / "core"
    FIG_DIR = args.output_dir.resolve()
    if not CORE.is_dir():
        parser.error("Input core directory does not exist.")
    if FIG_DIR == data or FIG_DIR in data.parents or data in FIG_DIR.parents:
        parser.error("Output must be separate from the input data tree.")
    if FIG_DIR.exists() and any(FIG_DIR.iterdir()):
        parser.error("Output directory must be empty.")
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_s2()


if __name__ == "__main__":
    main()
