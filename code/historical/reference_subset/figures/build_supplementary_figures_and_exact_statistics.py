from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from PIL import Image, ImageOps, ImageDraw, ImageFont


V2 = Path(__file__).resolve().parents[1]
ROOT = V2.parent
FIG_DIR = V2 / "02_Supporting_Information_Figures"
TABLE_DIR = V2 / "03_Supporting_Information_Tables"
REPRO_DIR = V2 / "04_Reproducibility"
WORK_DIR = V2 / "04_Reproducibility"


def rank_abs_no_ties(values: np.ndarray) -> np.ndarray:
    order = np.argsort(np.abs(values))
    ranks = np.empty(len(values), dtype=int)
    ranks[order] = np.arange(1, len(values) + 1)
    return ranks


def exact_signed_rank_two_sided(differences: np.ndarray) -> tuple[int, float]:
    differences = np.asarray(differences, dtype=float)
    differences = differences[np.isfinite(differences) & (differences != 0)]
    abs_values = np.abs(differences)
    if len(np.unique(abs_values)) != len(abs_values):
        raise ValueError("Exact no-tie implementation received tied absolute differences.")
    ranks = rank_abs_no_ties(differences)
    w_plus = int(ranks[differences > 0].sum())
    total = int(ranks.sum())
    counts = np.zeros(total + 1, dtype=np.int64)
    counts[0] = 1
    current = 0
    for rank in range(1, len(differences) + 1):
        counts[rank : current + rank + 1] += counts[: current + 1]
        current += rank
    lower = counts[: w_plus + 1].sum()
    upper = counts[w_plus:].sum()
    p = min(1.0, 2.0 * min(lower, upper) / (2 ** len(differences)))
    return w_plus, float(p)


def holm_adjust(p_values: list[float]) -> list[float]:
    m = len(p_values)
    order = np.argsort(p_values)
    adjusted_sorted = np.zeros(m, dtype=float)
    running = 0.0
    for position, idx in enumerate(order):
        value = min(1.0, (m - position) * p_values[idx])
        running = max(running, value)
        adjusted_sorted[position] = running
    adjusted = np.zeros(m, dtype=float)
    for position, idx in enumerate(order):
        adjusted[idx] = adjusted_sorted[position]
    return adjusted.tolist()


def paired_frame(df: pd.DataFrame, id_col: str, time_col: str, baseline, followup) -> pd.DataFrame:
    subset = df[df[time_col].isin([baseline, followup])][[id_col, time_col, "score"]].copy()
    wide = subset.pivot_table(index=id_col, columns=time_col, values="score", aggfunc="first")
    wide = wide.dropna(subset=[baseline, followup])
    return wide.rename(columns={baseline: "baseline", followup: "followup"})


def calculate_treatment_results() -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    source = TABLE_DIR / "Supplementary_Table_S3_treatment_paired_analysis.xlsx"
    g62147 = pd.read_excel(source, sheet_name="GSE62147_scores")
    g40553 = pd.read_excel(source, sheet_name="GSE40553_scores")

    paired: dict[str, pd.DataFrame] = {}
    rows: list[dict] = []

    p1 = paired_frame(g62147, "patient_id", "time", "baseline", "post_6m")
    paired["GSE62147_6m"] = p1
    diff = p1["followup"].to_numpy() - p1["baseline"].to_numpy()
    w, p = exact_signed_rank_two_sided(diff)
    rows.append(
        {
            "dataset": "GSE62147",
            "comparison": "baseline vs 6 months",
            "n_pairs": len(p1),
            "baseline_median": float(p1["baseline"].median()),
            "followup_median": float(p1["followup"].median()),
            "median_paired_change": float(np.median(diff)),
            "W_plus": w,
            "exact_two_sided_p": p,
            "holm_adjusted_p_within_dataset": np.nan,
            "ties_or_zero_differences": 0,
            "score": "3-gene TB score",
        }
    )

    followups = [0.5, 2.0, 6.0, 12.0]
    temp_rows = []
    temp_p = []
    for month in followups:
        key = f"GSE40553_{month:g}m"
        frame = paired_frame(g40553, "patient_id", "month", 0.0, month)
        paired[key] = frame
        diffs = frame["followup"].to_numpy() - frame["baseline"].to_numpy()
        w, p = exact_signed_rank_two_sided(diffs)
        temp_p.append(p)
        temp_rows.append(
            {
                "dataset": "GSE40553",
                "comparison": f"baseline vs {month:g} months",
                "n_pairs": len(frame),
                "baseline_median": float(frame["baseline"].median()),
                "followup_median": float(frame["followup"].median()),
                "median_paired_change": float(np.median(diffs)),
                "W_plus": w,
                "exact_two_sided_p": p,
                "holm_adjusted_p_within_dataset": np.nan,
                "ties_or_zero_differences": 0,
                "score": "3-gene TB score",
            }
        )
    adjusted = holm_adjust(temp_p)
    for row, adj in zip(temp_rows, adjusted):
        row["holm_adjusted_p_within_dataset"] = adj
        rows.append(row)

    results = pd.DataFrame(rows)
    results.to_csv(REPRO_DIR / "treatment_paired_exact_wilcoxon_results.csv", index=False)
    for key, frame in paired.items():
        frame.reset_index().to_csv(REPRO_DIR / f"{key}_paired_scores.csv", index=False)
    return results, paired


def format_p(p: float) -> str:
    if p < 0.001:
        return f"{p:.2e}"
    return f"{p:.3f}"


def make_s4(results: pd.DataFrame, paired: dict[str, pd.DataFrame]) -> None:
    keys = ["GSE62147_6m", "GSE40553_0.5m", "GSE40553_2m", "GSE40553_6m", "GSE40553_12m"]
    titles = [
        "GSE62147: baseline to 6 months",
        "GSE40553: baseline to 0.5 months",
        "GSE40553: baseline to 2 months",
        "GSE40553: baseline to 6 months",
        "GSE40553: baseline to 12 months",
    ]
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.7), dpi=200)
    axes = axes.flatten()
    colors = ["#2C7FB8", "#D95F0E"]
    for i, (key, title) in enumerate(zip(keys, titles)):
        ax = axes[i]
        frame = paired[key]
        for _, row in frame.iterrows():
            ax.plot([0, 1], [row["baseline"], row["followup"]], color="#A6A6A6", alpha=0.55, lw=0.8)
            ax.scatter([0, 1], [row["baseline"], row["followup"]], color=colors, s=12, zorder=3)
        medians = [frame["baseline"].median(), frame["followup"].median()]
        ax.plot([0, 1], medians, color="#111111", lw=2.8, marker="o", ms=5, zorder=4)
        row = results.iloc[i]
        p_text = f"exact P={format_p(row['exact_two_sided_p'])}"
        if row["dataset"] == "GSE40553":
            p_text += f"\nHolm P={format_p(row['holm_adjusted_p_within_dataset'])}"
        ax.text(
            0.03,
            0.97,
            f"n={int(row['n_pairs'])}\nmedian Δ={row['median_paired_change']:.3f}\n{p_text}",
            transform=ax.transAxes,
            va="top",
            fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
        )
        ax.set_xticks([0, 1], ["Baseline", "Follow-up"])
        ax.set_title(title, fontsize=10.5, weight="bold")
        ax.set_ylabel("Fixed 3-gene TB score")
        ax.grid(axis="y", color="#E6E6E6", lw=0.7)
        for side in ["top", "right"]:
            ax.spines[side].set_visible(False)
        ax.text(-0.18, 1.08, chr(ord("A") + i), transform=ax.transAxes, fontsize=14, weight="bold")
    axes[-1].axis("off")
    fig.suptitle("Individual paired changes in the fixed 3-gene TB score during treatment", fontsize=14, weight="bold")
    fig.text(
        0.5,
        0.015,
        "Thin gray lines connect samples from the same patient; black lines connect group medians. "
        "Two-sided exact Wilcoxon signed-rank tests; Holm adjustment for the four GSE40553 comparisons.",
        ha="center",
        fontsize=9,
    )
    fig.tight_layout(rect=[0.02, 0.05, 0.99, 0.94])
    out = FIG_DIR / "Supplementary_Figure_S3_paired_treatment_changes.png"
    fig.savefig(out, dpi=300, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def make_s3() -> None:
    source_dir = (
        ROOT
        / "TB_revision_progress_for_supervisor_20260707"
        / "05_Supplementary_Figures_Tables"
        / "Source_individual_figures"
    )
    panels = [
        ("TB_vs_Control_10gene_fixed_score_roc.png", "A", "Primary: TB vs Control"),
        ("TB_vs_LTBI_10gene_fixed_score_roc.png", "B", "Primary: TB vs LTBI"),
        ("LTBI_vs_Control_10gene_fixed_score_roc.png", "C", "Primary: LTBI vs Control"),
        ("BCG_GSE19491_TB_Control_10gene_fixed_score_roc.png", "D", "BCG cohort: TB vs Control"),
        ("OtherDisease_GSE144127_TB_Control_10gene_fixed_score_roc.png", "E", "GSE144127: TB vs Other disease"),
        ("OtherDisease_GSE37250_TB_Control_10gene_fixed_score_roc.png", "F", "GSE37250: TB vs Other disease"),
    ]
    target_w, target_h = 1500, 1120
    canvas = Image.new("RGB", (target_w * 2, target_h * 3), "white")
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype("arial.ttf", 46)
    title_font = ImageFont.truetype("arial.ttf", 30)
    for idx, (filename, label, title) in enumerate(panels):
        img = Image.open(source_dir / filename).convert("RGB")
        # Remove the source plot title so the assembly has one authoritative,
        # correctly worded title per panel (notably "Other disease", not "Control").
        crop_top = max(1, int(img.height * 0.105))
        img = img.crop((0, crop_top, img.width, img.height))
        img = ImageOps.contain(img, (target_w - 80, target_h - 120))
        x0 = (idx % 2) * target_w
        y0 = (idx // 2) * target_h
        x = x0 + (target_w - img.width) // 2
        y = y0 + 70 + (target_h - 90 - img.height) // 2
        canvas.paste(img, (x, y))
        draw.text((x0 + 25, y0 + 15), label, fill="black", font=font)
        bbox = draw.textbbox((0, 0), title, font=title_font)
        draw.text((x0 + (target_w - (bbox[2] - bbox[0])) // 2, y0 + 22), title, fill="black", font=title_font)
    out = FIG_DIR / "Supplementary_Figure_S2_fixed_signature_ROC.png"
    canvas.save(out, dpi=(300, 300))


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
    core = ROOT / "tb_revision_downloads" / "extracted" / "core"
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


def write_methods_note(results: pd.DataFrame) -> None:
    lines = [
        "# Treatment-monitoring analysis generated from available score tables",
        "",
        "Generated without changing the fixed three-gene score or excluding any complete pair.",
        "",
        "- Test: two-sided exact Wilcoxon signed-rank test.",
        "- Exact calculation was used because the analyzed paired differences had no zero values and no tied absolute differences.",
        "- GSE40553: Holm adjustment was applied across the four prespecified baseline-versus-follow-up comparisons (0.5, 2, 6, and 12 months).",
        "- GSE62147: a single baseline-versus-6-month comparison was performed; no multiplicity adjustment was required.",
        "- Supplementary Figure S3 displays individual paired observations, with thin lines linking measurements from the same participant.",
        "",
        "## Results",
        "",
    ]
    for _, row in results.iterrows():
        adj = ""
        if pd.notna(row["holm_adjusted_p_within_dataset"]):
            adj = f", Holm-adjusted P={row['holm_adjusted_p_within_dataset']:.3g}"
        lines.append(
            f"- {row['dataset']}, {row['comparison']}: n={int(row['n_pairs'])}, "
            f"median paired change={row['median_paired_change']:.4g}, "
            f"exact P={row['exact_two_sided_p']:.3g}{adj}."
        )
    lines += [
        "",
        "## Provenance",
        "",
        f"- Input workbook: `{TABLE_DIR / 'Supplementary_Table_S3_treatment_paired_analysis.xlsx'}`",
        f"- Script: `{Path(__file__)}`",
        "- This note does not supply missing machine-learning details, feature-selection code, funding statements, conflicts of interest, or unprovided datasets.",
    ]
    (REPRO_DIR / "TREATMENT_ANALYSIS_METHODS_AND_RESULTS.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    for directory in [FIG_DIR, TABLE_DIR, REPRO_DIR, WORK_DIR]:
        directory.mkdir(parents=True, exist_ok=True)
    results, paired = calculate_treatment_results()
    make_s4(results, paired)
    make_s3()
    make_s2()
    write_methods_note(results)
    print(results.to_string(index=False))
    print("Generated S2, corrected S3, corrected S4, exact-statistics CSVs, and methods note.")


if __name__ == "__main__":
    main()
