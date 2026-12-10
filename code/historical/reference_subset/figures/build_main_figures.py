from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from PIL import Image, ImageOps, ImageDraw, ImageFont, ImageChops


V2 = Path(__file__).resolve().parents[1]
ROOT = V2.parent
OUT = V2 / "02_Main_Figures"
ROC = ROOT / "tb_revision_analysis" / "locked_signature_outputs"
ORIGINAL = ROOT / "tb_revision_materials" / "original_submission" / "PLOS One" / "MainFigures"
TABLE = V2 / "03_Supporting_Information_Tables" / "Supplementary_Table_S3_treatment_paired_analysis.xlsx"


def font(size: int, bold: bool = False):
    name = "arialbd.ttf" if bold else "arial.ttf"
    return ImageFont.truetype(name, size)


def crop_plot_title(image: Image.Image) -> Image.Image:
    image = image.convert("RGB")
    top = int(image.height * 0.105)
    return image.crop((0, top, image.width, image.height))


def assemble_roc(panels, output: Path, rows: int, cols: int, width=2250, height=None) -> None:
    if height is None:
        height = int(width * rows / cols * 0.82)
    cell_w, cell_h = width // cols, height // rows
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)
    for i, (filename, label, title) in enumerate(panels):
        img = crop_plot_title(Image.open(ROC / filename))
        img = ImageOps.contain(img, (cell_w - 90, cell_h - 115))
        x0, y0 = (i % cols) * cell_w, (i // cols) * cell_h
        x = x0 + (cell_w - img.width) // 2
        y = y0 + 75 + (cell_h - 80 - img.height) // 2
        canvas.paste(img, (x, y))
        draw.text((x0 + 22, y0 + 16), label, font=font(46, True), fill="black")
        bbox = draw.textbbox((0, 0), title, font=font(30, True))
        draw.text((x0 + (cell_w - bbox[2] + bbox[0]) // 2, y0 + 22), title, font=font(30, True), fill="black")
    canvas.save(output, dpi=(300, 300), compression="tiff_lzw")


def make_roc_figures() -> None:
    assemble_roc(
        [
            ("TB_vs_Control_10gene_fixed_score_roc.png", "A", "Fixed 10-gene score"),
            ("TB_vs_Control_3gene_fixed_score_roc.png", "B", "Fixed 3-gene score"),
        ],
        OUT / "Figure2.tiff",
        1,
        2,
        height=1125,
    )
    assemble_roc(
        [
            ("TB_vs_LTBI_10gene_fixed_score_roc.png", "A", "Fixed 10-gene score"),
            ("TB_vs_LTBI_3gene_fixed_score_roc.png", "B", "Fixed 3-gene score"),
        ],
        OUT / "Figure3.tiff",
        1,
        2,
        height=1125,
    )
    assemble_roc(
        [("LTBI_vs_Control_10gene_fixed_score_roc.png", "A", "Fixed LTBI-control 10-gene score")],
        OUT / "Figure4.tiff",
        1,
        1,
        width=1500,
        height=1400,
    )
    assemble_roc(
        [
            ("BCG_GSE19491_TB_Control_10gene_fixed_score_roc.png", "A", "GSE19491: 10-gene score"),
            ("BCG_GSE19491_TB_3gene_fixed_score_roc.png", "B", "GSE19491: 3-gene score"),
            ("BCG_GSE29536_TB_Control_10gene_fixed_score_roc.png", "C", "GSE29536: 10-gene score"),
            ("BCG_GSE29536_TB_3gene_fixed_score_roc.png", "D", "GSE29536: 3-gene score"),
            ("OtherDisease_GSE144127_TB_Control_10gene_fixed_score_roc.png", "E", "GSE144127: 10-gene score"),
            ("OtherDisease_GSE144127_TB_3gene_fixed_score_roc.png", "F", "GSE144127: 3-gene score"),
            ("OtherDisease_GSE37250_TB_Control_10gene_fixed_score_roc.png", "G", "GSE37250: 10-gene score"),
            ("OtherDisease_GSE37250_TB_3gene_fixed_score_roc.png", "H", "GSE37250: 3-gene score"),
        ],
        OUT / "Figure5.tiff",
        4,
        2,
        height=2625,
    )


def make_figure7() -> None:
    g1 = pd.read_excel(TABLE, sheet_name="GSE62147_scores")
    g2 = pd.read_excel(TABLE, sheet_name="GSE40553_scores")
    p1 = g1.pivot_table(index="patient_id", columns="time", values="score", aggfunc="first").dropna(
        subset=["baseline", "post_6m"]
    )
    selected = g2[g2["month"].isin([0.0, 0.5, 2.0, 6.0, 12.0])].copy()
    wide = selected.pivot_table(index="patient_id", columns="month", values="score", aggfunc="first")

    fig, axes = plt.subplots(1, 2, figsize=(7.5, 4.2), dpi=300)
    ax = axes[0]
    for _, row in p1.iterrows():
        ax.plot([0, 1], [row["baseline"], row["post_6m"]], color="#BDBDBD", lw=0.8, alpha=0.7)
        ax.scatter([0, 1], [row["baseline"], row["post_6m"]], c=["#2C7FB8", "#D95F0E"], s=14, zorder=3)
    ax.plot(
        [0, 1],
        [p1["baseline"].median(), p1["post_6m"].median()],
        color="black",
        marker="o",
        lw=2.6,
        ms=4,
    )
    ax.set_xticks([0, 1], ["Baseline", "6 months"])
    ax.set_title("GSE62147 (n=26 pairs)", weight="bold")
    ax.text(0.03, 0.97, "median Δ=-4.59\nexact P=5.96×10⁻⁸", transform=ax.transAxes, va="top", fontsize=8)
    ax.set_ylabel("Fixed 3-gene TB score")

    ax = axes[1]
    months = [0.0, 0.5, 2.0, 6.0, 12.0]
    for _, row in wide.iterrows():
        vals = row.reindex(months).to_numpy(dtype=float)
        keep = np.isfinite(vals)
        if keep.sum() >= 2 and keep[0]:
            ax.plot(np.arange(len(months))[keep], vals[keep], color="#BDBDBD", lw=0.65, alpha=0.45)
    medians = [wide[m].median() if m in wide.columns else np.nan for m in months]
    ax.plot(np.arange(len(months)), medians, color="black", lw=2.6, marker="o", ms=4)
    ax.scatter(
        np.repeat(np.arange(len(months)), [wide[m].notna().sum() for m in months]),
        np.concatenate([wide[m].dropna().to_numpy() for m in months]),
        s=9,
        alpha=0.45,
        color="#2C7FB8",
    )
    ax.set_xticks(np.arange(len(months)), ["0", "0.5", "2", "6", "12"])
    ax.set_xlabel("Months after treatment initiation")
    ax.set_title("GSE40553 longitudinal samples", weight="bold")
    ax.text(
        0.03,
        0.97,
        "Holm-adjusted P:\n0.5 m: 1.23×10⁻⁵\n2 m: 2.38×10⁻⁷\n6 m: 1.79×10⁻⁷\n12 m: 1.49×10⁻⁸",
        transform=ax.transAxes,
        va="top",
        fontsize=7.5,
        bbox=dict(facecolor="white", edgecolor="#CCCCCC", alpha=0.9, boxstyle="round,pad=0.25"),
    )
    ax.set_ylabel("Fixed 3-gene TB score")

    for i, ax in enumerate(axes):
        ax.grid(axis="y", color="#E6E6E6", lw=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.text(-0.14, 1.05, chr(ord("A") + i), transform=ax.transAxes, weight="bold", fontsize=12)
    fig.suptitle("Within-patient changes in the fixed 3-gene TB score during treatment", weight="bold", fontsize=12)
    fig.tight_layout(rect=[0.01, 0.01, 0.99, 0.94])
    figure7_path = OUT / "Figure7.tiff"
    fig.savefig(figure7_path, dpi=300, facecolor="white", bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    rgb = Image.open(figure7_path).convert("RGB")
    rgb.save(figure7_path, dpi=(300, 300), compression="tiff_lzw")


def crop_white(image: Image.Image, pad: int = 25) -> Image.Image:
    rgb = image.convert("RGB")
    bg = Image.new("RGB", rgb.size, "white")
    diff = ImageChops.difference(rgb, bg).convert("L")
    bbox = diff.point(lambda p: 255 if p > 8 else 0).getbbox()
    if not bbox:
        return rgb
    left, top, right, bottom = bbox
    return rgb.crop((max(0, left - pad), max(0, top - pad), min(rgb.width, right + pad), min(rgb.height, bottom + pad)))


def convert_existing() -> None:
    fig1 = Image.open(V2 / "01_Main_Documents" / "Figure1_combined_selection_and_workflow.png").convert("RGB")
    fig1 = ImageOps.contain(fig1, (2250, 2625))
    fig1.save(OUT / "Figure1.tiff", dpi=(300, 300), compression="tiff_lzw")
    for number in [6, 8]:
        image = crop_white(Image.open(ORIGINAL / f"Figure{number}.tiff"))
        image = ImageOps.contain(image, (2250, 2625))
        canvas = Image.new("RGB", image.size, "white")
        canvas.paste(image, (0, 0))
        if number == 6:
            draw = ImageDraw.Draw(canvas)
            x0 = int(canvas.width * 0.64)
            draw.rectangle((x0, 80, canvas.width, canvas.height), fill="white")
            labels = [
                ("ANKRD22 + DUSP3 + GBP5", 315),
                ("(GBP5 + DUSP3)/2 − KLF2", 930),
                (
                    "Geometric mean (GBP2, FCGR1B, SERPING1)\n"
                    "− geometric mean (TUBGCP6, TRMT2A, SDR39U1)",
                    1535,
                ),
            ]
            for text, y in labels:
                draw.multiline_text(
                    (x0 + 30, y),
                    text,
                    font=font(31, False),
                    fill="black",
                    spacing=12,
                    anchor="lm",
                )
        canvas.save(OUT / f"Figure{number}.tiff", dpi=(300, 300), compression="tiff_lzw")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    make_roc_figures()
    make_figure7()
    convert_existing()
    for path in sorted(OUT.glob("Figure*.tiff")):
        image = Image.open(path)
        print(path.name, image.size, image.mode, image.info.get("dpi"))


if __name__ == "__main__":
    main()
