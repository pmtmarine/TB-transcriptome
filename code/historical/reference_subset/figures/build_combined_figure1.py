from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from PIL import Image


OUT = Path(r"D:\Codex\TB_revision_submission_ready_20260723_v2")
PNG = OUT / "01_Main_Documents" / "Figure1_combined_selection_and_workflow.png"
TIFF = OUT / "02_Main_Figures" / "Figure1.tiff"

BLUE = "#2d5f8b"
SELECTION = "#e7effb"
METHOD = "#edf4e9"
VALIDATION = "#fff2e3"
OUTPUT = "#f2ebf7"
TEXT = "#111111"


def box(ax, xy, width, height, text, color, fontsize=9.0, lw=1.25):
    x, y = xy
    patch = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.012,rounding_size=0.012",
        linewidth=lw,
        edgecolor=BLUE,
        facecolor=color,
    )
    ax.add_patch(patch)
    ax.text(
        x + width / 2,
        y + height / 2,
        text,
        ha="center",
        va="center",
        fontsize=fontsize,
        color=TEXT,
        linespacing=1.15,
    )


def arrow(ax, start, end):
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="->",
            mutation_scale=12,
            linewidth=1.25,
            color="#333333",
            shrinkA=1,
            shrinkB=1,
        )
    )


fig = plt.figure(figsize=(7.5, 8.0), dpi=300, facecolor="white")
ax = fig.add_axes([0.035, 0.025, 0.93, 0.94])
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")

fig.suptitle(
    "Figure 1. Dataset selection and analysis workflow",
    x=0.5,
    y=0.986,
    fontsize=14,
    fontweight="bold",
)

ax.text(0.01, 0.935, "A", fontsize=13, fontweight="bold", va="top")
ax.text(
    0.055,
    0.935,
    "PRISMA-style GEO dataset identification and screening",
    fontsize=11,
    fontweight="bold",
    va="top",
)

# Panel A: full PRISMA-style main path with step-specific exclusions.
main_x, main_w, main_h = 0.055, 0.43, 0.047
excl_x, excl_w, excl_h = 0.60, 0.345, 0.044
main_y = [0.855, 0.792, 0.729, 0.666, 0.603, 0.540]
main_text = [
    "Records identified from GEO search  (n = 1,465)",
    "Human-sample datasets retained  (n = 497)",
    "Datasets after sample-size filter  (n = 343)",
    "Gene-expression profiling datasets  (n = 298)",
    "Blood-derived transcriptomic datasets  (n = 243)",
    "Final inclusion after manual curation\n33 datasets; 4,399 primary samples",
]
excl_text = [
    "Excluded: non-human datasets\nn = 968",
    "Excluded: ≤20 or insufficient samples\nn = 154",
    "Excluded: non-expression or unusable data\nn = 45",
    "Excluded: non-blood or incompatible sources\nn = 55",
    "Excluded: missing phenotype, duplicate/ambiguous,\nor unsuitable comparison  (n = 210)",
]

for index, (y, label) in enumerate(zip(main_y, main_text)):
    box(
        ax,
        (main_x, y),
        main_w,
        main_h,
        label,
        "#d8e8f8" if index == 5 else SELECTION,
        fontsize=7.9 if index == 5 else 7.15,
    )

for index, label in enumerate(excl_text):
    y = (main_y[index] + main_y[index + 1] + main_h) / 2 - excl_h / 2
    box(ax, (excl_x, y), excl_w, excl_h, label, "#f7f7f7", fontsize=6.25, lw=1.0)

for index in range(5):
    transition_y = (main_y[index] + main_y[index + 1] + main_h) / 2
    arrow(
        ax,
        (main_x + main_w / 2, main_y[index]),
        (main_x + main_w / 2, main_y[index + 1] + main_h),
    )
    arrow(
        ax,
        (main_x + main_w, transition_y),
        (excl_x, transition_y),
    )

ax.plot([0.03, 0.97], [0.505, 0.505], color="#b9c7d5", lw=0.8)
ax.text(0.01, 0.482, "B", fontsize=13, fontweight="bold", va="top")
ax.text(0.055, 0.482, "Signature development and validation", fontsize=11, fontweight="bold", va="top")

# Panel B: four-column, three-level workflow.
cols = [0.055, 0.2925, 0.53, 0.7675]
bw, bh = 0.18, 0.092
ys = [0.35, 0.22, 0.09]

row1 = [
    ("Dataset assignment\nby comparison", METHOD),
    ("Phenotype harmonization\nTB / LTBI / Control\nBCG / OD / HIV", METHOD),
    ("COCONUT integration\ncomparison-specific anchors\nPCA before and after", METHOD),
    ("Random forest\n100 trees; seed 42\ntraining-set feature ranking", METHOD),
]
row2 = [
    ("Within-comparison testing\nMann–Whitney U\nnominal P < 0.05", VALIDATION),
    ("Fixed 10-gene scores\nROC AUC + 95% CI\nno feature reselection", VALIDATION),
    ("External validation\nBCG-vaccinated and\nother-disease controls", VALIDATION),
    ("3-gene TB score\nANKRD22 + DUSP3 + GBP5\npaired treatment test", VALIDATION),
]
row3 = [
    ("Comparison-specific\ncandidate genes", OUTPUT),
    ("Diagnostic signatures\nTB-Control / TB-LTBI /\nLTBI-Control", OUTPUT),
    ("Specificity evidence\nin external cohorts", OUTPUT),
    ("Compact clinical candidate\nand longitudinal\nresponse evidence", OUTPUT),
]

for row, y in [(row1, ys[0]), (row2, ys[1]), (row3, ys[2])]:
    for x, (label, color) in zip(cols, row):
        box(ax, (x, y), bw, bh, label, color, fontsize=6.55)

for i in range(3):
    for c in range(3):
        arrow(
            ax,
            (cols[c] + bw, ys[i] + bh / 2),
            (cols[c + 1], ys[i] + bh / 2),
        )

for c in range(4):
    arrow(
        ax,
        (cols[c] + bw / 2, ys[0]),
        (cols[c] + bw / 2, ys[1] + bh),
    )
    arrow(
        ax,
        (cols[c] + bw / 2, ys[1]),
        (cols[c] + bw / 2, ys[2] + bh),
    )

ax.text(
    0.5,
    0.035,
    "Primary total excludes 43 BCG-vaccinated validation samples. "
    "GSE144127 and GSE62147 are additional external cohorts.",
    fontsize=7.7,
    color="#444444",
    ha="center",
    va="center",
)

fig.savefig(PNG, dpi=300, bbox_inches=None, facecolor="white")
plt.close(fig)

with Image.open(PNG) as image:
    rgb = image.convert("RGB")
    rgb.save(TIFF, format="TIFF", compression="tiff_lzw", dpi=(300, 300))

print(PNG)
print(TIFF)
