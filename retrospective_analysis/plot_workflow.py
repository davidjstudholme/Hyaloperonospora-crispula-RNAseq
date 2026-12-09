
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

out = Path("retrospective_analysis")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white"
})

orange = "#D55E00"
blue = "#0072B2"
purple = "#CC79A7"
green = "#009E73"
grey = "#777777"

fig, ax = plt.subplots(figsize=(8.5, 10.5))

ax.set_xlim(0, 100)
ax.set_ylim(0, 125)
ax.axis("off")


def box(x, y, w, h, title, subtitle="",
        colour=grey, alpha=0.10, fontsize=11):

    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.3,rounding_size=1",
        facecolor=colour,
        edgecolor=colour,
        alpha=alpha,
        linewidth=1
    )

    ax.add_patch(patch)

    ax.text(
        x + w/2,
        y + h/2 + (1.4 if subtitle else 0),
        title,
        ha="center",
        va="center",
        fontsize=fontsize,
        fontweight="bold",
        color="#222222"
    )

    if subtitle:

        ax.text(
            x + w/2,
            y + h/2 - 2,
            subtitle,
            ha="center",
            va="center",
            fontsize=9,
            color="#333333"
        )


def section(x, y, w, h, title, colour):

    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.4,rounding_size=1.5",
        facecolor="none",
        edgecolor=colour,
        linewidth=1.2
    )

    ax.add_patch(patch)

    ax.text(
        x + w/2, y + h - 2.6,
        title,
        ha="center",
        va="center",
        fontsize=13,
        fontweight="bold"
    )


def arrow(x1, y1, x2, y2):

    ax.annotate(
        "",
        xy=(x2, y2),
        xytext=(x1, y1),
        arrowprops={
            "arrowstyle": "-|>",
            "color": "#666666",
            "linewidth": 1.1,
            "shrinkA": 0,
            "shrinkB": 0
        }
    )


def line(xs, ys):

    ax.plot(
        xs, ys,
        color="#666666",
        linewidth=1.1
    )


# --------------------------------------------------
# 1. Historical research
# --------------------------------------------------

section(
    2, 65, 96, 58,
    "2015 — Original research",
    grey
)

box(
    6, 105, 42, 11,
    r"Infected $R.\ luteola$",
    "H21, H31, H42",
    orange, 0.15
)

box(
    52, 105, 42, 11,
    r"Uninfected $R.\ luteola$",
    "R13, R21, R31",
    blue, 0.15
)

line([27, 27, 73, 73], [105, 102, 102, 105])
arrow(50, 102, 50, 99)

box(
    20, 90, 60, 9,
    "Illumina RNA sequencing",
    "350.2 million read pairs"
)

arrow(50, 90, 50, 87)

line([27, 73], [87, 87])
arrow(27, 87, 27, 85)
arrow(73, 87, 73, 85)

box(
    6, 76, 42, 9,
    "Primary assemblies",
    "Six transcriptomes",
    purple, 0.18
)

box(
    52, 76, 42, 9,
    "Alternative assemblies",
    "Six transcriptomes",
    green, 0.15
)

# Historical analytical activities are grouped
# without implying that all analyses used both
# assembly sets.

box(
    6, 67.5, 88, 6,
    "Historical sequence and expression analyses",
    fontsize=10
)

# --------------------------------------------------
# 2. Retrospective analyses
# --------------------------------------------------

arrow(50, 65, 50, 61)

section(
    2, 29, 96, 32,
    "2026 — Retrospective reconstruction",
    grey
)

box(
    6, 46, 42, 8.5,
    "Historical data recovery",
    "Provenance and structural validation"
)

box(
    52, 46, 42, 8.5,
    "Expression reanalysis",
    "Individual ORFs and sequence clusters"
)

box(
    6, 34, 42, 8.5,
    "Candidate sequence integration",
    "Effectors and immune receptors"
)

box(
    52, 34, 42, 8.5,
    "Comparative sequence analyses",
    "Diversity and assembly complementarity"
)

# --------------------------------------------------
# 3. Data resource
# --------------------------------------------------

arrow(50, 29, 50, 25)

section(
    2, 2, 96, 23,
    "Data resource",
    green
)

box(
    6, 14, 42, 6,
    "Raw sequencing reads",
    "NCBI SRA",
    green, 0.10,
    fontsize=10
)

box(
    52, 14, 42, 6,
    "Assemblies and sequence catalogues",
    "Zenodo",
    green, 0.10,
    fontsize=10
)

box(
    6, 5, 42, 6,
    "Expression counts and annotations",
    "Zenodo",
    green, 0.10,
    fontsize=10
)

box(
    52, 5, 42, 6,
    "Scripts and documentation",
    "Zenodo",
    green, 0.10,
    fontsize=10
)

fig.subplots_adjust(
    left=0.025,
    right=0.975,
    top=0.985,
    bottom=0.015
)

for extension in ["pdf", "svg", "png"]:

    filename = out / f"workflow.{extension}"

    fig.savefig(
        filename,
        dpi=300,
        bbox_inches="tight"
    )

    print("Output:", filename)

plt.close(fig)

print("Figure generation completed.")

