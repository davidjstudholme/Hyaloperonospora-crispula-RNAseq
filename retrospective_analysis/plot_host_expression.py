
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from scipy.cluster.hierarchy import linkage, dendrogram
from matplotlib.ticker import FormatStrFormatter

out = Path("retrospective_analysis")

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

infected = set(samples[:3])

orange = "#D55E00"
blue = "#0072B2"

sample_colours = {
    s: orange if s in infected else blue
    for s in samples
}

# --------------------------------------------------
# 1. Read PCA coordinates
# --------------------------------------------------

pca = {}

with (out / "host_expression_PCA.tsv").open() as f:

    reader = csv.reader(f, delimiter="\t")
    header = next(reader)

    # Accommodate R-exported row names

    if header[0] == "":
        header = header[1:]

    for row in reader:

        assert len(row) == len(header) + 1

        sample = row[0]
        record = dict(zip(header, row[1:]))

        assert sample not in pca
        assert record["name"] == sample

        expected_condition = (
            "infected" if sample in infected
            else "uninfected"
        )

        assert record["condition"] == expected_condition

        pca[sample] = (
            float(record["PC1"]),
            float(record["PC2"])
        )

assert set(pca) == set(samples)

# Percentages recorded in the original PCA figure

pc1_variance = 47.5
pc2_variance = 17.2

print("PCA coordinates loaded:")

for sample in samples:
    print(sample, *pca[sample], sep="\t")

# --------------------------------------------------
# 2. Read correlation matrix
# --------------------------------------------------

correlations = {}

with (out / "host_expression_correlation.tsv").open() as f:

    reader = csv.reader(f, delimiter="\t")
    header = next(reader)

    if header[0] == "":
        header = header[1:]

    assert set(header) == set(samples)

    for row in reader:

        assert len(row) == len(header) + 1

        sample = row[0]

        assert sample not in correlations

        correlations[sample] = dict(
            zip(header, map(float, row[1:]))
        )

assert set(correlations) == set(samples)

corr = np.array([
    [correlations[s1][s2] for s2 in samples]
    for s1 in samples
])

assert corr.shape == (6, 6)
assert np.allclose(corr, corr.T)
assert np.allclose(np.diag(corr), 1)
assert np.all(np.isfinite(corr))
assert np.all(np.abs(corr) <= 1)

print("\nCorrelation matrix validated.")

# --------------------------------------------------
# 3. Hierarchical clustering
# --------------------------------------------------

# Reproduce the standard pheatmap clustering:
# Euclidean distance between correlation profiles,
# followed by complete linkage.

tree = linkage(
    corr,
    method="complete",
    metric="euclidean"
)

dendro = dendrogram(
    tree,
    no_plot=True
)

order = dendro["leaves"]

ordered_samples = [
    samples[i] for i in order
]

ordered_corr = corr[np.ix_(order, order)]

print("\nHeatmap sample order:")
print(", ".join(ordered_samples))

original_order = [
    "H21", "H31", "H42",
    "R31", "R13", "R21"
]

if ordered_samples == original_order:

    print("Original heatmap ordering reproduced.")

else:

    print(
        "Note: leaf ordering differs from the "
        "original heatmap."
    )

# --------------------------------------------------
# 4. Graphical settings
# --------------------------------------------------

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.fontsize": 9,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "axes.facecolor": "white"
})

fig = plt.figure(figsize=(10.5, 5.2))

outer = fig.add_gridspec(
    1, 2,
    width_ratios=[1, 1.35],
    wspace=0.25
)

axA = fig.add_subplot(outer[0, 0])

right = outer[0, 1].subgridspec(
    3, 4,
    width_ratios=[0.85, 0.15, 6, 0.28],
    height_ratios=[0.85, 0.15, 6],
    wspace=0.06,
    hspace=0.04
)

ax_top = fig.add_subplot(right[0, 2])
ax_top_strip = fig.add_subplot(right[1, 2])

ax_left = fig.add_subplot(right[2, 0])
ax_left_strip = fig.add_subplot(right[2, 1])

axB = fig.add_subplot(right[2, 2])
ax_colourbar = fig.add_subplot(right[2, 3])

# --------------------------------------------------
# Panel A: principal component analysis
# --------------------------------------------------

for sample in samples:

    x, y = pca[sample]

    colour = sample_colours[sample]

    axA.scatter(
        x, y,
        s=65,
        color=colour,
        zorder=3
    )

    axA.annotate(
        sample,
        (x, y),
        xytext=(0, 8),
        textcoords="offset points",
        ha="center",
        color=colour,
        fontsize=10
    )

axA.set_xlabel(
    f"PC1 ({pc1_variance:.1f}%)"
)

axA.set_ylabel(
    f"PC2 ({pc2_variance:.1f}%)"
)

axA.set_xlim(-40, 50)
axA.set_ylim(-36, 30)

axA.set_xticks([-40, -20, 0, 20, 40])
axA.set_yticks([-30, -20, -10, 0, 10, 20, 30])

axA.set_title(
    "A   Principal component analysis",
    loc="left",
    pad=15
)

# --------------------------------------------------
# Panel B: correlation heatmap and dendrograms
# --------------------------------------------------

dendrogram(
    tree,
    ax=ax_top,
    orientation="top",
    no_labels=True,
    color_threshold=0,
    above_threshold_color="#444444"
)

ax_top.axis("off")

ax_top.set_title(
    "B   Expression correlations",
    loc="left",
    pad=12
)

dendrogram(
    tree,
    ax=ax_left,
    orientation="left",
    no_labels=True,
    color_threshold=0,
    above_threshold_color="#444444"
)

ax_left.invert_yaxis()
ax_left.axis("off")

# Infection status annotation strips

for i, sample in enumerate(ordered_samples):

    colour = sample_colours[sample]

    ax_top_strip.add_patch(
        Rectangle(
            (i - 0.5, 0),
            1, 1,
            facecolor=colour,
            edgecolor="none"
        )
    )

    ax_left_strip.add_patch(
        Rectangle(
            (0, i - 0.5),
            1, 1,
            facecolor=colour,
            edgecolor="none"
        )
    )

ax_top_strip.set_xlim(-0.5, 5.5)
ax_top_strip.set_ylim(0, 1)
ax_top_strip.axis("off")

ax_left_strip.set_xlim(0, 1)
ax_left_strip.set_ylim(5.5, -0.5)
ax_left_strip.axis("off")

# Correlation matrix

cmap = plt.get_cmap("Blues")
norm = mcolors.Normalize(vmin=0.70, vmax=1.00)

image = axB.imshow(
    ordered_corr,
    cmap=cmap,
    norm=norm,
    interpolation="nearest",
    aspect="auto"
)

for i in range(6):

    for j in range(6):

        value = ordered_corr[i, j]

        r, g, b, _ = cmap(norm(value))

        luminance = (
            0.2126 * r
            + 0.7152 * g
            + 0.0722 * b
        )

        text_colour = (
            "white" if luminance < 0.5
            else "#222222"
        )

        axB.text(
            j, i,
            f"{value:.3f}",
            ha="center",
            va="center",
            color=text_colour,
            fontsize=9
        )

axB.set_xticks(
    range(6),
    ordered_samples,
    rotation=45,
    ha="right"
)

axB.set_yticks([])

axB.tick_params(
    axis="both",
    which="both",
    length=0
)

for spine in axB.spines.values():

    spine.set_visible(False)

# Colour scale

colourbar = fig.colorbar(
    image,
    cax=ax_colourbar,
    ticks=[0.7, 0.8, 0.9, 1.0]
)

colourbar.ax.yaxis.set_major_formatter(
    FormatStrFormatter("%.1f")
)

colourbar.set_label("Correlation coefficient")

# --------------------------------------------------
# Shared infection-status legend
# --------------------------------------------------

handles = [
    Line2D(
        [0], [0],
        marker="o",
        linestyle="none",
        markerfacecolor=orange,
        markeredgecolor=orange,
        markersize=7,
        label="Infected"
    ),
    Line2D(
        [0], [0],
        marker="o",
        linestyle="none",
        markerfacecolor=blue,
        markeredgecolor=blue,
        markersize=7,
        label="Uninfected"
    )
]

fig.legend(
    handles=handles,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.015),
    ncol=2,
    frameon=False
)

fig.subplots_adjust(
    left=0.08,
    right=0.92,
    top=0.87,
    bottom=0.22
)

# --------------------------------------------------
# 5. Save publication figure
# --------------------------------------------------

for extension in ["pdf", "svg", "png"]:

    path = out / f"host_expression.{extension}"

    fig.savefig(
        path,
        dpi=300,
        bbox_inches="tight"
    )

    print("Output:", path)

plt.close(fig)

print("\nFigure generation completed.")

