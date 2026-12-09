from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

outdir = Path("retrospective_analysis")

host_file = outdir / "host_DGE_all.tsv"
cluster_file = outdir / "cluster_DGE_all.tsv"

host = pd.read_csv(host_file, sep="\t")
cluster = pd.read_csv(cluster_file, sep="\t")

# ---------- settings ----------
padj_threshold = 0.01
lfc_threshold = 0.0   # use 0.0 unless you specifically want an absolute LFC cutoff

col_up = "#D55E00"     # infected-higher (orange)
col_down = "#0072B2"   # uninfected-higher (blue)
col_ns = "#BDBDBD"     # not significant (grey)

plt.rcParams.update({
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})


def prepare(df):

    df = df.copy()

    # Preserve missing adjusted P-values.
    df["padj_plot"] = df["padj"].clip(
        lower=np.finfo(float).tiny
    )

    df["minuslog10padj"] = -np.log10(df["padj_plot"])

    df["status"] = "NS"

    significant = df["padj"] < padj_threshold

    df.loc[
        significant & (df["log2FoldChange"] > 0),
        "status"
    ] = "Up"

    df.loc[
        significant & (df["log2FoldChange"] < 0),
        "status"
    ] = "Down"

    # Ensure missing P-values cannot appear in volcano plots.
    assert df.loc[
        df["padj"].isna(), "minuslog10padj"
    ].isna().all()

    return df


host = prepare(host)
cluster = prepare(cluster)

# Validate differential expression classifications.

for name, df, expected in [
    ("ORF", host, (441, 452)),
    ("Cluster", cluster, (460, 512))
]:

    up = int((df["status"] == "Up").sum())
    down = int((df["status"] == "Down").sum())

    print(name, "higher:", up, "lower:", down)
    print(name, "missing padj:", df["padj"].isna().sum())

    assert (up, down) == expected, (up, down)

    assert not (
        (df["status"] == "NS")
        & (df["minuslog10padj"] > 2)
        & (df["log2FoldChange"] != 0)
    ).any()

assert padj_threshold == 0.01


# ---------- common axis limits ----------
all_base_means = pd.concat([host["baseMean"], cluster["baseMean"]], ignore_index=True)
all_lfc = pd.concat([host["log2FoldChange"], cluster["log2FoldChange"]], ignore_index=True)
all_mlog10 = pd.concat([host["minuslog10padj"], cluster["minuslog10padj"]], ignore_index=True)

# MA x-axis on log10 scale
xmin = max(all_base_means[all_base_means > 0].min(), 1e-3)
xmax = all_base_means.max()

# symmetrical y-axis for fold change
lfc_abs = np.nanmax(np.abs(all_lfc))
lfc_lim = np.ceil(lfc_abs)

# volcano x-axis
volcano_x = np.ceil(lfc_abs)

# volcano y-axis
volcano_y = np.ceil(all_mlog10.max())

print("COMMON AXIS LIMITS")
print("MA x:", xmin, xmax)
print("MA y:", -lfc_lim, lfc_lim)
print("Volcano x:", -volcano_x, volcano_x)
print("Volcano y:", 0, volcano_y)


def plot_ma(ax, df, title):
    for status, color, z in [
        ("NS", col_ns, 1),
        ("Down", col_down, 2),
        ("Up", col_up, 3),
    ]:
        sub = df[df["status"] == status]
        ax.scatter(
            sub["baseMean"],
            sub["log2FoldChange"],
            s=8,
            c=color,
            alpha=0.75,
            linewidths=0,
            rasterized=True,
            zorder=z
        )

    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xscale("log")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-lfc_lim, lfc_lim)
    ax.set_xlabel("Mean normalised count")
    ax.set_ylabel("log2 fold change")
    ax.set_title(title, loc="left", fontweight="bold")


def plot_volcano(ax, df, title):
    for status, color, z in [
        ("NS", col_ns, 1),
        ("Down", col_down, 2),
        ("Up", col_up, 3),
    ]:
        sub = df[df["status"] == status]
        ax.scatter(
            sub["log2FoldChange"],
            sub["minuslog10padj"],
            s=8,
            c=color,
            alpha=0.75,
            linewidths=0,
            rasterized=True,
            zorder=z
        )

    ax.axvline(0, color="black", linewidth=0.8)
    ax.axhline(-np.log10(padj_threshold), color="black", linewidth=0.8, linestyle="--")
    ax.set_xlim(-volcano_x, volcano_x)
    ax.set_ylim(0, volcano_y)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10 adjusted P")
    ax.set_title(title, loc="left", fontweight="bold")


fig, axes = plt.subplots(2, 2, figsize=(8.2, 7.0), constrained_layout=False)

plot_ma(axes[0, 0], host, "A  Host ORF-level MA plot")
plot_volcano(axes[0, 1], host, "B  Host ORF-level volcano plot")
plot_ma(axes[1, 0], cluster, "C  Cluster-level MA plot")
plot_volcano(axes[1, 1], cluster, "D  Cluster-level volcano plot")

# shared legend
handles = [
    plt.Line2D([0], [0], marker='o', linestyle='', color=col_up, label='Higher in infected', markersize=6),
    plt.Line2D([0], [0], marker='o', linestyle='', color=col_down, label='Higher in uninfected', markersize=6),
    plt.Line2D([0], [0], marker='o', linestyle='', color=col_ns, label='Not significant', markersize=6),
]
fig.legend(
    handles=handles,
    loc="lower center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.5, 0.025)
)

fig.subplots_adjust(
    left=0.10,
    right=0.97,
    top=0.94,
    bottom=0.16,
    hspace=0.40,
    wspace=0.30
)

for ext in ["pdf", "svg", "png"]:
    outfile = outdir / f"Supplementary_Figure_S1.{ext}"
    fig.savefig(outfile, dpi=300, bbox_inches="tight")
    print("Output:", outfile)

plt.close(fig)
print("Figure generation completed.")
