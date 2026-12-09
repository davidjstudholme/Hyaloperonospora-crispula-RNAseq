
from pathlib import Path
from collections import Counter
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter

out = Path("retrospective_analysis")

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

orange = "#D55E00"
blue = "#0072B2"
green = "#009E73"
purple = "#CC79A7"
grey = "#999999"

psba_ids = ["ORF_11152", "ORF_6278"]

# --------------------------------------------------
# 1. Load ORF-versus-cluster comparisons
# --------------------------------------------------

def number(value):

    if value.strip() in {"", "NA", "NaN", "nan"}:
        return np.nan

    return float(value)


def boolean(value):

    assert value in {"True", "False"}, value

    return value == "True"


records = {}

with (out / "ORF_vs_cluster_DGE.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        uid = row["orfID"]

        assert uid not in records, uid

        records[uid] = {
            "cluster": row["clusterID"],
            "size": int(row["NumberOfORFs"]),
            "category": row["ReferenceAssociation"],
            "orf_lfc": number(row["ORF_log2FC"]),
            "orf_padj": number(row["ORF_padj"]),
            "orf_sig": boolean(row["ORF_significant"]),
            "cluster_lfc": number(row["Cluster_log2FC"]),
            "cluster_padj": number(row["Cluster_padj"]),
            "cluster_sig": boolean(row["Cluster_significant"])
        }

assert len(records) == 22428

# Validate significance classifications

for uid, r in records.items():

    assert r["orf_sig"] == (
        np.isfinite(r["orf_padj"])
        and r["orf_padj"] < 0.01
    ), uid

    assert r["cluster_sig"] == (
        np.isfinite(r["cluster_padj"])
        and r["cluster_padj"] < 0.01
    ), uid

# --------------------------------------------------
# 2. Compare significance classifications
# --------------------------------------------------

orf_significant = {
    uid for uid, r in records.items()
    if r["orf_sig"]
}

cluster_significant = {
    uid for uid, r in records.items()
    if r["cluster_sig"]
}

both = orf_significant & cluster_significant

orf_only = orf_significant - cluster_significant

cluster_only = cluster_significant - orf_significant

print("SIGNIFICANCE OVERLAP")
print("ORF-level significant:", len(orf_significant))
print("Cluster-level significant ORFs:", len(cluster_significant))
print("ORF only:", len(orf_only))
print("Both:", len(both))
print("Cluster only:", len(cluster_only))

assert len(orf_significant) == 893
assert len(both) == 760
assert len(orf_only) == 133
assert len(cluster_only) == 480

# --------------------------------------------------
# 3. Identify comparable fold changes
# --------------------------------------------------

comparable = {
    uid: r for uid, r in records.items()
    if np.isfinite(r["orf_lfc"])
    and np.isfinite(r["cluster_lfc"])
    and np.isfinite(r["orf_padj"])
    and np.isfinite(r["cluster_padj"])
}

singletons = [
    r for r in comparable.values()
    if r["size"] == 1
]

multi = [
    r for r in comparable.values()
    if r["size"] > 1
]

print("\nCOMPARABLE FOLD CHANGES")
print("Total:", len(comparable))
print("Singleton ORFs:", len(singletons))
print("Multi-ORF cluster members:", len(multi))

# --------------------------------------------------
# 4. Recover psbA counts
# --------------------------------------------------

psba_counts = {}

with (out / "ORF_counts.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        uid = row["orfID"]

        if uid in psba_ids:

            assert uid not in psba_counts

            psba_counts[uid] = np.array([
                int(row[s]) for s in samples
            ])

assert set(psba_counts) == set(psba_ids)

psba1 = psba_counts[psba_ids[0]]
psba2 = psba_counts[psba_ids[1]]

combined = psba1 + psba2

assert np.array_equal(
    combined,
    [167, 158, 494, 587, 282, 732]
)

cluster_id = records[psba_ids[0]]["cluster"]

assert cluster_id == records[psba_ids[1]]["cluster"]

members = {
    uid for uid, r in records.items()
    if r["cluster"] == cluster_id
}

assert members == set(psba_ids)

# Independently validate aggregated counts

found = False

with (out / "cluster_counts.tsv").open() as f:

    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:

        if row["clusterID"] == cluster_id:

            assert not found

            observed = np.array([
                int(row[s]) for s in samples
            ])

            assert np.array_equal(observed, combined)

            found = True

assert found

print("\npsbA COUNTS")
print("Sample", *psba_ids, "Combined", sep="\t")

for i, s in enumerate(samples):

    print(
        s, psba1[i], psba2[i], combined[i],
        sep="\t"
    )

print("\npsbA DIFFERENTIAL EXPRESSION")

for uid in psba_ids:

    r = records[uid]

    print(
        uid,
        r["orf_lfc"],
        r["orf_padj"],
        sep="\t"
    )

r = records[psba_ids[0]]

print(
    "Aggregated cluster",
    r["cluster_lfc"],
    r["cluster_padj"],
    sep="\t"
)

assert records[psba_ids[0]]["orf_sig"]
assert records[psba_ids[1]]["orf_sig"]
assert not r["cluster_sig"]

# --------------------------------------------------
# 5. Write supplementary summary tables
# --------------------------------------------------

with (out / "DGE_overlap_summary.tsv").open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow(["SignificanceCategory", "NumberOfORFs"])

    writer.writerows([
        ["ORF_only", len(orf_only)],
        ["Both", len(both)],
        ["Cluster_only", len(cluster_only)]
    ])

with (out / "psbA_count_summary.tsv").open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "Sample",
        *psba_ids,
        "AggregatedCount"
    ])

    for i, s in enumerate(samples):

        writer.writerow([
            s, psba1[i], psba2[i], combined[i]
        ])

# --------------------------------------------------
# 6. Graphical settings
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

fig = plt.figure(figsize=(9, 8))

gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1.2, 1],
    width_ratios=[1.25, 1],
    hspace=0.55,
    wspace=0.45
)

axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, :])

# --------------------------------------------------
# Panel A: fold-change comparison
# --------------------------------------------------

for group, colour, label in [
    (singletons, grey, "Singleton ORFs"),
    (multi, green, "Multi-ORF cluster members")
]:

    axA.scatter(
        [r["orf_lfc"] for r in group],
        [r["cluster_lfc"] for r in group],
        s=8,
        color=colour,
        alpha=0.35,
        edgecolors="none",
        label=label,
        rasterized=True
    )

max_abs = max(
    max(abs(r["orf_lfc"]), abs(r["cluster_lfc"]))
    for r in comparable.values()
)

limit = max(2, np.ceil(max_abs) + 1)

axA.plot(
    [-limit, limit],
    [-limit, limit],
    linestyle="--",
    color="#555555",
    linewidth=0.8,
    zorder=1
)

axA.axhline(0, color="#bbbbbb", linewidth=0.6)
axA.axvline(0, color="#bbbbbb", linewidth=0.6)

for i, uid in enumerate(psba_ids):

    r = records[uid]

    axA.scatter(
        r["orf_lfc"],
        r["cluster_lfc"],
        marker="D",
        color=orange,
        edgecolor="#333333",
        linewidth=0.6,
        s=45,
        zorder=5,
        label="psbA ORFs" if i == 0 else None
    )

    axA.annotate(
        uid,
        (r["orf_lfc"], r["cluster_lfc"]),
        xytext=(-6 if i == 0 else 6, 9),
        textcoords="offset points",
        ha="right" if i == 0 else "left",
        fontsize=8
    )

axA.set_xlim(-limit, limit)
axA.set_ylim(-limit, limit)

axA.set_aspect("equal", adjustable="box")

axA.set_xlabel("ORF-level log2 fold change")
axA.set_ylabel("Cluster-level log2 fold change")

axA.set_title(
    "A   Comparison of fold changes",
    loc="left"
)

axA.legend(
    loc="upper left",
    frameon=False,
    fontsize=8
)

# --------------------------------------------------
# Panel B: significance overlap
# --------------------------------------------------

labels = [
    "ORF only",
    "Both",
    "Cluster only"
]

values = [
    len(orf_only),
    len(both),
    len(cluster_only)
]

y = np.arange(3)

axB.barh(
    y,
    values,
    color=[purple, grey, green],
    height=0.6
)

for i, value in enumerate(values):

    axB.text(
        value + 15, i,
        f"{value:,}",
        va="center"
    )

axB.set_yticks(y, labels)
axB.invert_yaxis()
axB.set_xlim(0, 900)

axB.set_xlabel("Number of distinct ORFs")

axB.set_title(
    "B   Significant differential expression",
    loc="left"
)

axB.text(
    0.98, 0.04,
    "Adjusted P < 0.01",
    transform=axB.transAxes,
    ha="right",
    fontsize=9
)

# --------------------------------------------------
# Panel C: psbA counts
# --------------------------------------------------

x = np.arange(len(samples))
width = 0.23

axC.bar(
    x - width,
    psba1,
    width,
    color=purple,
    label="ORF_11152"
)

axC.bar(
    x,
    psba2,
    width,
    color=green,
    label="ORF_6278"
)

axC.bar(
    x + width,
    combined,
    width,
    color=grey,
    label="Aggregated cluster"
)

axC.set_xticks(x, samples)

for i, label in enumerate(axC.get_xticklabels()):

    label.set_color(orange if i < 3 else blue)
    label.set_fontweight("bold")

axC.set_ylabel("Raw assigned counts")
axC.set_ylim(0, 1000)

axC.set_title(
    "C   Effect of aggregating two nearly identical "
    r"$psbA$ ORFs",
    loc="left"
)

axC.set_axisbelow(True)

axC.grid(
    axis="y",
    color="#dddddd",
    linewidth=0.5
)

axC.legend(
    loc="upper left",
    frameon=False,
    ncol=3
)

fig.subplots_adjust(
    left=0.12,
    right=0.96,
    top=0.94,
    bottom=0.10
)

# --------------------------------------------------
# 7. Save figure
# --------------------------------------------------

for extension in ["pdf", "svg", "png"]:

    path = out / f"DGE_redundancy.{extension}"

    fig.savefig(
        path,
        dpi=300,
        bbox_inches="tight"
    )

    print("Output:", path)

plt.close(fig)

print("\nFigure generation completed.")

