
from pathlib import Path
from collections import Counter, defaultdict
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import MaxNLocator

out = Path("retrospective_analysis")

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

infected = set(samples[:3])
uninfected = set(samples[3:])

orange = "#D55E00"
blue = "#0072B2"
green = "#009E73"
purple = "#CC79A7"
grey = "#999999"

# --------------------------------------------------
# 1. Load integrated WY candidate annotations
# --------------------------------------------------

candidates = {}

with (out / "WY_candidates_integrated.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        uid = row["UniquePeptideID"]

        assert uid not in candidates, uid

        origins = set()

        for sample in samples:

            value = row[f"{sample}_present"]

            assert value in {"0", "1"}

            if value == "1":
                origins.add(sample)

        assert len(origins) == int(row["NumberOfSamples"])
        assert origins
        assert not origins & uninfected
        assert row["GroupRepresentation"] == "Infected_only"

        candidates[uid] = {
            "origins": origins,
            "identity": float(row["HistoricalBLASTIdentityPct"]),
            "coverage": float(row["HistoricalBLASTQueryCoveragePct"]),
            "evalue": float(row["HistoricalBLASTEvalue"]),
            "inHpa": int(row["HistoricalInHpa"])
        }

assert len(candidates) == 37

assert all(
    r["inHpa"] in {0, 1}
    for r in candidates.values()
)

sequence_representation = Counter(
    len(r["origins"])
    for r in candidates.values()
)

assert sequence_representation == {
    1: 21, 2: 3, 3: 13
}

print("DISTINCT WY CANDIDATES")
print("Total:", len(candidates))

for n in [1, 2, 3]:

    print(
        f"Represented in {n} sample(s):",
        sequence_representation[n]
    )

# --------------------------------------------------
# 2. Load WY sequence clustering results
# --------------------------------------------------

clusters = defaultdict(set)
cluster_sizes = {}
seen_members = set()

with (out / "WY_sequence_clusters.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        threshold = float(row["IdentityThreshold"])

        if threshold != 98:
            continue

        assert float(row["MinimumBidirectionalCoverage"]) == 90

        cid = row["ClusterID"]
        uid = row["UniquePeptideID"]
        size = int(row["ClusterSize"])

        assert uid in candidates
        assert uid not in seen_members

        seen_members.add(uid)
        clusters[cid].add(uid)

        if cid in cluster_sizes:

            assert cluster_sizes[cid] == size

        else:

            cluster_sizes[cid] = size

assert seen_members == set(candidates)
assert len(clusters) == 25

for cid, members in clusters.items():

    assert len(members) == cluster_sizes[cid]

size_distribution = Counter(
    len(members) for members in clusters.values()
)

assert size_distribution == {
    1: 14, 2: 10, 3: 1
}

# Reconstruct sample representation of clusters

cluster_origins = {}

for cid, members in clusters.items():

    origins = set()

    for uid in members:

        origins.update(candidates[uid]["origins"])

    cluster_origins[cid] = origins

cluster_representation = Counter(
    len(origins)
    for origins in cluster_origins.values()
)

assert cluster_representation == {
    1: 8, 2: 3, 3: 14
}

print("\nWY SEQUENCE CLUSTERS")
print("Total:", len(clusters))
print("Cluster size distribution:", dict(size_distribution))

for n in [1, 2, 3]:

    print(
        f"Represented in {n} sample(s):",
        cluster_representation[n]
    )

# --------------------------------------------------
# 3. Validate secretome totals
# --------------------------------------------------

secretome_unique = set()
secretome_records = 0

with (out / "secretome_peptide_mapping.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        secretome_records += 1

        secretome_unique.add(
            row["UniquePeptideID"]
        )

assert secretome_records == 109453
assert len(secretome_unique) == 24382
assert set(candidates) <= secretome_unique

print("\nHISTORICAL SECRETOME")
print("Original peptide records:", secretome_records)
print("Distinct peptide sequences:", len(secretome_unique))

# --------------------------------------------------
# 4. Summarise historical BLASTP annotations
# --------------------------------------------------

blast_groups = {
    status: [
        r for r in candidates.values()
        if r["inHpa"] == status
    ]
    for status in [0, 1]
}

assert len(blast_groups[0]) == 12
assert len(blast_groups[1]) == 25

print("\nHISTORICAL BLASTP CLASSIFICATIONS")

for status in [0, 1]:

    group = blast_groups[status]

    identities = [r["identity"] for r in group]
    coverages = [r["coverage"] for r in group]
    evalues = [r["evalue"] for r in group]

    assert all(0 <= v <= 100 for v in identities)
    assert all(0 <= v <= 100 for v in coverages)
    assert all(v >= 0 for v in evalues)

    print("inHpa =", status)
    print("  Candidates:", len(group))
    print("  Identity range:", min(identities), max(identities))
    print("  Coverage range:", min(coverages), max(coverages))
    print("  E-value range:", min(evalues), max(evalues))

# --------------------------------------------------
# 5. Write figure source data
# --------------------------------------------------

with (out / "WY_figure_recovery_summary.tsv").open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow(["Stage", "Count"])

    writer.writerows([
        ["Secretome_records", secretome_records],
        ["Distinct_secretome_sequences", len(secretome_unique)],
        ["Historical_WY_candidates", len(candidates)],
        ["WY_clusters_98id_90cov", len(clusters)]
    ])

with (out / "WY_sample_representation_summary.tsv").open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "NumberOfSamples",
        "DistinctSequences",
        "SequenceClusters"
    ])

    for n in [1, 2, 3]:

        writer.writerow([
            n,
            sequence_representation[n],
            cluster_representation[n]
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

fig = plt.figure(figsize=(9, 7.5))

gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1, 1.15],
    width_ratios=[1, 1],
    hspace=0.48,
    wspace=0.35
)

axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, :])

# --------------------------------------------------
# Panel A: candidate recovery
# --------------------------------------------------

axA.set_xlim(0, 1)
axA.set_ylim(0, 1)
axA.axis("off")

axA.set_title(
    "A   Recovery of WY candidates",
    loc="left",
    pad=10
)

stages = [
    (
        secretome_records,
        "Predicted secreted peptide records",
        "#E6E6E6"
    ),
    (
        len(secretome_unique),
        "Distinct secreted peptide sequences",
        "#E6E6E6"
    ),
    (
        len(candidates),
        "Historical WY candidates",
        "#CDE9DF"
    ),
    (
        len(clusters),
        "WY sequence clusters (98% identity)",
        "#CDE9DF"
    )
]

positions = [0.85, 0.61, 0.37, 0.13]

for i, (value, label, colour) in enumerate(stages):

    y = positions[i]

    box = FancyBboxPatch(
        (0.02, y - 0.085),
        0.96, 0.17,
        boxstyle="round,pad=0.006",
        linewidth=0.6,
        edgecolor="#777777",
        facecolor=colour
    )

    axA.add_patch(box)

    axA.text(
        0.5, y + 0.025,
        f"{value:,}",
        ha="center",
        va="center",
        fontsize=14,
        fontweight="bold"
    )

    axA.text(
        0.5, y - 0.037,
        label,
        ha="center",
        va="center",
        fontsize=8
    )

    if i < len(stages) - 1:

        axA.annotate(
            "",
            xy=(0.5, positions[i + 1] + 0.09),
            xytext=(0.5, y - 0.09),
            arrowprops={
                "arrowstyle": "->",
                "color": "#555555",
                "linewidth": 1
            }
        )

# --------------------------------------------------
# Panel B: sample representation
# --------------------------------------------------

x = np.arange(1, 4)
width = 0.34

sequence_values = [
    sequence_representation[n]
    for n in x
]

cluster_values = [
    cluster_representation[n]
    for n in x
]

bars1 = axB.bar(
    x - width / 2,
    sequence_values,
    width,
    color=purple,
    label="Distinct sequences"
)

bars2 = axB.bar(
    x + width / 2,
    cluster_values,
    width,
    color=green,
    label="Sequence clusters"
)

for bars in [bars1, bars2]:

    for bar in bars:

        value = bar.get_height()

        axB.text(
            bar.get_x() + bar.get_width() / 2,
            value + 0.4,
            f"{int(value)}",
            ha="center",
            fontsize=9
        )

axB.set_xticks(x)
axB.set_ylim(0, 27)

axB.set_xlabel("Number of infected samples")
axB.set_ylabel("Number of sequences or clusters")

axB.set_title(
    "B   Sample representation",
    loc="left"
)

axB.yaxis.set_major_locator(
    MaxNLocator(integer=True)
)

axB.legend(
    loc="upper right",
    frameon=False,
    fontsize=8
)

axB.set_axisbelow(True)

axB.grid(
    axis="y",
    color="#dddddd",
    linewidth=0.5
)

# --------------------------------------------------
# Panel C: historical BLASTP comparisons
# --------------------------------------------------

for status, colour, marker in [
    (0, purple, "o"),
    (1, green, "^")
]:

    group = blast_groups[status]

    axC.scatter(
        [r["coverage"] for r in group],
        [r["identity"] for r in group],
        s=55,
        color=colour,
        marker=marker,
        edgecolor="#444444",
        linewidth=0.5,
        alpha=0.85,
        label=f"Historical inHpa = {status} (n = {len(group)})"
    )

axC.set_xlim(0, 105)
axC.set_ylim(0, 100)

axC.set_xticks(np.arange(0, 101, 20))
axC.set_yticks(np.arange(0, 101, 20))

axC.set_xlabel("BLASTP query coverage (%)")
axC.set_ylabel("Amino acid identity (%)")

axC.set_title(
    r"C   Historical BLASTP comparisons with "
    r"$H.\ arabidopsidis$ proteins",
    loc="left"
)

axC.legend(
    loc="upper left",
    frameon=False
)

axC.set_axisbelow(True)

axC.grid(
    color="#dddddd",
    linewidth=0.5
)

fig.subplots_adjust(
    left=0.11,
    right=0.96,
    top=0.94,
    bottom=0.09
)

# --------------------------------------------------
# 7. Save figure
# --------------------------------------------------

for extension in ["pdf", "svg", "png"]:

    path = out / f"WY_candidates.{extension}"

    fig.savefig(
        path,
        dpi=300,
        bbox_inches="tight"
    )

    print("Output:", path)

plt.close(fig)

print("\nFigure generation completed.")

