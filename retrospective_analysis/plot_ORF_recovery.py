
from pathlib import Path
from collections import defaultdict, Counter
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter

out = Path("retrospective_analysis")

annotation_file = Path(
    "01_RNAseq/04_Mapping/againstORFs/"
    "uniORFsummaryQuery.csv"
)

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

infected = set(samples[:3])
uninfected = set(samples[3:])

categories = [
    "Plant_only",
    "Hpa_only",
    "Both_proteomes"
]

category_labels = [
    "Plant only",
    "Oomycete only",
    "Both proteomes"
]

recovery_groups = [
    "Infected_only",
    "Uninfected_only",
    "Both"
]

# Colour conventions

orange = "#D55E00"
blue = "#0072B2"
green = "#009E73"
purple = "#CC79A7"
grey = "#999999"

recovery_colours = [orange, blue, grey]
category_colours = [green, purple, grey]

# --------------------------------------------------
# 1. Load reference proteome associations
# --------------------------------------------------

association = {}

with (out / "ORF_categories.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        uid = row["orfID"]

        assert uid not in association, uid

        association[uid] = row["ReferenceAssociation"]

assert len(association) == 22428

print("Reference association categories:")
print(Counter(association.values()))

assert set(association.values()) == set(categories)

# --------------------------------------------------
# 2. Recover sample provenance
# --------------------------------------------------

provenance = defaultdict(set)
n_annotations = 0

with annotation_file.open(newline="") as f:

    for row in csv.DictReader(f):

        uid = row["orfID"]

        assert uid in association, uid

        for sample in samples:

            at = row[f"{sample}_At"]
            hpa = row[f"{sample}_Hpa"]

            assert at in {"0", "1"}
            assert hpa in {"0", "1"}

            if at == "1" or hpa == "1":
                provenance[uid].add(sample)

        # Also retain provenance from the original
        # annotation record, including Rgene searches.

        sample = row["SampleBlastIdent"][:3].upper()

        assert sample in samples, sample

        provenance[uid].add(sample)

        n_annotations += 1

assert n_annotations == 33885
assert set(provenance) == set(association)

recovery = {
    c: Counter() for c in categories
}

for uid, origins in provenance.items():

    has_infected = bool(origins & infected)
    has_uninfected = bool(origins & uninfected)

    if has_infected and has_uninfected:
        group = "Both"
    elif has_infected:
        group = "Infected_only"
    else:
        group = "Uninfected_only"

    recovery[association[uid]][group] += 1

recovery_matrix = np.array([
    [recovery[c][g] for g in recovery_groups]
    for c in categories
])

print("\nORF RECOVERY FROM ASSEMBLIES")

print("Category", *recovery_groups, "Total", sep="\t")

for c, values in zip(categories, recovery_matrix):

    print(c, *values, sum(values), sep="\t")

# Validate manuscript Table 3

expected_recovery = np.array([
    [3254, 3423, 6025],
    [9142, 312, 13],
    [11, 76, 172]
])

assert np.array_equal(
    recovery_matrix,
    expected_recovery
), recovery_matrix

# --------------------------------------------------
# 3. Summarise expression count data
# --------------------------------------------------

detected = {
    s: Counter() for s in samples
}

assigned = {
    s: Counter() for s in samples
}

seen = set()

with (out / "ORF_counts.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        uid = row["orfID"]

        assert uid not in seen, uid
        assert uid in association, uid

        seen.add(uid)
        category = association[uid]

        for sample in samples:

            count = int(row[sample])

            assert count >= 0

            assigned[sample][category] += count

            if count > 0:
                detected[sample][category] += 1

assert seen == set(association)

detected_matrix = np.array([
    [detected[s][c] for c in categories]
    for s in samples
])

total_counts = np.array([
    sum(assigned[s].values())
    for s in samples
])

hpa_counts = np.array([
    assigned[s]["Hpa_only"]
    for s in samples
])

hpa_percent = 100 * hpa_counts / total_counts

print("\nORF DETECTION AND ASSIGNED COUNTS")

print(
    "Sample",
    *categories,
    "Total_detected",
    "Total_counts",
    "Hpa_counts_pct",
    sep="\t"
)

for i, sample in enumerate(samples):

    print(
        sample,
        *detected_matrix[i],
        sum(detected_matrix[i]),
        total_counts[i],
        f"{hpa_percent[i]:.2f}",
        sep="\t"
    )

# Validate manuscript Table 4

expected_detected = np.array([
    [8218, 7566, 191],
    [8634, 7998, 197],
    [8535, 7598, 197],
    [8679, 553, 200],
    [8087, 1048, 195],
    [8396, 857, 195]
])

expected_percent = [
    34.45, 70.30, 45.24,
    1.63, 1.65, 1.52
]

assert np.array_equal(
    detected_matrix,
    expected_detected
), detected_matrix

assert np.allclose(
    np.round(hpa_percent, 2),
    expected_percent
), hpa_percent

print("\nManuscript Tables 3 and 4 validated.")

# --------------------------------------------------
# 4. Write plotted values as supplementary tables
# --------------------------------------------------

with (out / "ORF_recovery_summary.tsv").open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "ReferenceAssociation",
        *recovery_groups,
        "Total"
    ])

    for c, values in zip(categories, recovery_matrix):

        writer.writerow([
            c, *values, sum(values)
        ])

with (out / "ORF_detection_summary.tsv").open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "Sample",
        "InfectionStatus",
        *[c + "_detected" for c in categories],
        "Total_detected",
        *[c + "_counts" for c in categories],
        "Total_assigned_counts",
        "Hpa_only_counts_pct"
    ])

    for i, sample in enumerate(samples):

        writer.writerow([
            sample,
            "Infected" if sample in infected
            else "Uninfected",
            *detected_matrix[i],
            sum(detected_matrix[i]),
            *[assigned[sample][c] for c in categories],
            total_counts[i],
            f"{hpa_percent[i]:.6f}"
        ])

# --------------------------------------------------
# 5. Graphical settings
# --------------------------------------------------

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "legend.fontsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "axes.facecolor": "white"
})

fig = plt.figure(figsize=(9, 8))

gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1, 1.4],
    hspace=0.65,
    wspace=0.42
)

axA = fig.add_subplot(gs[0, :])
axB = fig.add_subplot(gs[1, 0])
axC = fig.add_subplot(gs[1, 1])

# --------------------------------------------------
# Panel A: ORF recovery
# --------------------------------------------------

y = np.arange(len(categories))
left = np.zeros(len(categories))

for j, (label, colour) in enumerate(zip(
    ["Infected only", "Uninfected only", "Both"],
    recovery_colours
)):

    values = recovery_matrix[:, j]

    axA.barh(
        y, values,
        left=left,
        color=colour,
        height=0.62,
        label=label
    )

    left += values

for i, total in enumerate(left):

    axA.text(
        total + 140, i,
        f"{int(total):,}",
        va="center",
        fontsize=9
    )

axA.set_yticks(y, category_labels)
axA.invert_yaxis()
axA.set_xlim(0, 14500)

axA.xaxis.set_major_formatter(
    StrMethodFormatter("{x:,.0f}")
)

axA.set_xlabel("Number of distinct ORFs")

axA.set_title(
    "A   Recovery from transcriptome assemblies",
    loc="left"
)

axA.legend(
    loc="upper center",
    bbox_to_anchor=(0.5, -0.28),
    ncol=3,
    frameon=False
)

# --------------------------------------------------
# Panel B: detected ORFs
# --------------------------------------------------

x = np.arange(len(samples))
bottom = np.zeros(len(samples))

for j, (label, colour) in enumerate(zip(
    category_labels,
    category_colours
)):

    values = detected_matrix[:, j]

    axB.bar(
        x, values,
        bottom=bottom,
        color=colour,
        width=0.72,
        label=label
    )

    bottom += values

axB.set_xticks(x, samples)
axB.set_ylim(0, 19000)
axB.set_yticks([0, 5000, 10000, 15000])

axB.yaxis.set_major_formatter(
    StrMethodFormatter("{x:,.0f}")
)

axB.set_ylabel("Number of detected ORFs")

axB.set_title(
    "B   ORFs detected by read mapping",
    loc="left"
)

axB.legend(
    loc="upper center",
    bbox_to_anchor=(0.5, -0.13),
    frameon=False,
    ncol=1
)

# --------------------------------------------------
# Panel C: Hpa-associated expression counts
# --------------------------------------------------

sample_colours = [
    orange if s in infected else blue
    for s in samples
]

axC.bar(
    x,
    hpa_percent,
    color=sample_colours,
    width=0.72
)

for i, value in enumerate(hpa_percent):

    axC.text(
        i, value + 2,
        f"{value:.1f}",
        ha="center",
        fontsize=9
    )

axC.set_xticks(x, samples)
axC.set_ylim(0, 100)

axC.set_ylabel("Proportion of assigned counts (%)")

axC.set_title(
    "C   Counts associated with Hpa only",
    loc="left"
)

# Shared formatting for sample labels

for ax in [axB, axC]:

    for label, colour in zip(
        ax.get_xticklabels(),
        sample_colours
    ):

        label.set_color(colour)
        label.set_fontweight("bold")

    ax.set_axisbelow(True)

    ax.grid(
        axis="y",
        color="#dddddd",
        linewidth=0.5
    )

fig.subplots_adjust(
    left=0.17,
    right=0.97,
    top=0.94,
    bottom=0.17
)

# --------------------------------------------------
# 6. Save publication figure
# --------------------------------------------------

for extension in ["pdf", "svg", "png"]:

    path = out / f"ORF_recovery.{extension}"

    fig.savefig(
        path,
        dpi=300,
        bbox_inches="tight"
    )

    print("Output:", path)

plt.close(fig)

print("\nFigure generation completed.")

