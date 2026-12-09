
from pathlib import Path
from collections import Counter, defaultdict
import csv
import numpy as np
import matplotlib.pyplot as plt

out = Path("retrospective_analysis")

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]
assemblies = ["Primary", "Alternative"]

orange = "#D55E00"
blue = "#0072B2"
purple = "#CC79A7"
green = "#009E73"
grey = "#999999"

# --------------------------------------------------
# 1. Load NLR prediction summaries
# --------------------------------------------------

summary = {}

with (out / "NLR_prediction_summary.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        sample = row["Sample"]
        assembly = row["Assembly"]

        key = (sample, assembly)

        assert sample in samples
        assert assembly in assemblies
        assert key not in summary

        summary[key] = {
            "predictions": int(row["PredictionRecords"]),
            "complete": int(row["Complete"]),
            "partial": int(row["Partial"]),
            "transcripts": int(row["AssemblyTranscripts"]),
            "complete_tnl": int(row["CompleteTNL"]),
            "complete_cnl": int(row["CompleteCNL"])
        }

        r = summary[key]

        assert (
            r["complete"] + r["partial"]
            == r["predictions"]
        )

        assert (
            r["complete_tnl"] + r["complete_cnl"]
            == r["complete"]
        )

assert set(summary) == {
    (s, a)
    for s in samples
    for a in assemblies
}

prediction_matrix = np.array([
    [
        summary[s, a]["predictions"]
        for a in assemblies
    ]
    for s in samples
])

complete_matrix = np.array([
    [
        summary[s, a]["complete"]
        for a in assemblies
    ]
    for s in samples
])

print("NLR PREDICTION RECORDS")

print(
    "Sample",
    "Primary",
    "Alternative",
    "Primary_complete",
    "Alternative_complete",
    sep="\t"
)

for i, sample in enumerate(samples):

    print(
        sample,
        *prediction_matrix[i],
        *complete_matrix[i],
        sep="\t"
    )

assert np.array_equal(
    prediction_matrix,
    [
        [327, 183],
        [278, 140],
        [300, 165],
        [361, 192],
        [319, 147],
        [308, 162]
    ]
)

assert np.array_equal(
    complete_matrix,
    [
        [18, 25],
        [12, 11],
        [22, 25],
        [56, 49],
        [27, 27],
        [54, 34]
    ]
)

# --------------------------------------------------
# 2. Independently validate prediction counts
# --------------------------------------------------

all_predictions = Counter()
complete_predictions = Counter()

with (out / "NLR_predictions_all.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        key = (row["Sample"], row["Assembly"])

        assert key in summary

        all_predictions[key] += 1

        if row["complete"] == "complete":

            complete_predictions[key] += 1

for key in summary:

    assert (
        all_predictions[key]
        == summary[key]["predictions"]
    )

    assert (
        complete_predictions[key]
        == summary[key]["complete"]
    )

print("\nPREDICTION TOTALS")

for assembly in assemblies:

    n = sum(
        summary[s, assembly]["predictions"]
        for s in samples
    )

    c = sum(
        summary[s, assembly]["complete"]
        for s in samples
    )

    print(
        assembly,
        "total =", n,
        "complete =", c,
        f"({100*c/n:.2f}%)"
    )

# --------------------------------------------------
# 3. Reconstruct NB-ARC sequence sets
# --------------------------------------------------

subsets = [
    "All_sequences",
    "No_internal_stops",
    "Complete_no_internal_stops"
]

sequence_sets = {
    subset: {
        assembly: set()
        for assembly in assemblies
    }
    for subset in subsets
}

sample_sets = defaultdict(set)

id_to_sequence = {}
sequence_to_id = {}

with (out / "NBARC_sequence_mapping.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        uid = row["NBARC_ID"]
        sample = row["Sample"]
        assembly = row["Assembly"]
        seq = row["NB-ARC"]

        assert sample in samples
        assert assembly in assemblies
        assert seq and seq != "N/A"

        # Preserve exact historical sequence strings,
        # including terminal stop symbols.

        if uid in id_to_sequence:

            assert id_to_sequence[uid] == seq

        else:

            id_to_sequence[uid] = seq

        if seq in sequence_to_id:

            assert sequence_to_id[seq] == uid

        else:

            sequence_to_id[seq] = uid

        sequence_sets[
            "All_sequences"
        ][assembly].add(uid)

        sample_sets[sample, assembly].add(uid)

        # A terminal stop is permitted.
        # Stops elsewhere are treated as internal.

        internal_stop = "*" in seq.removesuffix("*")

        if not internal_stop:

            sequence_sets[
                "No_internal_stops"
            ][assembly].add(uid)

            if row["complete"] == "complete":

                sequence_sets[
                    "Complete_no_internal_stops"
                ][assembly].add(uid)

assert len(id_to_sequence) == 149
assert len(sequence_to_id) == 149

# --------------------------------------------------
# 4. Summarise sequence overlap
# --------------------------------------------------

overlap_rows = []

for subset in subsets:

    primary = sequence_sets[subset]["Primary"]
    alternative = sequence_sets[subset]["Alternative"]

    shared = primary & alternative
    primary_only = primary - alternative
    alternative_only = alternative - primary
    union = primary | alternative

    overlap_rows.append([
        subset,
        len(primary),
        len(alternative),
        len(primary_only),
        len(shared),
        len(alternative_only),
        len(union)
    ])

print("\nNB-ARC SEQUENCE OVERLAP")

print(
    "Subset",
    "Primary",
    "Alternative",
    "Primary_only",
    "Shared",
    "Alternative_only",
    "Union",
    sep="\t"
)

for row in overlap_rows:

    print(*row, sep="\t")

overlap_matrix = np.array([
    row[3:6] for row in overlap_rows
])

assert np.array_equal(
    overlap_matrix,
    [
        [63, 42, 44],
        [47, 34, 35],
        [4, 16, 13]
    ]
), overlap_matrix

# Validate the original per-sample comparisons

validated_samples = set()

with (out / "NBARC_assembly_comparison.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        sample = row["Sample"]

        # Pooled comparison is validated above.

        if sample not in samples:

            continue

        primary = sample_sets[sample, "Primary"]
        alternative = sample_sets[sample, "Alternative"]

        assert len(primary) == int(row["Primary"])
        assert len(alternative) == int(row["Alternative"])

        assert (
            len(primary & alternative)
            == int(row["Shared"])
        )

        assert (
            len(primary - alternative)
            == int(row["PrimaryOnly"])
        )

        assert (
            len(alternative - primary)
            == int(row["AlternativeOnly"])
        )

        assert (
            len(primary | alternative)
            == int(row["Union"])
        )

        validated_samples.add(sample)

assert validated_samples == set(samples)

print("\nAll six per-sample comparisons validated.")

# --------------------------------------------------
# 5. Write plotted source data
# --------------------------------------------------

with (out / "NLR_figure_prediction_summary.tsv").open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "Sample",
        "Assembly",
        "PredictionRecords",
        "CompletePredictionRecords"
    ])

    for sample in samples:

        for assembly in assemblies:

            r = summary[sample, assembly]

            writer.writerow([
                sample,
                assembly,
                r["predictions"],
                r["complete"]
            ])

with (out / "NBARC_filtered_overlap_summary.tsv").open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "SequenceSubset",
        "Primary",
        "Alternative",
        "PrimaryOnly",
        "Shared",
        "AlternativeOnly",
        "Union"
    ])

    writer.writerows(overlap_rows)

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
    height_ratios=[1.1, 1],
    hspace=0.60,
    wspace=0.35
)

axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, :])

# --------------------------------------------------
# Panels A and B: prediction records
# --------------------------------------------------

x = np.arange(len(samples))
width = 0.36

for ax, matrix, title, ylabel, ylim, ticks in [

    (
        axA,
        prediction_matrix,
        "A   All NLR predictions",
        "Prediction records",
        420,
        [0, 100, 200, 300, 400]
    ),

    (
        axB,
        complete_matrix,
        "B   Complete NLR predictions",
        "Complete prediction records",
        65,
        [0, 15, 30, 45, 60]
    )

]:

    for j, (assembly, colour) in enumerate(
        zip(assemblies, [purple, green])
    ):

        ax.bar(
            x + (j - 0.5) * width,
            matrix[:, j],
            width,
            color=colour,
            label=assembly
        )

    ax.set_xticks(x, samples)

    for i, label in enumerate(ax.get_xticklabels()):

        label.set_color(
            orange if i < 3 else blue
        )

        label.set_fontweight("bold")

    ax.set_ylim(0, ylim)
    ax.set_yticks(ticks)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left")

    ax.set_axisbelow(True)

    ax.grid(
        axis="y",
        color="#dddddd",
        linewidth=0.5
    )

axA.legend(
    loc="upper right",
    frameon=False,
    fontsize=8
)

# --------------------------------------------------
# Panel C: NB-ARC sequence overlap
# --------------------------------------------------

subset_labels = [
    "All distinct sequences",
    "No internal stop codons",
    "Complete predictions,\nno internal stop codons"
]

y = np.arange(len(subsets))
left = np.zeros(len(subsets))

for j, (label, colour) in enumerate(zip(
    ["Primary only", "Shared", "Alternative only"],
    [purple, grey, green]
)):

    values = overlap_matrix[:, j]

    axC.barh(
        y,
        values,
        left=left,
        color=colour,
        height=0.60,
        label=label
    )

    for i, value in enumerate(values):

        axC.text(
            left[i] + value / 2,
            i,
            str(value),
            ha="center",
            va="center",
            color="white",
            fontweight="bold",
            fontsize=8 if value < 8 else 10
        )

    left += values

for i, total in enumerate(left):

    axC.text(
        total + 2,
        i,
        f"{int(total)}",
        va="center",
        fontweight="bold"
    )

axC.set_yticks(y, subset_labels)
axC.invert_yaxis()
axC.set_xlim(0, 165)

axC.set_xticks([0, 25, 50, 75, 100, 125, 150])

axC.set_xlabel(
    "Number of distinct NB-ARC sequences"
)

axC.set_title(
    "C   Complementary recovery of NB-ARC sequences",
    loc="left"
)

axC.legend(
    loc="upper center",
    bbox_to_anchor=(0.5, -0.24),
    ncol=3,
    frameon=False
)

fig.subplots_adjust(
    left=0.23,
    right=0.97,
    top=0.94,
    bottom=0.19
)

# --------------------------------------------------
# 7. Save figure
# --------------------------------------------------

for extension in ["pdf", "svg", "png"]:

    path = out / f"NLR_comparison.{extension}"

    fig.savefig(
        path,
        dpi=300,
        bbox_inches="tight"
    )

    print("Output:", path)

plt.close(fig)

print("\nFigure generation completed.")

