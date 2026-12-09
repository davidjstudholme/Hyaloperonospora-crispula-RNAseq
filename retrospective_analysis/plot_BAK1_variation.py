
from pathlib import Path
from Bio import SeqIO
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

out = Path("retrospective_analysis")

def read_tsv(name):
    with (out / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

# Read validated protein alignment

aligned = {
    int(r.id.split("_")[-1]): str(r.seq)
    for r in SeqIO.parse(
        out / "BAK1_protein_variants.aligned.fasta",
        "fasta"
    )
}

haps = sorted(aligned)
length = len(aligned[1])

assert haps == list(range(1, 7))
assert len({len(s) for s in aligned.values()}) == 1

# Read sample representation

summary = {
    int(r["ProteinHaplotype"]): r
    for r in read_tsv("BAK1_protein_variants.tsv")
}

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

counts = np.array([
    [int(summary[h][s]) for s in samples]
    for h in haps
])

# Read pairwise identities

identity = np.eye(6) * 100

for row in read_tsv("BAK1_protein_pairwise_identity.tsv"):
    i = int(row["Haplotype1"]) - 1
    j = int(row["Haplotype2"]) - 1
    identity[i, j] = identity[j, i] = float(
        row["IdentityPct"]
    )

# Plotting settings

plt.rcParams.update({
    "font.size": 10,
    "font.family": "sans-serif",
    "axes.titlesize": 11,
    "svg.fonttype": "none",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

fig = plt.figure(figsize=(8.2, 7.0), layout="constrained")
gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1, 1.25]
)

ax1 = fig.add_subplot(gs[0, :])
ax2 = fig.add_subplot(gs[1, 0])
ax3 = fig.add_subplot(gs[1, 1])

# Panel A: spatial distribution of variation

ref = aligned[1]

for h in haps:

    ax1.hlines(
        h, 1, length,
        color="#dddddd", linewidth=8
    )

    substitutions = []
    indels = []

    for i, (a, b) in enumerate(
        zip(ref, aligned[h]), 1
    ):

        if a == b:
            continue

        if "-" in (a, b):
            indels.append(i)
        else:
            substitutions.append(i)

    ax1.vlines(
        substitutions,
        h - 0.24, h + 0.24,
        color="#336699",
        linewidth=0.85
    )

    ax1.vlines(
        indels,
        h - 0.24, h + 0.24,
        color="#CC6677",
        linewidth=1.2
    )

ax1.set_xlim(0, length + 1)
ax1.set_ylim(6.7, 0.3)
ax1.set_yticks(haps)
ax1.set_yticklabels([f"H{h}" for h in haps])
ax1.set_xlabel("Protein alignment position")
ax1.set_ylabel("Protein variant")

ax1.set_title(
    "A   Amino acid variation relative to H1",
    loc="left", fontweight="bold"
)

ax1.legend(
    handles=[
        Patch(color="#336699", label="Substitution"),
        Patch(color="#CC6677", label="Indel")
    ],
    loc="upper center",
    bbox_to_anchor=(0.5, -0.23),
    ncol=2, frameon=False
)

# Panel B: pairwise identities

im = ax2.imshow(
    identity,
    cmap="Blues",
    vmin=80,
    vmax=100
)

for i in range(6):
    for j in range(6):
        ax2.text(
            j, i, f"{identity[i,j]:.1f}",
            ha="center", va="center",
            color="white" if identity[i,j] > 94 else "black",
            fontsize=8
        )

ax2.set_xticks(range(6))
ax2.set_yticks(range(6))
ax2.set_xticklabels([f"H{h}" for h in haps])
ax2.set_yticklabels([f"H{h}" for h in haps])

ax2.set_title(
    "B   Pairwise protein identity",
    loc="left", fontweight="bold"
)

cb = fig.colorbar(
    im, ax=ax2,
    orientation="horizontal",
    shrink=0.85,
    pad=0.07
)
cb.set_label("Amino acid identity (%)")
cb.set_ticks([80, 85, 90, 95, 100])

# Panel C: sample representation

cmap = ListedColormap([
    "#f3f3f3", "#99bbdd", "#336699"
])

ax3.imshow(
    counts,
    cmap=cmap,
    vmin=0,
    vmax=2
)

for i in range(6):
    for j in range(6):
        ax3.text(
            j, i, str(counts[i,j]),
            ha="center", va="center",
            color="white" if counts[i,j] == 2 else "black",
            fontsize=9
        )

ax3.set_xticks(range(6))
ax3.set_yticks(range(6))
ax3.set_xticklabels(samples, rotation=45, ha="right")

for i, label in enumerate(ax3.get_xticklabels()):
    label.set_color("#D55E00" if i < 3 else "#0072B2")
    label.set_fontweight("bold")

ax3.set_yticklabels([f"H{h}" for h in haps])

ax3.set_title(
    "C   Transcript recovery",
    loc="left", fontweight="bold"
)

ax3.set_xlabel("RNA-seq sample")
ax3.set_ylabel("Protein variant")

for ax in (ax2, ax3):
    for spine in ax.spines.values():
        spine.set_visible(False)

# Save vector and raster versions

for extension in ["pdf", "svg", "png"]:
    filename = out / f"BAK1_protein_variation.{extension}"
    fig.savefig(filename, dpi=300, bbox_inches="tight")
    print("Output:", filename)

plt.close(fig)

