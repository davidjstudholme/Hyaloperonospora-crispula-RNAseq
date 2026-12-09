
import csv
import math
import statistics
from pathlib import Path
from collections import Counter
from openpyxl import load_workbook

outdir = Path("retrospective_analysis")

def read_table(filename, key):
    with (outdir / filename).open() as f:
        return {
            row[key]: row
            for row in csv.DictReader(f, delimiter="\t")
        }

def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (ValueError, TypeError):
        return None

def significant(row):
    p = number(row.get("padj"))
    return p is not None and p < 0.01

# Read retrospective results
orf_results = read_table("host_DGE_all.tsv", "orfID")

cluster_results = read_table(
    "cluster_DGE_all.tsv", "clusterID"
)

mapping = read_table("ORF_to_cluster.tsv", "orfID")

annotations = read_table(
    "cluster_annotations.tsv", "clusterID"
)

# Significant features
sig_orfs = {
    x for x, row in orf_results.items()
    if significant(row)
}

sig_clusters = {
    x for x, row in cluster_results.items()
    if significant(row)
}

# Expand significant clusters into constituent ORFs
cluster_sig_orfs = {
    orf
    for orf, row in mapping.items()
    if row["clusterID"] in sig_clusters
}

shared = sig_orfs & cluster_sig_orfs

print("OVERLAP BETWEEN RETROSPECTIVE ANALYSES")
print("Significant individual ORFs:", len(sig_orfs))
print("Significant clusters:", len(sig_clusters))
print("ORFs in significant clusters:", len(cluster_sig_orfs))
print("Shared ORFs:", len(shared))
print("ORF analysis only:", len(sig_orfs - cluster_sig_orfs))
print("Cluster analysis only:", len(cluster_sig_orfs - sig_orfs))
print("Combined ORFs:", len(sig_orfs | cluster_sig_orfs))

# Fate of individually significant ORFs
status = Counter()

for orf in sig_orfs:
    cid = mapping[orf]["clusterID"]

    if cid not in cluster_results:
        if annotations[cid]["ReferenceAssociation"] != "Plant_only":
            status["Excluded by reference association"] += 1
        else:
            status["Excluded by low-count filtering"] += 1

    elif number(cluster_results[cid]["padj"]) is None:
        status["Cluster has no adjusted P-value"] += 1

    elif cid in sig_clusters:
        status["Cluster significant"] += 1

    else:
        status["Cluster not significant"] += 1

print("\nFATE OF SIGNIFICANT INDIVIDUAL ORFs")

for label, n in status.most_common():
    print(label, n, sep="\t")

# Assess the fold-change estimates
pairs = []

for orf in sig_orfs:
    cid = mapping[orf]["clusterID"]

    if cid not in cluster_results:
        continue

    a = number(orf_results[orf]["log2FoldChange"])
    b = number(cluster_results[cid]["log2FoldChange"])

    if a is not None and b is not None:
        pairs.append((orf, cid, a, b))

print("\nFOLD-CHANGE COMPARISON")
print("Comparable ORFs:", len(pairs))

print("Same direction:", sum(
    a * b > 0 for _, _, a, b in pairs
))

print("Opposite direction:", sum(
    a * b < 0 for _, _, a, b in pairs
))

print("Zero fold change:", sum(
    a * b == 0 for _, _, a, b in pairs
))

for threshold in [2, 5, 10]:
    extreme = [
        (orf, cid, a, b)
        for orf, cid, a, b in pairs
        if abs(a) >= threshold
    ]

    print(f"\nIndividual absolute log2FC >= {threshold}")
    print("Comparable ORFs:", len(extreme))

    print("Cluster below same threshold:", sum(
        abs(b) < threshold
        for _, _, a, b in extreme
    ))

    print("Cluster absolute log2FC below 1:", sum(
        abs(b) < 1
        for _, _, a, b in extreme
    ))

# Compare extreme fold changes in all significant features
print("\nEXTREME FOLD CHANGES")

for threshold in [2, 5, 10]:
    a = sum(
        abs(float(orf_results[x]["log2FoldChange"])) >= threshold
        for x in sig_orfs
    )

    b = sum(
        abs(float(cluster_results[x]["log2FoldChange"])) >= threshold
        for x in sig_clusters
    )

    print(
        f"Absolute log2FC >= {threshold}",
        a, b, sep="\t"
    )

# Read historical significant ORFs
wb = load_workbook(
    "downloads-from-sophien/ORF.OTU.DiffExpressSummary.xlsx",
    read_only=True,
    data_only=True
)

rows = wb["ORF.OTU.DiffExpressSummary"].iter_rows(
    values_only=True
)

header = next(rows)

historical = {
    row[0]
    for row in rows
    if row[0] is not None
}

print("\nHISTORICAL COMPARISON")
print("Historical significant ORFs:", len(historical))
print("Also significant individually:",
      len(historical & sig_orfs))

print("Members of significant modern clusters:",
      len(historical & cluster_sig_orfs))

print("Shared by all three sets:",
      len(historical & sig_orfs & cluster_sig_orfs))

print("Recovered by either modern analysis:",
      len(historical & (sig_orfs | cluster_sig_orfs)))

# Save integrated results
outfile = outdir / "ORF_vs_cluster_DGE.tsv"

with outfile.open("w") as f:
    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "orfID",
        "clusterID",
        "NumberOfORFs",
        "ReferenceAssociation",
        "ORF_log2FC",
        "ORF_padj",
        "ORF_significant",
        "Cluster_log2FC",
        "Cluster_padj",
        "Cluster_significant",
        "Historical_significant"
    ])

    for orf, row in sorted(
        mapping.items(),
        key=lambda x: int(x[0].split("_")[-1])
    ):

        cid = row["clusterID"]

        a = orf_results.get(orf, {})
        b = cluster_results.get(cid, {})
        c = annotations[cid]

        writer.writerow([
            orf,
            cid,
            c["NumberOfORFs"],
            c["ReferenceAssociation"],
            a.get("log2FoldChange", ""),
            a.get("padj", ""),
            orf in sig_orfs,
            b.get("log2FoldChange", ""),
            b.get("padj", ""),
            cid in sig_clusters,
            orf in historical
        ])

print("\nOutput:", outfile)

