
import csv
from pathlib import Path
from collections import defaultdict, Counter

outdir = Path("retrospective_analysis")

cluster_file = (
    outdir / "ORFs_98id_100cov_cluster.reconstructed.tsv"
)

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

# Read ORF counts

with (outdir / "ORF_counts.tsv").open() as f:
    counts = {
        row["orfID"]: {
            s: int(row[s]) for s in samples
        }
        for row in csv.DictReader(f, delimiter="\t")
    }

# Read ORF reference associations

with (outdir / "ORF_categories.tsv").open() as f:
    categories = {
        row["orfID"]: row["ReferenceAssociation"]
        for row in csv.DictReader(f, delimiter="\t")
    }

assert set(counts) == set(categories)

# Read cluster membership

clusters = defaultdict(list)
orf_to_cluster = {}

with cluster_file.open() as f:
    for line in f:
        representative, member = line.rstrip("\n").split("\t")

        if member in orf_to_cluster:
            raise ValueError(f"Duplicate cluster member: {member}")

        clusters[representative].append(member)
        orf_to_cluster[member] = representative

assert set(orf_to_cluster) == set(counts)

for representative, members in clusters.items():
    assert representative in members

print("CLUSTER VALIDATION")
print("Input ORFs:", len(counts))
print("Assigned ORFs:", len(orf_to_cluster))
print("Clusters:", len(clusters))
print("All ORFs assigned exactly once: YES")

# Cluster size distribution

sizes = Counter(len(members) for members in clusters.values())

print("\nCLUSTER SIZE DISTRIBUTION")
print("Size\tNumber_of_clusters")

for size, number in sorted(sizes.items()):
    print(size, number, sep="\t")

print("\nSingleton clusters:", sizes[1])
print("Multi-ORF clusters:", len(clusters) - sizes[1])

print("ORFs in multi-ORF clusters:",
      len(counts) - sizes[1])

print("Largest cluster:", max(sizes))

# Classify clusters conservatively

cluster_categories = {}
cluster_composition = Counter()

for representative, members in clusters.items():

    member_categories = {
        categories[orf] for orf in members
    }

    composition = "+".join(sorted(member_categories))
    cluster_composition[composition] += 1

    if member_categories == {"Plant_only"}:
        category = "Plant_only"
    elif member_categories == {"Hpa_only"}:
        category = "Hpa_only"
    elif member_categories == {"Both_proteomes"}:
        category = "Both_proteomes"
    else:
        category = "Mixed"

    cluster_categories[representative] = category

print("\nDETAILED CLUSTER COMPOSITION")

for label, number in sorted(cluster_composition.items()):
    print(label, number, sep="\t")

print("\nCLUSTER REFERENCE ASSOCIATIONS")

for label, number in Counter(
    cluster_categories.values()
).most_common():
    print(label, number, sep="\t")

# Aggregate counts across cluster members

cluster_counts = {}

for representative, members in clusters.items():
    cluster_counts[representative] = {
        s: sum(counts[orf][s] for orf in members)
        for s in samples
    }

# Verify conservation of counts

print("\nCOUNT CONSERVATION")
print("Sample\tOriginal\tAggregated")

for sample in samples:
    original = sum(
        values[sample] for values in counts.values()
    )

    aggregated = sum(
        values[sample] for values in cluster_counts.values()
    )

    assert original == aggregated

    print(sample, original, aggregated, sep="\t")

# Examine the psbA cluster

print("\nPSBA CLUSTER")

representative = orf_to_cluster["ORF_11152"]

print("Representative:", representative)
print("Members:", ", ".join(clusters[representative]))
print("Category:", cluster_categories[representative])
print("Counts:", cluster_counts[representative])

# Examine largest clusters

print("\nTEN LARGEST CLUSTERS")

for representative, members in sorted(
    clusters.items(),
    key=lambda x: len(x[1]),
    reverse=True
)[:10]:
    print(
        representative,
        len(members),
        cluster_categories[representative],
        sep="\t"
    )

# Write cluster count matrix

with (outdir / "cluster_counts.tsv").open("w") as f:
    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow(["clusterID"] + samples)

    for representative, values in cluster_counts.items():
        writer.writerow(
            [representative] +
            [values[s] for s in samples]
        )

# Write cluster annotations

with (outdir / "cluster_annotations.tsv").open("w") as f:
    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "clusterID",
        "ReferenceAssociation",
        "NumberOfORFs",
        "Members"
    ])

    for representative, members in clusters.items():
        writer.writerow([
            representative,
            cluster_categories[representative],
            len(members),
            ";".join(members)
        ])

# Write explicit ORF-to-cluster mapping

with (outdir / "ORF_to_cluster.tsv").open("w") as f:
    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow(["orfID", "clusterID"])

    for orf, representative in orf_to_cluster.items():
        writer.writerow([orf, representative])

print("\nOUTPUT FILES")
print(outdir / "cluster_counts.tsv")
print(outdir / "cluster_annotations.tsv")
print(outdir / "ORF_to_cluster.tsv")

