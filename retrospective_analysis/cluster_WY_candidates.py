
import csv
from pathlib import Path
from collections import defaultdict, Counter

outdir = Path("retrospective_analysis")

# Read integrated candidate annotations

with (outdir / "WY_candidates_integrated.tsv").open() as f:
    annotations = {
        row["UniquePeptideID"]: row
        for row in csv.DictReader(f, delimiter="\t")
    }

ids = sorted(
    annotations,
    key=lambda x: int(x.split("_")[-1])
)

assert len(ids) == 37

# Read all-against-all BLASTP results

alignments = []
self_hits = set()

with (outdir / "WY_all_vs_all.blastp.tsv").open() as f:

    for line in f:

        fields = line.rstrip("\n").split("\t")

        assert len(fields) == 12

        q, s = fields[:2]

        assert q in annotations
        assert s in annotations

        if q == s:
            self_hits.add(q)
            continue

        qlen, slen = map(int, fields[2:4])
        identity = float(fields[4])

        qstart, qend, sstart, send = map(
            int, fields[6:10]
        )

        qcov = 100 * (abs(qend - qstart) + 1) / qlen
        scov = 100 * (abs(send - sstart) + 1) / slen

        alignments.append({
            "query": q,
            "subject": s,
            "identity": identity,
            "qcov": qcov,
            "scov": scov,
            "evalue": float(fields[10]),
            "bitscore": float(fields[11])
        })

assert self_hits == set(ids)

print("Candidate sequences:", len(ids))
print("Non-self alignments:", len(alignments))

# Connected-component clustering

def cluster_sequences(min_identity, min_coverage=90):

    graph = defaultdict(set)

    for hit in alignments:

        if (
            hit["identity"] >= min_identity
            and hit["qcov"] >= min_coverage
            and hit["scov"] >= min_coverage
        ):

            q = hit["query"]
            s = hit["subject"]

            graph[q].add(s)
            graph[s].add(q)

    visited = set()
    clusters = []

    for uid in ids:

        if uid in visited:
            continue

        stack = [uid]
        component = set()

        while stack:

            node = stack.pop()

            if node in visited:
                continue

            visited.add(node)
            component.add(node)

            stack.extend(graph[node] - visited)

        clusters.append(
            sorted(
                component,
                key=lambda x: int(x.split("_")[-1])
            )
        )

    assert sum(map(len, clusters)) == len(ids)

    return clusters


# Compare clustering thresholds

thresholds = [99, 98, 95, 90, 70]
results = {}

print("\nCLUSTERING SUMMARY")
print(
    "Identity\tClusters\tSingletons\t"
    "Multi_member_clusters\tLargest_cluster"
)

for threshold in thresholds:

    clusters = cluster_sequences(threshold)

    results[threshold] = clusters

    print(
        threshold,
        len(clusters),
        sum(len(c) == 1 for c in clusters),
        sum(len(c) > 1 for c in clusters),
        max(map(len, clusters)),
        sep="\t"
    )


# Examine clusters at 98% identity

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

print("\nCLUSTERS AT 98% IDENTITY")
print("Minimum alignment coverage: 90% of both sequences")

for i, members in enumerate(results[98], 1):

    accessions = sorted({
        annotations[uid]["HistoricalBLASTAccession"]
        for uid in members
    })

    present = [
        s for s in samples
        if any(
            annotations[uid][s + "_present"] == "1"
            for uid in members
        )
    ]

    classification = sorted({
        annotations[uid]["HistoricalInHpa"]
        for uid in members
    })

    print(
        f"WYcluster_{i}",
        len(members),
        ";".join(members),
        ";".join(accessions),
        ";".join(present),
        ";".join(classification),
        sep="\t"
    )


# Save cluster memberships at all thresholds

outfile = outdir / "WY_sequence_clusters.tsv"

with outfile.open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "IdentityThreshold",
        "MinimumBidirectionalCoverage",
        "ClusterID",
        "UniquePeptideID",
        "ClusterSize"
    ])

    for threshold in thresholds:

        for i, members in enumerate(
            results[threshold], 1
        ):

            for uid in members:

                writer.writerow([
                    threshold,
                    90,
                    f"WY{threshold}_cluster_{i}",
                    uid,
                    len(members)
                ])


# Compare recovery of 98%-identity clusters

distribution = Counter()
classification_counts = Counter()

for members in results[98]:

    present = {
        s for s in samples
        if any(
            annotations[uid][s + "_present"] == "1"
            for uid in members
        )
    }

    distribution[len(present)] += 1

    flags = {
        annotations[uid]["HistoricalInHpa"]
        for uid in members
    }

    classification_counts[
        ";".join(sorted(flags))
    ] += 1

print("\nSAMPLE REPRESENTATION AT 98% IDENTITY")

for n in range(1, 7):
    print(n, distribution[n], sep="\t")

print("\nHISTORICAL CLASSIFICATION OF CLUSTERS")

for label, n in sorted(classification_counts.items()):
    print(label, n, sep="\t")

print("\nOutput:", outfile)

