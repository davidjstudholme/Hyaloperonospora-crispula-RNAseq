
import csv
from pathlib import Path
from collections import defaultdict, Counter

outdir = Path("retrospective_analysis")

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]
strategies = ["Primary", "Alternative"]

# Read combined historical NLR-parser predictions

with (outdir / "NLR_predictions_all.tsv").open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

assert len(rows) == 2882

# Collect distinct NB-ARC sequences and their provenance

sets = defaultdict(set)
provenance = defaultdict(list)

for row in rows:

    seq = row["NB-ARC"].strip()

    if seq in ("", "N/A"):
        continue

    sample = row["Sample"]
    strategy = row["Assembly"]

    assert sample in samples
    assert strategy in strategies

    sets[sample, strategy].add(seq)
    provenance[seq].append(row)

# Compare the two assemblies for each sample

print("COMPARISON WITHIN SAMPLES")
print(
    "Sample\tPrimary\tAlternative\tShared\t"
    "Primary_only\tAlternative_only\tUnion\tJaccard"
)

comparison = []

for sample in samples:

    a = sets[sample, "Primary"]
    b = sets[sample, "Alternative"]

    record = [
        sample,
        len(a),
        len(b),
        len(a & b),
        len(a - b),
        len(b - a),
        len(a | b),
        round(len(a & b) / len(a | b), 4)
    ]

    comparison.append(record)

    print(*record, sep="\t")

# Compare pooled sequence collections

primary = set().union(*[
    sets[s, "Primary"] for s in samples
])

alternative = set().union(*[
    sets[s, "Alternative"] for s in samples
])

combined = primary | alternative

print("\nPOOLED ASSEMBLY COMPARISON")
print("Primary:", len(primary))
print("Alternative:", len(alternative))
print("Shared:", len(primary & alternative))
print("Primary only:", len(primary - alternative))
print("Alternative only:", len(alternative - primary))
print("Combined:", len(combined))

# Compare infected and uninfected transcriptomes

infected = set().union(*[
    sets[s, a]
    for s in samples[:3]
    for a in strategies
])

uninfected = set().union(*[
    sets[s, a]
    for s in samples[3:]
    for a in strategies
])

print("\nINFECTION GROUP REPRESENTATION")
print("Infected only:", len(infected - uninfected))
print("Uninfected only:", len(uninfected - infected))
print("Both groups:", len(infected & uninfected))

# Distribution across the six samples

distribution = Counter()

for seq in combined:

    present = {
        row["Sample"]
        for row in provenance[seq]
    }

    distribution[len(present)] += 1

print("\nNUMBER OF SAMPLES REPRESENTED")

for n in range(1, 7):
    print(n, distribution[n], sep="\t")

# Assign retrospective sequence identifiers

sequence_ids = {
    seq: f"NBARC_{i:04d}"
    for i, seq in enumerate(sorted(combined), 1)
}

# Characterise sequence quality without altering sequences

print("\nSEQUENCE CHARACTERISTICS")
print("Minimum length:", min(map(len, combined)))
print("Maximum length:", max(map(len, combined)))

print("Sequences with terminal stop:",
      sum(seq.endswith("*") for seq in combined))

print("Sequences with internal stops:",
      sum("*" in seq.rstrip("*") for seq in combined))

print("Sequences containing X:",
      sum("X" in seq for seq in combined))

# Write exact non-redundant sequences

outfile = outdir / "NBARC_unique.fasta"

with outfile.open("w") as f:

    for seq, uid in sequence_ids.items():
        f.write(f">{uid}\n{seq}\n")

print("\nOutput:", outfile)

# Write sequence-to-transcript provenance

outfile = outdir / "NBARC_sequence_mapping.tsv"

with outfile.open("w") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=["NBARC_ID"] + list(rows[0]),
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()

    for seq, uid in sequence_ids.items():

        for row in provenance[seq]:

            writer.writerow({
                "NBARC_ID": uid,
                **row
            })

print("Output:", outfile)

# Write sequence representation summary

outfile = outdir / "NBARC_unique_summary.tsv"

with outfile.open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "NBARC_ID",
        "LengthExcludingTerminalStop",
        "PredictionRecords",
        "Classes",
        "Completeness",
        *[
            f"{s}_{a}"
            for s in samples
            for a in strategies
        ],
        "NumberOfSamples",
        "GroupRepresentation"
    ])

    for seq, uid in sequence_ids.items():

        records = provenance[seq]

        present = {
            row["Sample"]
            for row in records
        }

        classes = sorted({
            row["class"]
            for row in records
        })

        completeness = sorted({
            row["complete"]
            for row in records
        })

        if present <= set(samples[:3]):
            group = "Infected_only"

        elif present <= set(samples[3:]):
            group = "Uninfected_only"

        else:
            group = "Both_groups"

        writer.writerow([
            uid,
            len(seq.rstrip("*")),
            len(records),
            ";".join(classes),
            ";".join(completeness),
            *[
                int(seq in sets[s, a])
                for s in samples
                for a in strategies
            ],
            len(present),
            group
        ])

print("Output:", outfile)

# Save assembly comparison

outfile = outdir / "NBARC_assembly_comparison.tsv"

with outfile.open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "Sample", "Primary", "Alternative",
        "Shared", "PrimaryOnly", "AlternativeOnly",
        "Union", "Jaccard"
    ])

    writer.writerows(comparison)

print("Output:", outfile)

print("\nNB-ARC sequence comparison completed.")

