
from Bio import SeqIO
from pathlib import Path
from itertools import combinations
import csv

out = Path("retrospective_analysis")

records = list(SeqIO.parse(
    out / "EFRlike_with_reference.aligned.fasta",
    "fasta"
))

original = {
    r.id: str(r.seq).upper()
    for r in SeqIO.parse(
        out / "EFRlike_with_reference.fasta",
        "fasta"
    )
}

seqs = {
    r.id: str(r.seq).upper()
    for r in records
}

assert len(records) == 4
assert len({len(s) for s in seqs.values()}) == 1
assert set(seqs) == set(original)

for uid, seq in seqs.items():
    assert seq.replace("-", "") == original[uid]

ref = seqs["AT5G20480.1"]

# Pairwise identity calculation

def compare(a, b, positions):

    identical = 0
    substitutions = 0
    gaps = 0

    for i in positions:

        x = a[i]
        y = b[i]

        if x == "-" and y == "-":
            continue

        if x == "-" or y == "-":
            gaps += 1
        elif x == y:
            identical += 1
        else:
            substitutions += 1

    overlap = identical + substitutions
    total = overlap + gaps

    return {
        "IdenticalResidues": identical,
        "Substitutions": substitutions,
        "GapPositions": gaps,
        "OverlappingResidues": overlap,
        "IdentityPctExcludingGaps":
            round(100 * identical / overlap, 4)
            if overlap else "",
        "IdentityPctIncludingGaps":
            round(100 * identical / total, 4)
            if total else ""
    }

# Overall pairwise comparisons

overall = []

for x, y in combinations(seqs, 2):

    result = compare(
        seqs[x],
        seqs[y],
        range(len(ref))
    )

    overall.append({
        "Sequence1": x,
        "Sequence2": y,
        **result
    })

# Map alignment columns to reference coordinates

ref_positions = []

position = 0

for residue in ref:

    if residue != "-":
        position += 1
        ref_positions.append(position)
    else:
        ref_positions.append(None)

reference_length = position

assert reference_length == 1031

# Comparisons within successive reference windows

windows = []

for start in range(1, reference_length + 1, 100):

    end = min(start + 99, reference_length)

    positions = [
        i for i, p in enumerate(ref_positions)
        if p is not None and start <= p <= end
    ]

    for x, y in combinations(seqs, 2):

        result = compare(
            seqs[x],
            seqs[y],
            positions
        )

        windows.append({
            "ReferenceStart": start,
            "ReferenceEnd": end,
            "Sequence1": x,
            "Sequence2": y,
            **result
        })

# Write supplementary tables

def write_table(filename, rows):

    path = out / filename

    with path.open("w") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)

    print("Output:", path)

write_table(
    "EFR_protein_pairwise_identity.tsv",
    overall
)

write_table(
    "EFR_protein_window_identity.tsv",
    windows
)

# Print overall pairwise results

print("\nOVERALL PAIRWISE IDENTITIES")

fields = [
    "Sequence1",
    "Sequence2",
    "OverlappingResidues",
    "IdenticalResidues",
    "Substitutions",
    "GapPositions",
    "IdentityPctExcludingGaps",
    "IdentityPctIncludingGaps"
]

print("\t".join(fields))

for row in overall:

    print("\t".join(
        str(row[k]) for k in fields
    ))

# Print window-based identity matrix

pairs = list(combinations(seqs, 2))

print("\nWINDOW-BASED IDENTITIES (%)")
print("Reference coordinates; gaps excluded")

print(
    "Window",
    *[f"{x}/{y}" for x, y in pairs],
    sep="\t"
)

for start in range(1, reference_length + 1, 100):

    rows = [
        r for r in windows
        if r["ReferenceStart"] == start
    ]

    end = rows[0]["ReferenceEnd"]

    values = [
        str(r["IdentityPctExcludingGaps"])
        if r["IdentityPctExcludingGaps"] != ""
        else "-"
        for r in rows
    ]

    print(
        f"{start}-{end}",
        *values,
        sep="\t"
    )

print("\nAnalysis completed.")

