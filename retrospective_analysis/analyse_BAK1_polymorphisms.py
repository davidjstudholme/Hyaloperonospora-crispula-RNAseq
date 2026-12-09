
from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path
from itertools import combinations
from collections import Counter
import csv

out = Path("retrospective_analysis")

alignment_path = Path(
    "Hpc_AVR_R/BAK1/01_PAML/ResedaOnly/"
    "BAK1.Resedahaplotypes.aaAlign.nuc.fasta"
)

# Read curated protein sequences

proteins = {
    r.id.split("_")[-1]: str(r.seq)
    for r in SeqIO.parse(
        out / "BAK1_protein_variants.fasta", "fasta"
    )
}

# Read nucleotide-to-protein variant mapping

with (out / "BAK1_nucleotide_variants.tsv").open() as f:
    mapping = {
        r["NucleotideVariant"]: r["ProteinHaplotype"]
        for r in csv.DictReader(f, delimiter="\t")
    }

# Translate the historical codon alignment

aligned = {}

for record in SeqIO.parse(alignment_path, "fasta"):

    nt = str(record.seq).upper()
    haplotype = mapping[record.id]

    assert len(nt) % 3 == 0

    aa = []

    for i in range(0, len(nt), 3):

        codon = nt[i:i+3]

        if codon == "---":
            aa.append("-")
        else:
            assert "-" not in codon, (record.id, i)
            aa.append(str(Seq(codon).translate()))

    aa = "".join(aa)

    assert aa.replace("-", "").rstrip("*") == \
        proteins[haplotype], record.id

    # Mask terminal stop symbols, retaining coordinates

    aa = aa.replace("*", "-")

    if haplotype in aligned:
        assert aa == aligned[haplotype], (
            "Different gap placement", record.id
        )

    aligned[haplotype] = aa

assert len(aligned) == 6

# Remove columns containing gaps in all six sequences

keep = [
    i for i in range(len(aligned["1"]))
    if any(s[i] != "-" for s in aligned.values())
]

aligned = {
    h: "".join(s[i] for i in keep)
    for h, s in aligned.items()
}

haplotypes = sorted(aligned, key=int)
length = len(aligned["1"])

# Write validated protein alignment

with (out / "BAK1_protein_variants.aligned.fasta").open("w") as f:
    for h in haplotypes:
        f.write(f">BAK1_protein_haplotype_{h}\n")
        seq = aligned[h]

        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")

# Identify variable alignment positions

variable = []
reference_position = 0

for i in range(length):

    residues = [aligned[h][i] for h in haplotypes]

    if residues[0] != "-":
        reference_position += 1

    if len(set(residues)) == 1:
        continue

    row = {
        "AlignmentPosition": i + 1,
        "Haplotype1Position":
            reference_position if residues[0] != "-" else "",
        "VariantType":
            "Indel" if "-" in residues else "Substitution",
        "NumberOfStates": len(set(residues))
    }

    for h, aa in zip(haplotypes, residues):
        row[f"Haplotype_{h}"] = aa

    variable.append(row)

with (out / "BAK1_amino_acid_polymorphisms.tsv").open("w") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=list(variable[0]),
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()
    writer.writerows(variable)

# Calculate pairwise sequence identities

pairwise = []

for h1, h2 in combinations(haplotypes, 2):

    positions = [
        (a, b)
        for a, b in zip(aligned[h1], aligned[h2])
        if not (a == "-" and b == "-")
    ]

    matches = sum(a == b for a, b in positions)

    substitutions = sum(
        a != b and a != "-" and b != "-"
        for a, b in positions
    )

    indels = sum(
        a == "-" or b == "-"
        for a, b in positions
    )

    pairwise.append({
        "Haplotype1": h1,
        "Haplotype2": h2,
        "ComparedPositions": len(positions),
        "IdenticalResidues": matches,
        "Substitutions": substitutions,
        "IndelPositions": indels,
        "IdentityPct":
            round(100 * matches / len(positions), 4)
    })

with (out / "BAK1_protein_pairwise_identity.tsv").open("w") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=list(pairwise[0]),
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()
    writer.writerows(pairwise)

# Summarise results

print("ALIGNMENT SUMMARY")
print("Protein haplotypes:", len(aligned))
print("Alignment length:", length)
print("Invariant positions:", length - len(variable))
print("Variable positions:", len(variable))
print("Variant types:",
      dict(Counter(r["VariantType"] for r in variable)))

print("\nPAIRWISE COMPARISONS")

print("Hap1\tHap2\tSubstitutions\tIndelPositions\tIdentityPct")

for row in pairwise:
    print(
        row["Haplotype1"],
        row["Haplotype2"],
        row["Substitutions"],
        row["IndelPositions"],
        row["IdentityPct"],
        sep="\t"
    )

print("\nDIFFERENCES RELATIVE TO HAPLOTYPE 1")

for h in haplotypes[1:]:

    positions = [
        i + 1
        for i in range(length)
        if aligned[h][i] != aligned["1"][i]
    ]

    print(
        "Haplotype", h,
        "Differences:", len(positions),
        "Alignment positions:",
        ",".join(map(str, positions)),
        sep="\t"
    )

# Summarise spatial distribution in 50-aa windows

print("\nWINDOWED POLYMORPHISM SUMMARY")

print("Window\tVariablePositions\t" +
      "\t".join("Hap" + h for h in haplotypes[1:]))

for start in range(0, length, 50):

    end = min(start + 50, length)

    n_variable = sum(
        len({aligned[h][i] for h in haplotypes}) > 1
        for i in range(start, end)
    )

    counts = [
        sum(
            aligned[h][i] != aligned["1"][i]
            for i in range(start, end)
        )
        for h in haplotypes[1:]
    ]

    print(
        f"{start+1}-{end}",
        n_variable,
        *counts,
        sep="\t"
    )

print("\nAnalysis completed.")

