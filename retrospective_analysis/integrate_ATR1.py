
from Bio import SeqIO
from pathlib import Path
from collections import defaultdict
import csv

out = Path("retrospective_analysis")
root = Path("01_RNAseq/06_ATR")

# Historical ATR1 alignment

detailed = list(SeqIO.parse(
    root / "ATR1s.aa.fasta", "fasta"
))

simple = list(SeqIO.parse(
    root / "ATR1s.aa2.fasta", "fasta"
))

assert len(detailed) == len(simple) == 11
assert [str(r.seq) for r in detailed] == \
       [str(r.seq) for r in simple]

def clean_protein(seq):
    return str(seq).upper().replace("-", "").rstrip("*")

# Historical unique secretome sequences

secretome = list(SeqIO.parse(
    "Hpc_AVR_R/From_Joe/"
    "HpcReseda_pex_noTM_noMito_109453.Unique.fasta",
    "fasta"
))

secretome_exact = defaultdict(set)

for r in secretome:
    secretome_exact[clean_protein(r.seq)].add(r.id)

# Historical WY sequences

wy = list(SeqIO.parse(
    "Hpc_AVR_R/WYcandidates/"
    "HpcReseda_pex_noTM_noMito_109453.WYsps.fasta",
    "fasta"
))

wy_exact = defaultdict(set)

for r in wy:
    wy_exact[clean_protein(r.seq)].add(r.id)

assert len(secretome) == 24382
assert len(wy) == 37

# Transcript-to-peptide mappings

mapping = defaultdict(list)

with (out / "secretome_peptide_mapping.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        sample = row["Sample"]
        contig = row["ContigID"]

        uid = (
            contig if contig.startswith(sample + "_")
            else sample + "_" + contig
        )

        mapping[uid].append(row)

wy_ids = {r.id for r in wy}

# Reference protein

ref = next(
    str(r.seq).upper()
    for r in simple
    if r.id == "ATR1_Emoy2"
)

# Candidate sequence grouping

groups = {}
rows = []

for original, record in zip(detailed, simple):

    if record.id == "ATR1_Emoy2":
        continue

    aligned = str(record.seq).upper()
    protein = clean_protein(aligned)

    if protein not in groups:
        groups[protein] = f"ATR1like_{len(groups)+1}"

    variant = groups[protein]

    overlap = [
        (a, b) for a, b in zip(ref, aligned)
        if a not in "-*" and b not in "-*"
    ]

    identity = 100 * sum(
        a == b for a, b in overlap
    ) / len(overlap)

    hits = mapping.get(record.id, [])

    peptide_ids = {
        r["UniquePeptideID"] for r in hits
    }

    transcript_wy_ids = peptide_ids & wy_ids

    exact_secretome = secretome_exact.get(
        protein, set()
    )

    exact_wy = wy_exact.get(protein, set())

    rows.append({
        "TranscriptID": record.id,
        "Sample": record.id.split("_")[0],
        "ATR1likeVariant": variant,
        "ProteinLength": len(protein),
        "TerminalStop":
            aligned.replace("-", "").endswith("*"),
        "InternalStops": protein.count("*"),
        "OverlapWithReference": len(overlap),
        "IdentityToATR1Pct": round(identity, 4),
        "SecretomeRecordsFromTranscript": len(hits),
        "SecretomeIDsFromTranscript":
            ";".join(sorted(peptide_ids)),
        "WYIDsFromTranscript":
            ";".join(sorted(transcript_wy_ids)),
        "ExactSecretomeSequenceMatches":
            ";".join(sorted(exact_secretome)),
        "ExactWYSequenceMatches":
            ";".join(sorted(exact_wy)),
        "OriginalHeader": original.description
    })

assert len(rows) == 10
assert len(groups) == 5

# Write supplementary mapping table

path = out / "ATR1_candidate_mapping.tsv"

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

# Write unique candidate protein sequences

path = out / "ATR1like_unique.fasta"

with path.open("w") as f:

    for protein, uid in groups.items():
        f.write(f">{uid}\n")

        for i in range(0, len(protein), 60):
            f.write(protein[i:i+60] + "\n")

print("Output:", path)

# Print diagnostic summary

print("\nTRANSCRIPT CROSS-REFERENCES")

fields = [
    "TranscriptID",
    "ATR1likeVariant",
    "ProteinLength",
    "SecretomeRecordsFromTranscript",
    "SecretomeIDsFromTranscript",
    "WYIDsFromTranscript",
    "ExactSecretomeSequenceMatches",
    "ExactWYSequenceMatches"
]

print("\t".join(fields))

for row in rows:
    print("\t".join(
        str(row[k]) or "-" for k in fields
    ))

print("\nSUMMARY")

for key in [
    "SecretomeIDsFromTranscript",
    "WYIDsFromTranscript",
    "ExactSecretomeSequenceMatches",
    "ExactWYSequenceMatches"
]:
    print(key, sum(bool(r[key]) for r in rows))

print("\nIntegration completed.")

