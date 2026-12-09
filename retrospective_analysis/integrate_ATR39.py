
from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path
from collections import defaultdict
import csv
import re

out = Path("retrospective_analysis")
assembly_dir = Path("01_RNAseq/00_Assembly")

assemblies = {
    "H21": 194,
    "H31": 316,
    "H42": 318,
    "R13": 320,
    "R21": 322,
    "R31": 163
}

# --------------------------------------------------
# 1. Read historical ATR39 sequences
# --------------------------------------------------

historical = list(SeqIO.parse(
    "01_RNAseq/06_ATR/ATR39s.fasta",
    "fasta"
))

assert len(historical) == 6

wanted = {r.id for r in historical}

def clean_protein(seq):
    return str(seq).upper().replace("-", "").rstrip("*")

def header_core(header):
    return " ".join(
        header.split("]", 1)[0].split()
    ) + "]"

# Assign stable identifiers to distinct sequences

variants = {}
historical_variant = {}

for r in historical:

    nt = str(r.seq).upper()
    assert len(nt) % 3 == 0

    if nt not in variants:
        variants[nt] = f"ATR39like_{len(variants)+1}"

    historical_variant[r.id] = variants[nt]

assert len(variants) == 3

# --------------------------------------------------
# 2. Establish transcript provenance
# --------------------------------------------------

source_matches = defaultdict(list)

for sample, galaxy_id in assemblies.items():

    paths = list(
        assembly_dir.glob(f"Galaxy{galaxy_id}-*.fasta")
    )

    assert len(paths) == 1, paths

    print("Reading:", sample, paths[0])

    for record in SeqIO.parse(paths[0], "fasta"):

        if record.id not in wanted:
            continue

        for candidate in historical:

            if candidate.id != record.id:
                continue

            if header_core(candidate.description) != \
               header_core(record.description):
                continue

            source_matches[candidate.id].append({
                "Sample": sample,
                "Assembly": str(paths[0]),
                "TranscriptID": sample + "_" + record.id,
                "Sequence": str(record.seq).upper(),
                "Header": record.description
            })

assert len(source_matches) == 6

for uid, matches in source_matches.items():
    assert len(matches) == 1, (uid, matches)

# --------------------------------------------------
# 3. Read historical secretome and WY sequences
# --------------------------------------------------

secretome = defaultdict(set)
wy = defaultdict(set)

for r in SeqIO.parse(
    "Hpc_AVR_R/From_Joe/"
    "HpcReseda_pex_noTM_noMito_109453.Unique.fasta",
    "fasta"
):
    secretome[clean_protein(r.seq)].add(r.id)

for r in SeqIO.parse(
    "Hpc_AVR_R/WYcandidates/"
    "HpcReseda_pex_noTM_noMito_109453.WYsps.fasta",
    "fasta"
):
    wy[clean_protein(r.seq)].add(r.id)

peptide_mapping = defaultdict(list)

with (out / "secretome_peptide_mapping.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):
        peptide_mapping[row["ContigID"]].append(row)

# Recover all reported historical HMMER hit IDs

hmm_ids = set()

hmm_file = Path(
    "01_RNAseq/08_SPanalysis/"
    "HpcReseda_pex_noTM_noMito_109453_"
    "hmmsearch_WY-fold_output.txt"
)

with hmm_file.open() as f:

    for line in f:

        fields = line.split()

        if len(fields) < 9:
            continue

        if "_pep_" not in fields[8]:
            continue

        try:
            float(fields[0])
        except ValueError:
            continue

        hmm_ids.add(fields[8])

print("Reported historical HMMER hits:", len(hmm_ids))

assert len(hmm_ids) == 241, len(hmm_ids)


# --------------------------------------------------
# 4. Validate nucleotide sequences and coordinates
# --------------------------------------------------

rows = []
transcripts = []
validated_cds = []

for r in historical:

    source = source_matches[r.id][0]

    uid = source["TranscriptID"]
    nt = source["Sequence"]
    cds = str(r.seq).upper()

    reverse = str(Seq(cds).reverse_complement())

    matches = []

    for strand, query in [
        ("+", cds),
        ("-", reverse)
    ]:

        for m in re.finditer(
            "(?=" + re.escape(query) + ")", nt
        ):

            start = m.start()
            end = start + len(query)

            if strand == "+":
                coordinates = (start + 1, end)
            else:
                coordinates = (end, start + 1)

            matches.append(
                (strand, *coordinates)
            )

    assert len(matches) == 1, (uid, matches)

    strand, start, end = matches[0]

    aa = str(Seq(cds).translate())
    protein = clean_protein(aa)

    motifs = [
        f"{m.group()}:{m.start()+1}"
        for m in re.finditer(r"R.LR", protein)
    ]

    peptides = peptide_mapping.get(uid, [])

    original_peptide_ids = {
        p["OriginalPeptideID"] for p in peptides
    }

    unique_peptide_ids = {
        p["UniquePeptideID"] for p in peptides
    }

    reported_hmm_hits = original_peptide_ids & hmm_ids

    complete = (
        cds.startswith("ATG")
        and aa.endswith("*")
        and "*" not in protein
    )

    rows.append({
        "HistoricalID": r.id,
        "TranscriptID": uid,
        "Sample": source["Sample"],
        "ATR39likeVariant": historical_variant[r.id],
        "TranscriptLength_nt": len(nt),
        "CDSLength_nt": len(cds),
        "ProteinLength_aa": len(protein),
        "Strand": strand,
        "CDSStart": start,
        "CDSEnd": end,
        "StartCodon": cds[:3],
        "TerminalStop": aa.endswith("*"),
        "StopCodon": cds[-3:] if aa.endswith("*") else "",
        "InternalStops": protein.count("*"),
        "CompleteORF": complete,
        "RxLRMotifs": ";".join(motifs),
        "SecretomeRecordsFromTranscript": len(peptides),
        "OriginalSecretomePeptideIDs":
            ";".join(sorted(original_peptide_ids)),
        "UniqueSecretomePeptideIDs":
            ";".join(sorted(unique_peptide_ids)),
        "ExactSecretomeSequenceMatches":
            ";".join(sorted(secretome.get(protein, set()))),
        "ExactWYSequenceMatches":
            ";".join(sorted(wy.get(protein, set()))),
        "ReportedHistoricalHMMERHits":
            ";".join(sorted(reported_hmm_hits)),
        "SourceAssembly": source["Assembly"],
        "OriginalTranscriptHeader": source["Header"],
        "HistoricalORFHeader": r.description
    })

    transcripts.append((uid, nt))
    validated_cds.append((uid, cds))

# --------------------------------------------------
# 5. Write supplementary datasets
# --------------------------------------------------

def write_fasta(filename, records):

    path = out / filename

    with path.open("w") as f:

        for uid, seq in records:

            f.write(f">{uid}\n")

            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + "\n")

    print("Output:", path)

write_fasta(
    "ATR39_source_transcripts.fasta",
    transcripts
)

write_fasta(
    "ATR39_validated_CDS.fasta",
    validated_cds
)

write_fasta(
    "ATR39like_unique_CDS.fasta",
    [(uid, nt) for nt, uid in variants.items()]
)

write_fasta(
    "ATR39like_unique.fasta",
    [
        (uid, clean_protein(Seq(nt).translate()))
        for nt, uid in variants.items()
    ]
)

path = out / "ATR39_candidate_mapping.tsv"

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

# --------------------------------------------------
# 6. Validation summary
# --------------------------------------------------

print("\nATR39 VALIDATION SUMMARY")

fields = [
    "TranscriptID",
    "ATR39likeVariant",
    "CDSLength_nt",
    "ProteinLength_aa",
    "Strand",
    "CDSStart",
    "CDSEnd",
    "CompleteORF",
    "ExactSecretomeSequenceMatches",
    "ExactWYSequenceMatches",
    "ReportedHistoricalHMMERHits"
]

print("\t".join(fields))

for row in rows:

    print("\t".join(
        str(row[k]) or "-" for k in fields
    ))

print("\nValidated transcript records:", len(rows))
print("Distinct nucleotide sequences:", len(variants))

print("Distinct protein sequences:", len({
    clean_protein(Seq(nt).translate())
    for nt in variants
}))

print("Samples:", ";".join(sorted({
    r["Sample"] for r in rows
})))

print("Complete ORF records:",
      sum(r["CompleteORF"] for r in rows))

print("Exact secretome matches:",
      sum(bool(r["ExactSecretomeSequenceMatches"])
          for r in rows))

print("Exact WY matches:",
      sum(bool(r["ExactWYSequenceMatches"])
          for r in rows))

print("Reported HMMER hits:",
      sum(bool(r["ReportedHistoricalHMMERHits"])
          for r in rows))

print("\nIntegration completed.")

