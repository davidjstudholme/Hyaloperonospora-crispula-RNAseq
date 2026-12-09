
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
    "R13": 320,
    "R31": 163
}

# Recover original automated EFR ORFs

candidates = []

for r in SeqIO.parse(
    "Hpc_AVR_R/RgeneBlast/"
    "Rgene.HpcReseda.ORFs.fasta",
    "fasta"
):

    if "AT5G20480.1" not in r.description:
        continue

    candidates.append({
        "TranscriptID": r.id,
        "CDS": str(r.seq).upper(),
        "Identification": "Historical_targeted_ORF"
    })

assert len(candidates) == 3

# Recover manually annotated H21 ORF

manual = [
    r for r in SeqIO.parse(
        out / "manual_immunity_transcripts.fasta",
        "fasta"
    )
    if r.id == "H21_comp37437_c0_seq2"
]

assert len(manual) == 1

nt = str(manual[0].seq).upper()

assert len(nt) == 3256

# Protein coordinates established previously:
# reverse strand, 3168 to 196 inclusive.
# Include the adjacent terminal stop codon.

manual_cds = str(
    Seq(nt[192:3168]).reverse_complement()
)

assert len(manual_cds) == 2976

aa = str(Seq(manual_cds).translate())

assert manual_cds.startswith("ATG")
assert aa.endswith("*")
assert "*" not in aa[:-1]
assert len(aa[:-1]) == 991

candidates.append({
    "TranscriptID": manual[0].id,
    "CDS": manual_cds,
    "Identification": "Retrospective_manual_annotation_ORF"
})

# Recover the original primary assembly transcripts

wanted = defaultdict(set)

for c in candidates:

    sample, local_id = c["TranscriptID"].split("_", 1)
    wanted[sample].add(local_id)

transcripts = {}
headers = {}
sources = {}

for sample, galaxy_id in assemblies.items():

    paths = list(
        assembly_dir.glob(f"Galaxy{galaxy_id}-*.fasta")
    )

    assert len(paths) == 1

    print("Reading:", sample, paths[0])

    for r in SeqIO.parse(paths[0], "fasta"):

        if r.id in wanted[sample]:

            uid = sample + "_" + r.id

            assert uid not in transcripts

            transcripts[uid] = str(r.seq).upper()
            headers[uid] = r.description
            sources[uid] = str(paths[0])

assert len(transcripts) == 4

assert transcripts[manual[0].id] == nt

# Assign distinct nucleotide and protein identifiers

nt_variants = {}
aa_variants = {}
rows = []

for c in candidates:

    uid = c["TranscriptID"]
    cds = c["CDS"]
    nt = transcripts[uid]

    assert len(cds) % 3 == 0

    translated = str(Seq(cds).translate())
    protein = translated.rstrip("*")

    if cds not in nt_variants:
        nt_variants[cds] = (
            f"EFR_nt_{len(nt_variants)+1}"
        )

    if protein not in aa_variants:
        aa_variants[protein] = (
            f"EFRlike_{len(aa_variants)+1}"
        )

    matches = []

    for strand, query in [
        ("+", cds),
        ("-", str(Seq(cds).reverse_complement()))
    ]:

        for m in re.finditer(
            "(?=" + re.escape(query) + ")", nt
        ):

            start = m.start()
            end = start + len(query)

            if strand == "+":
                coords = (start+1, end)
            else:
                coords = (end, start+1)

            matches.append(
                (strand, *coords)
            )

    assert len(matches) == 1, (uid, matches)

    strand, start, end = matches[0]

    if strand == "+":
        following = nt[end:end+3]
        remaining = len(nt)-end
    else:
        following = str(
            Seq(nt[max(0, end-4):end-1])
            .reverse_complement()
        )
        remaining = end-1

    rows.append({
        "TranscriptID": uid,
        "Sample": uid.split("_")[0],
        "Identification": c["Identification"],
        "NucleotideVariant": nt_variants[cds],
        "ProteinVariant": aa_variants[protein],
        "TranscriptLength_nt": len(nt),
        "CDSLength_nt": len(cds),
        "ProteinLength_aa": len(protein),
        "Strand": strand,
        "CDSStart": start,
        "CDSEnd": end,
        "StartCodon": cds[:3],
        "TerminalStop": translated.endswith("*"),
        "StopCodon":
            cds[-3:] if translated.endswith("*") else "",
        "InternalStops": protein.count("*"),
        "NextCodon": following,
        "BasesRemainingAfterCDS": remaining,
        "CompleteORF": (
            cds.startswith("ATG")
            and translated.endswith("*")
            and "*" not in protein
        ),
        "SourceAssembly": sources[uid],
        "OriginalTranscriptHeader": headers[uid]
    })

assert len(nt_variants) == 3
assert len(aa_variants) == 3

# Recover historical Arabidopsis EFR reference

reference = [
    r for r in SeqIO.parse(
        "Hpc_AVR_R/BAK1/"
        "Reseda.EFR.homologs.nuc.fasta",
        "fasta"
    )
    if r.id == "AT5G20480.1"
]

assert len(reference) == 1

ref_protein = str(
    reference[0].seq.translate()
).rstrip("*")

assert len(ref_protein) == 1031

# Write curated sequence collections

def write_fasta(filename, records):

    path = out / filename

    with path.open("w") as f:

        for uid, seq in records:

            f.write(f">{uid}\n")

            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + "\n")

    print("Output:", path)

write_fasta(
    "EFR_source_transcripts.fasta",
    transcripts.items()
)

write_fasta(
    "EFR_validated_CDS.fasta",
    [(c["TranscriptID"], c["CDS"])
     for c in candidates]
)

write_fasta(
    "EFRlike_unique_CDS.fasta",
    [(uid, seq)
     for seq, uid in nt_variants.items()]
)

write_fasta(
    "EFRlike_unique.fasta",
    [(uid, seq)
     for seq, uid in aa_variants.items()]
)

write_fasta(
    "EFRlike_with_reference.fasta",
    [("AT5G20480.1", ref_protein)] +
    [(uid, seq)
     for seq, uid in aa_variants.items()]
)

path = out / "EFR_candidate_mapping.tsv"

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

print("\nEFR VALIDATION SUMMARY")

fields = [
    "TranscriptID",
    "ProteinVariant",
    "CDSLength_nt",
    "ProteinLength_aa",
    "Strand",
    "CDSStart",
    "CDSEnd",
    "CompleteORF",
    "NextCodon",
    "BasesRemainingAfterCDS"
]

print("\t".join(fields))

for row in rows:
    print("\t".join(
        str(row[k]) for k in fields
    ))

print("\nValidated transcript records:", len(rows))
print("Distinct nucleotide sequences:", len(nt_variants))
print("Distinct protein sequences:", len(aa_variants))
print("Complete ORF records:",
      sum(r["CompleteORF"] for r in rows))

print("\nIntegration completed.")

