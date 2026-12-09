
from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path
from collections import defaultdict
import csv
import re

root = Path("Hpc_AVR_R/BAK1")
out = Path("retrospective_analysis")

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

def read_fasta(path):
    return list(SeqIO.parse(path, "fasta"))

def clean_nt(seq):
    return str(seq).upper().replace("-", "")

def translate(seq):
    aa = str(Seq(seq).translate())
    return aa[:-1] if aa.endswith("*") else aa

def write_tsv(filename, rows):
    assert rows

    with (out / filename).open("w") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

    print("Output:", out / filename, len(rows), "records")

def write_fasta(filename, records):
    with (out / filename).open("w") as f:
        for uid, seq in records:
            f.write(f">{uid}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + "\n")

    print("Output:", out / filename)

# Original non-duplicated nucleotide ORF collection

original = read_fasta(
    root / "HpcReseda.BAK1.ORFs.fasta"
)

assert len(original) == 24
assert len({r.id for r in original}) == 24

# Historical nucleotide variants

variants = {
    r.id: clean_nt(r.seq)
    for r in read_fasta(
        root / "BAK1.haplotypes.nuc.fasta"
    )
    if r.id.startswith("Reseda_")
}

assert len(variants) == 15

nt_to_variant = {
    seq: uid for uid, seq in variants.items()
}

assert len(nt_to_variant) == 15

# Recover historical protein haplotype sequences
# from the final section of the summary file

summary = (
    root / "BAK1.aaHaplotype.Summay.txt"
).read_text()

aa_section = summary.split("AA haplotypes:", 1)[1]

protein_variants = {}

for match in re.finditer(
    r"(?m)^>(\d+)\s*\n"
    r"([A-Za-z*\-\s]+?)(?=^>|\Z)",
    aa_section
):
    uid = match.group(1)

    aa = re.sub(
        r"\s+", "", match.group(2)
    ).upper().replace("-", "").rstrip("*")

    protein_variants[uid] = aa

assert len(protein_variants) == 6

aa_to_variant = {
    aa: uid for uid, aa in protein_variants.items()
}

assert len(aa_to_variant) == 6

# Recover existing immunity ORF catalogue identifiers

immune = defaultdict(list)

with (out / "immunity_ORF_mapping.tsv").open() as f:

    for row in csv.DictReader(f, delimiter="\t"):
        immune[row["OriginalTranscriptID"]].append(row)

# Integrate original ORF records

rows = []

for record in original:

    uid = record.id
    sample = uid.split("_", 1)[0]
    nt = clean_nt(record.seq)
    aa = translate(nt)

    assert sample in samples
    assert len(nt) % 3 == 0

    terminal_stop = nt[-3:] in {"TAA", "TAG", "TGA"}

    nt_variant = nt_to_variant.get(nt, "")
    aa_variant = aa_to_variant.get(aa, "")

    if nt_variant:
        assert aa_variant
        assert terminal_stop
        assert "*" not in aa

    hits = immune.get(uid, [])

    assert hits, f"No immunity ORF mapping: {uid}"

    immune_ids = sorted({
        r["ImmuneORF_ID"] for r in hits
    })

    catalogue_ids = sorted({
        x
        for r in hits
        for x in r["HistoricalORFCatalogueIDs"].split(";")
        if x
    })

    rows.append({
        "TranscriptID": uid,
        "Sample": sample,
        "ORFLength_nt": len(nt),
        "ProteinLength_aa": len(aa),
        "StartCodon": nt[:3],
        "TerminalStop": terminal_stop,
        "InternalStops": aa.count("*"),
        "HistoricalNucleotideVariant": nt_variant,
        "HistoricalProteinHaplotype": aa_variant,
        "ImmuneORF_IDs": ";".join(immune_ids),
        "ORFCatalogueIDs": ";".join(catalogue_ids),
        "IncludedInHistoricalHaplotypeAnalysis":
            bool(nt_variant)
    })

write_tsv("BAK1_ORF_mapping.tsv", rows)

# Summarise nucleotide variants

nt_rows = []

for uid, nt in sorted(
    variants.items(),
    key=lambda x: int(x[0].split("_")[-1])
):

    members = [
        r for r in rows
        if r["HistoricalNucleotideVariant"] == uid
    ]

    assert members

    aa = translate(nt)

    result = {
        "NucleotideVariant": uid,
        "ProteinHaplotype": aa_to_variant[aa],
        "Length_nt": len(nt),
        "Length_aa": len(aa),
        "TranscriptRecords": len(members),
        "NumberOfSamples": len({
            r["Sample"] for r in members
        }),
        "SourceTranscripts": ";".join(
            r["TranscriptID"] for r in members
        )
    }

    for sample in samples:
        result[sample] = sum(
            r["Sample"] == sample for r in members
        )

    nt_rows.append(result)

write_tsv("BAK1_nucleotide_variants.tsv", nt_rows)

# Summarise protein variants

aa_rows = []

for uid, aa in sorted(
    protein_variants.items(),
    key=lambda x: int(x[0])
):

    members = [
        r for r in rows
        if r["HistoricalProteinHaplotype"] == uid
        and r["HistoricalNucleotideVariant"]
    ]

    nt_ids = [
        r["NucleotideVariant"]
        for r in nt_rows
        if r["ProteinHaplotype"] == uid
    ]

    result = {
        "ProteinHaplotype": uid,
        "Length_aa": len(aa),
        "DistinctNucleotideVariants": len(nt_ids),
        "TranscriptRecords": len(members),
        "NumberOfSamples": len({
            r["Sample"] for r in members
        }),
        "NucleotideVariants": ";".join(nt_ids)
    }

    for sample in samples:
        result[sample] = sum(
            r["Sample"] == sample for r in members
        )

    aa_rows.append(result)

write_tsv("BAK1_protein_variants.tsv", aa_rows)

# Write sequence collections

write_fasta(
    "BAK1_nucleotide_variants.fasta",
    sorted(
        variants.items(),
        key=lambda x: int(x[0].split("_")[-1])
    )
)

write_fasta(
    "BAK1_protein_variants.fasta",
    [
        (f"BAK1_protein_haplotype_{uid}", aa)
        for uid, aa in sorted(
            protein_variants.items(),
            key=lambda x: int(x[0])
        )
    ]
)

# Validation

assert sum(
    r["TranscriptRecords"] for r in nt_rows
) == 19

assert sum(
    r["TranscriptRecords"] for r in aa_rows
) == 19

assert sum(
    r["DistinctNucleotideVariants"] for r in aa_rows
) == 15

print("\nPROTEIN HAPLOTYPE SUMMARY")

print(
    "Haplotype\tLength\tNucleotideVariants\t"
    "Transcripts\tSamples\t" + "\t".join(samples)
)

for r in aa_rows:
    print(
        r["ProteinHaplotype"],
        r["Length_aa"],
        r["DistinctNucleotideVariants"],
        r["TranscriptRecords"],
        r["NumberOfSamples"],
        *[r[s] for s in samples],
        sep="\t"
    )

print("\nIntegration completed.")

