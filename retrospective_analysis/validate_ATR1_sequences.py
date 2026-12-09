
from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path
from collections import defaultdict
import csv

out = Path("retrospective_analysis")
assembly_dir = Path("01_RNAseq/00_Assembly")

assembly_ids = {
    "H21": 194,
    "H31": 316,
    "H42": 318
}

stop_codons = {"TAA", "TAG", "TGA"}

# Read historical candidate mapping

with (out / "ATR1_candidate_mapping.tsv").open() as f:
    candidates = list(csv.DictReader(f, delimiter="\t"))

proteins = {
    r.id: str(r.seq).upper()
    for r in SeqIO.parse(
        out / "ATR1like_unique.fasta", "fasta"
    )
}

assert len(candidates) == 10
assert len(proteins) == 5

# Identify required transcripts

wanted = defaultdict(set)

for row in candidates:
    sample = row["Sample"]
    uid = row["TranscriptID"]
    local_id = uid.split("_", 1)[1]
    wanted[sample].add(local_id)

# Recover source transcript sequences

transcripts = {}

for sample, galaxy_id in assembly_ids.items():

    paths = list(
        assembly_dir.glob(f"Galaxy{galaxy_id}-*.fasta")
    )

    assert len(paths) == 1, paths

    print("Reading:", sample, paths[0])

    for record in SeqIO.parse(paths[0], "fasta"):

        if record.id in wanted[sample]:

            uid = sample + "_" + record.id

            assert uid not in transcripts

            transcripts[uid] = (
                str(record.seq).upper(),
                record.description
            )

assert len(transcripts) == 10, len(transcripts)

# Search all six reading frames

def find_protein(nt, protein):

    matches = []

    for strand in ["+", "-"]:

        oriented = (
            nt if strand == "+"
            else str(Seq(nt).reverse_complement())
        )

        for frame in range(3):

            usable = len(oriented) - frame
            usable -= usable % 3

            translated = str(
                Seq(
                    oriented[frame:frame+usable]
                ).translate()
            )

            offset = translated.find(protein)

            while offset != -1:

                start = frame + offset * 3
                end = start + len(protein) * 3

                cds = oriented[start:end]

                next_codon = oriented[end:end+3]

                terminal_stop = (
                    next_codon in stop_codons
                )

                if strand == "+":
                    coord_start = start + 1
                    coord_end = end
                else:
                    coord_start = len(nt) - start
                    coord_end = len(nt) - end + 1

                matches.append({
                    "Strand": strand,
                    "Frame": frame + 1,
                    "Start": coord_start,
                    "End": coord_end,
                    "CDS": cds,
                    "StartCodon": cds[:3],
                    "NextCodon": next_codon,
                    "TerminalStop": terminal_stop,
                    "BasesRemaining": len(oriented)-end
                })

                offset = translated.find(
                    protein, offset+1
                )

    return matches

# Validate individual candidate sequences

rows = []
cds_records = []
transcript_records = []

print("\nSEQUENCE VALIDATION")

for candidate in candidates:

    uid = candidate["TranscriptID"]
    variant = candidate["ATR1likeVariant"]

    protein = proteins[variant]
    nt, header = transcripts[uid]

    transcript_records.append((uid, nt))

    matches = find_protein(nt, protein)

    print(uid, "Exact matches:", len(matches))

    if len(matches) != 1:
        print("WARNING: expected one exact match")

    for i, match in enumerate(matches, 1):

        cds = match["CDS"]

        assert str(Seq(cds).translate()) == protein

        record_id = (
            uid if len(matches) == 1
            else f"{uid}_match{i}"
        )

        # Retain terminal stop in CDS FASTA when present

        cds_with_stop = cds

        if match["TerminalStop"]:
            cds_with_stop += match["NextCodon"]

        cds_records.append(
            (record_id, cds_with_stop)
        )

        rows.append({
            "TranscriptID": uid,
            "Sample": candidate["Sample"],
            "ATR1likeVariant": variant,
            "TranscriptLength_nt": len(nt),
            "ProteinLength_aa": len(protein),
            "NumberOfExactMatches": len(matches),
            "MatchNumber": i,
            "Strand": match["Strand"],
            "Frame": match["Frame"],
            "ProteinCodingStart": match["Start"],
            "ProteinCodingEnd": match["End"],
            "StartCodon": match["StartCodon"],
            "NextCodon": match["NextCodon"],
            "TerminalStop": match["TerminalStop"],
            "BasesRemainingAfterProtein":
                match["BasesRemaining"],
            "CDSLengthIncludingStop":
                len(cds_with_stop),
            "OriginalTranscriptHeader": header
        })

# Write FASTA files

def write_fasta(filename, records):

    with (out / filename).open("w") as f:

        for uid, seq in records:

            f.write(f">{uid}\n")

            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + "\n")

    print("Output:", out / filename)

write_fasta(
    "ATR1_source_transcripts.fasta",
    transcript_records
)

write_fasta(
    "ATR1_validated_CDS.fasta",
    cds_records
)

# Write validation table

if rows:

    path = out / "ATR1_CDS_validation.tsv"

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

# Print concise validation summary

print("\nVALIDATED CODING SEQUENCES")

fields = [
    "TranscriptID",
    "ATR1likeVariant",
    "TranscriptLength_nt",
    "ProteinLength_aa",
    "Strand",
    "Frame",
    "ProteinCodingStart",
    "ProteinCodingEnd",
    "StartCodon",
    "NextCodon",
    "TerminalStop",
    "BasesRemainingAfterProtein"
]

print("\t".join(fields))

for row in rows:
    print("\t".join(str(row[k]) for k in fields))

print("\nTRANSCRIPTS VALIDATED:",
      len({r["TranscriptID"] for r in rows}),
      "of", len(candidates))

# Examine nucleotide diversity among the six
# transcripts encoding ATR1like_4

target_ids = {
    r["TranscriptID"]
    for r in candidates
    if r["ATR1likeVariant"] == "ATR1like_4"
}

groups = defaultdict(list)

for uid, seq in cds_records:

    if uid in target_ids:

        # Exclude the terminal stop when comparing
        # the protein-encoding nucleotide sequences

        if seq[-3:] in stop_codons:
            seq = seq[:-3]

        groups[seq].append(uid)

print("\n137-AA PROTEIN: NUCLEOTIDE DIVERSITY")

print("Transcript records:",
      sum(len(ids) for ids in groups.values()))

print("Distinct protein-coding nucleotide sequences:",
      len(groups))

for i, (seq, ids) in enumerate(groups.items(), 1):

    print(
        f"Variant_{i}",
        len(seq),
        len(ids),
        ";".join(ids),
        sep="\t"
    )

print("\nValidation completed.")

