
import csv
from pathlib import Path
from collections import defaultdict

outdir = Path("retrospective_analysis")
root = Path("01_RNAseq/00_Assembly")

# Historical alignment statistics transcribed
# from the archived manual annotations.

annotations = [
    ("RPS4", "AT5G45250.1", "comp28396_c0_seq1",
     4381, 41, 1168, 772, "0.0", -2),
    ("RPS2", "AT4G26090.1", "comp32212_c0_seq1",
     2969, 50, 909, 802, "0.0", -3),
    ("RIN4", "AT3G25070.1", "comp36076_c0_seq2",
     1253, 46, 239, 157, "1e-44", -2),
    ("BAK1", "AT4G33430.1", "comp36878_c0_seq1",
     2672, 89, 615, 961, "0.0", 1),
    ("FLS2", "AT5G46330.1", "comp37124_c0_seq1",
     3732, 32, 1110, 499, "3e-154", 3),
    ("EFR", "AT5G20480.1", "comp37437_c0_seq2",
     3256, 45, 1003, 717, "0.0", -2),
    ("RRS1", "AT5G45260.1", "comp42276_c0_seq1",
     4331, 33, 1195, 531, "3e-163", 1),
    ("RPP13", "AT3G46530.1", "comp43496_c0_seq1",
     3146, 30, 922, 309, "3e-89", -2),
    ("RPP1", "AT3G44480.1", "comp45353_c0_seq1",
     3572, 36, 1065, 552, "2e-174", 1),
    ("RIPK-like", "AT2G05940.1", "comp50783_c0_seq1",
     1628, 74, 462, 667, "0.0", 3),
    ("RPM1", "AT3G07040.1", "comp66805_c0_seq1",
     2878, 35, 935, 551, "2e-179", 1)
]

# Locate original H21 assembly

files = list(root.glob("Galaxy194-*.fasta"))
assert len(files) == 1

wanted = {a[2] for a in annotations}
wanted.add("comp37124_c0_seq2")

sequences = {}

header = None
seq = []

with files[0].open() as f:
    for line in f:
        line = line.strip()

        if line.startswith(">"):

            if header is not None:
                uid = header.split()[0]

                if uid in wanted:
                    sequences[uid] = "".join(seq)

            header = line[1:]
            seq = []

        elif line:
            seq.append(line)

    if header is not None:
        uid = header.split()[0]

        if uid in wanted:
            sequences[uid] = "".join(seq)

assert set(sequences) == wanted

# Read NLR-parser predictions

nlr = defaultdict(list)

with (outdir / "NLR_predictions_all.tsv").open() as f:
    for row in csv.DictReader(f, delimiter="\t"):

        if (
            row["Sample"] == "H21"
            and row["Assembly"] == "Primary"
        ):
            nlr[row["SequenceName"]].append(row)

# Read targeted immunity ORF mappings

targeted = defaultdict(list)

with (outdir / "immunity_ORF_mapping.tsv").open() as f:
    for row in csv.DictReader(f, delimiter="\t"):

        if row["Sample"] == "H21":
            targeted[row["OriginalTranscriptID"]].append(row)

# Integrate historical evidence

outfile = outdir / "manual_immunity_annotations.tsv"

fields = [
    "ReferenceProtein",
    "ReferenceID",
    "Sample",
    "AlignedTranscript",
    "TranscriptLength",
    "ReportedIdentityPct",
    "AlignmentLength",
    "BitScore",
    "Evalue",
    "Frame",
    "NLRparserClasses",
    "NLRparserCompleteness",
    "TargetedImmuneORF_IDs",
    "TargetedORFCatalogueIDs",
    "ProvenanceNotes"
]

with outfile.open("w") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()

    print("\t".join([
        "Protein", "Transcript", "Length",
        "NLRclass", "Completeness",
        "ImmuneORFs", "CatalogueIDs"
    ]))

    for gene, ref, uid, length, ident, aln, score, e, frame in annotations:

        assert len(sequences[uid]) == length, uid

        nlr_rows = nlr.get(uid, [])
        orf_rows = targeted.get("H21_" + uid, [])

        classes = ";".join(sorted({
            r["class"] for r in nlr_rows
        }))

        completeness = ";".join(sorted({
            r["complete"] for r in nlr_rows
        }))

        immune_ids = ";".join(sorted({
            r["ImmuneORF_ID"] for r in orf_rows
        }))

        catalogue_ids = ";".join(sorted({
            x
            for r in orf_rows
            for x in r["HistoricalORFCatalogueIDs"].split(";")
            if x
        }))

        notes = ""

        if gene == "BAK1":
            notes = (
                "Duplicated alignment in historical BIR1 "
                "annotation excluded from curated summary"
            )

        if gene == "FLS2":
            notes = (
                "Embedded FASTA corresponds to "
                "comp37124_c0_seq2; reported alignment "
                "corresponds to comp37124_c0_seq1. "
                "Aligned identifier and length verified "
                "in H21 assembly"
            )

        writer.writerow(dict(zip(fields, [
            gene, ref, "H21", uid, length,
            ident, aln, score, e, frame,
            classes, completeness,
            immune_ids, catalogue_ids, notes
        ])))

        print(
            gene, uid, length,
            classes or "-",
            completeness or "-",
            immune_ids or "-",
            catalogue_ids or "-",
            sep="\t"
        )

# Write complete assembled nucleotide sequences

fastafile = outdir / "manual_immunity_transcripts.fasta"

with fastafile.open("w") as f:
    for uid, seq in sequences.items():

        f.write(f">H21_{uid}\n")

        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")

print("\nAnnotation records:", len(annotations))
print("Transcript sequences:", len(sequences))
print("Output:", outfile)
print("Output:", fastafile)
print("Integration completed.")

