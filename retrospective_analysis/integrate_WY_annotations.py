
import csv
from pathlib import Path
from collections import Counter
import xlrd

outdir = Path("retrospective_analysis")

source = Path(
    "Hpc_AVR_R/WYcandidates/WY_Hpa.blast.xls"
)

# Read reconstructed candidate annotations

with (outdir / "WY_candidates_summary.tsv").open() as f:
    reader = csv.DictReader(f, delimiter="\t")
    fields = list(reader.fieldnames)

    candidates = {
        row["UniquePeptideID"]: row
        for row in reader
    }

assert len(candidates) == 37

# Read historical BLAST workbook

wb = xlrd.open_workbook(str(source))
sheet = wb.sheet_by_name("WY_Hpa.blast.csv")

assert sheet.nrows == 38
assert sheet.ncols == 9

assert sheet.row_values(0) == [
    "orfID",
    "Description",
    "Mas.score",
    "Total.score",
    "Query.cover",
    "Evalue",
    "Ident",
    "Accession",
    "inHpa"
]

blast = {}

for i in range(1, sheet.nrows):

    row = sheet.row_values(i)

    original_id = row[0]
    uid = original_id

    # Correct experimentally verified identifier error

    if original_id == "SP.orfID_138":
        uid = "SP.orfID_1389"

        assert row[7] == "BAP68897.1"
        assert row[2] == 315

        print("Corrected historical identifier:",
              original_id, "->", uid)

    assert uid not in blast

    blast[uid] = {
        "HistoricalBLASTQueryID": original_id,
        "HistoricalBLASTDescription": row[1],
        "HistoricalBLASTMaxScore": row[2],
        "HistoricalBLASTTotalScore": row[3],
        "HistoricalBLASTQueryCoveragePct": round(
            100 * row[4], 6
        ),
        "HistoricalBLASTEvalue": row[5],
        "HistoricalBLASTIdentityPct": round(
            100 * row[6], 6
        ),
        "HistoricalBLASTAccession": row[7],
        "HistoricalInHpa": int(row[8])
    }

# Validate correspondence between datasets

assert set(candidates) == set(blast)

print("\nVALIDATION")
print("WY candidates:", len(candidates))
print("Historical BLAST records:", len(blast))
print("Successfully matched:", len(candidates))

# Integrate annotations

extra_fields = [
    "HistoricalBLASTQueryID",
    "HistoricalBLASTDescription",
    "HistoricalBLASTMaxScore",
    "HistoricalBLASTTotalScore",
    "HistoricalBLASTQueryCoveragePct",
    "HistoricalBLASTEvalue",
    "HistoricalBLASTIdentityPct",
    "HistoricalBLASTAccession",
    "HistoricalInHpa",
    "ProvenanceNotes"
]

outfile = outdir / "WY_candidates_integrated.tsv"

with outfile.open("w") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields + extra_fields,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()

    for uid, row in candidates.items():

        row.update(blast[uid])

        notes = []

        if uid == "SP.orfID_1389":
            notes.append(
                "Historical BLAST workbook identifier "
                "SP.orfID_138 corrected to SP.orfID_1389; "
                "verified by BLASTP against BAP68897.1"
            )

        if uid == "SP.orfID_8710":
            notes.append(
                "Historical WY candidate FASTA lacks "
                "seven N-terminal residues MRTLTDL; "
                "length and sample provenance refer "
                "to the non-redundant secretome sequence"
            )

        row["ProvenanceNotes"] = "; ".join(notes)

        writer.writerow(row)

# Summarise historical classifications

classification = Counter(
    row["HistoricalInHpa"]
    for row in blast.values()
)

print("\nHISTORICAL CLASSIFICATION")
print("inHpa = 1:", classification[1])
print("inHpa = 0:", classification[0])

# Reference accession redundancy

accessions = Counter(
    row["HistoricalBLASTAccession"]
    for row in blast.values()
)

print("\nREFERENCE PROTEIN ASSOCIATIONS")
print("Distinct reference accessions:", len(accessions))

for accession, n in accessions.most_common():
    print(accession, n, sep="\t")

print("\nOutput:", outfile)
print("Integrated annotation completed.")

