
import csv
from pathlib import Path
from collections import Counter

root = Path("01_RNAseq/01_NLRparser")
outdir = Path("retrospective_analysis")

samples = {
    "H21": ("226", "254", "Hpc2_1", 166069, 92980),
    "H31": ("323", "257", "Hpc3_1", 122329, 66862),
    "H42": ("324", "260", "Hpc4_2", 128155, 71145),
    "R13": ("325", "263", "Reseda1_3", 99794, 56111),
    "R21": ("326", "266", "Reseda2_1", 102203, 61876),
    "R31": ("188", "269", "Reseda3_1", 101113, 56450)
}

# Correct primary assembly size for R21
samples["R21"] = (
    "326", "266", "Reseda2_1", 105203, 61876
)

expected_fields = [
    "SequenceName",
    "class",
    "complete",
    "strand",
    "start",
    "end",
    "1st-motif-frame",
    "NB-ARC",
    "2-NBLRR-Signal",
    "MotifList"
]


def read_predictions(directory, galaxy_id):

    files = list(
        directory.glob(f"Galaxy{galaxy_id}-*.txt")
    )

    assert len(files) == 1, files

    with files[0].open() as f:

        reader = csv.DictReader(f, delimiter="\t")

        assert reader.fieldnames == expected_fields

        rows = [
            row for row in reader
            if row["SequenceName"].strip()
        ]

    return rows


def read_fasta_ids(path):

    ids = []

    with path.open() as f:
        for line in f:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])

    return ids


summary = []
all_predictions = []

for sample, details in samples.items():

    primary, alternative, prefix, n_primary, n_alt = details

    for strategy, directory, galaxy, assembly_size in [
        ("Primary", root, primary, n_primary),
        ("Alternative", root / "Schudoma",
         alternative, n_alt)
    ]:

        rows = read_predictions(directory, galaxy)

        ids = {
            row["SequenceName"] for row in rows
        }

        classes = Counter(
            row["class"] for row in rows
        )

        completeness = Counter(
            row["complete"] for row in rows
        )

        print("\n", sample, strategy, sep=" ")

        print("Prediction records:", len(rows))
        print("Distinct transcript IDs:", len(ids))
        print("Classes:", dict(classes))
        print("Completeness:", dict(completeness))

        nbarc = [
            row["NB-ARC"] for row in rows
            if row["NB-ARC"] not in ("", "N/A")
        ]

        complete_ids = {
            row["SequenceName"]
            for row in rows
            if row["complete"] == "complete"
        }

        print("Records with NB-ARC:", len(nbarc))
        print("Distinct NB-ARC sequences:", len(set(nbarc)))

        record = {
            "Sample": sample,
            "Assembly": strategy,
            "AssemblyTranscripts": assembly_size,
            "PredictionRecords": len(rows),
            "DistinctTranscriptIDs": len(ids),
            "TNL": classes["TNL"],
            "CNL": classes["CNL"],
            "Unclassified": classes["N/A"],
            "OtherClasses": sum(
                n for c, n in classes.items()
                if c not in ("TNL", "CNL", "N/A")
            ),
            "Complete": completeness["complete"],
            "Partial": completeness["partial"],
            "CompleteTNL": sum(
                row["class"] == "TNL"
                and row["complete"] == "complete"
                for row in rows
            ),
            "CompleteCNL": sum(
                row["class"] == "CNL"
                and row["complete"] == "complete"
                for row in rows
            ),
            "WithNBARC": len(nbarc),
            "DistinctNBARC": len(set(nbarc)),
            "TwoNLRSignal": sum(
                row["2-NBLRR-Signal"].lower() == "true"
                for row in rows
            ),
            "CandidateTranscriptsPer1000": round(
                1000 * len(ids) / assembly_size, 3
            ),
            "HistoricalFASTARecords": "",
            "FASTAIDsMatchingPredictions": "",
            "PredictionIDsMissingFromFASTA": "",
            "FASTAIDsMissingFromPredictions": "",
            "CompletePredictionIDsInFASTA": ""
        }

        if strategy == "Alternative":

            fasta = directory / f"{prefix}.NLRcontigs.fasta"

            fasta_records = read_fasta_ids(fasta)
            fasta_ids = set(fasta_records)

            print("Historical FASTA records:",
                  len(fasta_records))

            print("Matching IDs:", len(ids & fasta_ids))

            print("Predictions missing from FASTA:",
                  len(ids - fasta_ids))

            print("FASTA IDs absent from predictions:",
                  len(fasta_ids - ids))

            print("Complete predictions in FASTA:",
                  len(complete_ids & fasta_ids),
                  "of", len(complete_ids))

            record.update({
                "HistoricalFASTARecords": len(fasta_records),
                "FASTAIDsMatchingPredictions":
                    len(ids & fasta_ids),
                "PredictionIDsMissingFromFASTA":
                    len(ids - fasta_ids),
                "FASTAIDsMissingFromPredictions":
                    len(fasta_ids - ids),
                "CompletePredictionIDsInFASTA":
                    len(complete_ids & fasta_ids)
            })

        summary.append(record)

        for row in rows:
            all_predictions.append({
                "Sample": sample,
                "Assembly": strategy,
                **row
            })


def write_table(filename, rows):

    path = outdir / filename

    with path.open("w") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)

    print("\nOutput:", path)


print("\nSUMMARY TABLE")

fields = [
    "Sample", "Assembly",
    "PredictionRecords", "DistinctTranscriptIDs",
    "TNL", "CNL", "Unclassified",
    "Complete", "Partial",
    "CompleteTNL", "CompleteCNL",
    "WithNBARC", "DistinctNBARC"
]

print("\t".join(fields))

for row in summary:
    print("\t".join(str(row[x]) for x in fields))

write_table("NLR_prediction_summary.tsv", summary)

write_table("NLR_predictions_all.tsv", all_predictions)

print("\nNLR prediction summarisation completed.")

