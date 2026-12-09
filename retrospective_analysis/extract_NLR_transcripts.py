
import csv
from pathlib import Path
from collections import defaultdict

root = Path("01_RNAseq/00_Assembly")
outdir = Path("retrospective_analysis")

fastadir = outdir / "NLR_candidate_transcripts"
fastadir.mkdir(exist_ok=True)

assemblies = {
    "H21": ("194", "248"),
    "H31": ("316", "249"),
    "H42": ("318", "250"),
    "R13": ("320", "251"),
    "R21": ("322", "252"),
    "R31": ("163", "253")
}

# Read historical predictions

with (outdir / "NLR_predictions_all.tsv").open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

assert len(rows) == 2882

predictions = defaultdict(list)

for row in rows:
    key = (
        row["Sample"],
        row["Assembly"],
        row["SequenceName"]
    )
    predictions[key].append(row)


# Identify complete predictions with no internal
# stops in the extracted NB-ARC sequence

def high_confidence(row):

    seq = row["NB-ARC"].strip()

    return (
        row["complete"] == "complete"
        and seq not in ("", "N/A")
        and "*" not in seq.rstrip("*")
    )


# Read FASTA records without requiring Biopython

def read_fasta(path):

    header = None
    sequence = []

    with path.open() as f:

        for line in f:

            line = line.strip()

            if line.startswith(">"):

                if header is not None:
                    yield header, "".join(sequence)

                header = line[1:]
                sequence = []

            elif line:
                sequence.append(line)

        if header is not None:
            yield header, "".join(sequence)


def write_fasta_record(handle, header, seq):

    handle.write(f">{header}\n")

    for i in range(0, len(seq), 60):
        handle.write(seq[i:i + 60] + "\n")


summary = []
mapping = []

print(
    "Sample\tAssembly\tGalaxyID\t"
    "Requested\tRecovered\tMissing\t"
    "CompleteNoInternalStops"
)

for sample, galaxy_ids in assemblies.items():

    for strategy, galaxy_id in zip(
        ["Primary", "Alternative"],
        galaxy_ids
    ):

        if strategy == "Primary":

            files = list(
                root.glob(f"Galaxy{galaxy_id}-*.fasta")
            )

        else:

            files = list(
                (root / "Schudoma").glob(
                    f"*Galaxy{galaxy_id}-*.fasta"
                )
            )

        assert len(files) == 1, files

        source = files[0]

        wanted = {
            uid for s, a, uid in predictions
            if s == sample and a == strategy
        }

        complete = {
            uid for uid in wanted
            if any(
                high_confidence(row)
                for row in predictions[
                    sample, strategy, uid
                ]
            )
        }

        recovered = {}

        for header, seq in read_fasta(source):

            uid = header.split()[0]

            if uid not in wanted:
                continue

            assert uid not in recovered, uid

            recovered[uid] = (header, seq)

        missing = wanted - set(recovered)

        print(
            sample, strategy, galaxy_id,
            len(wanted),
            len(recovered),
            len(missing),
            len(complete & set(recovered)),
            sep="\t"
        )

        if missing:

            print("Missing identifiers:")
            for uid in sorted(missing)[:10]:
                print(uid)

            raise RuntimeError(
                "Prediction identifiers not found "
                "in source assembly"
            )

        prefix = f"{sample}_{strategy}"

        allfile = fastadir / (
            prefix + "_NLR_candidates.fasta"
        )

        completefile = fastadir / (
            prefix + "_NLR_complete_no_internal_stops.fasta"
        )

        with allfile.open("w") as fa, \
             completefile.open("w") as fc:

            for uid, (header, seq) in recovered.items():

                new_id = f"{prefix}_{uid}"

                new_header = (
                    f"{new_id} "
                    f"original_id={uid} "
                    f"assembly=Galaxy{galaxy_id}"
                )

                write_fasta_record(
                    fa, new_header, seq
                )

                if uid in complete:

                    write_fasta_record(
                        fc, new_header, seq
                    )

                mapping.append({
                    "TranscriptID": new_id,
                    "OriginalTranscriptID": uid,
                    "Sample": sample,
                    "Assembly": strategy,
                    "GalaxyID": galaxy_id,
                    "SourceFASTA": str(source),
                    "OriginalHeader": header,
                    "Length": len(seq),
                    "PredictionRecords": len(
                        predictions[
                            sample, strategy, uid
                        ]
                    ),
                    "CompleteNoInternalStops":
                        int(uid in complete)
                })

        summary.append({
            "Sample": sample,
            "Assembly": strategy,
            "GalaxyID": galaxy_id,
            "RequestedTranscripts": len(wanted),
            "RecoveredTranscripts": len(recovered),
            "MissingTranscripts": len(missing),
            "CompleteNoInternalStops": len(complete)
        })


def write_table(filename, records):

    path = outdir / filename

    with path.open("w") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(records[0]),
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(records)

    print("Output:", path)


write_table(
    "NLR_transcript_extraction_summary.tsv",
    summary
)

write_table(
    "NLR_transcript_mapping.tsv",
    mapping
)

print("\nTOTALS")

print(
    "Extracted transcript records:",
    sum(r["RecoveredTranscripts"] for r in summary)
)

print(
    "Complete predictions without internal NB-ARC stops:",
    sum(r["CompleteNoInternalStops"] for r in summary)
)

print(
    "Missing transcripts:",
    sum(r["MissingTranscripts"] for r in summary)
)

print("\nFASTA directory:", fastadir)
print("Extraction and validation completed.")

