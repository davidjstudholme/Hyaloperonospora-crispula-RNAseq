
import csv
import re
from pathlib import Path
from collections import defaultdict, Counter

outdir = Path("retrospective_analysis")

large = Path(
    "Hpc_AVR_R/RgeneBlast/Rgene.HpcReseda.ORFs.tab"
)

small = Path(
    "01_RNAseq/05_ORFscan/Rgene.ORFS.tab"
)

reference = Path(
    "01_RNAseq/04_Mapping/againstORFs/uniORFsummaryQuery.csv"
)

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]


def read_table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sequence(row):
    return row["Sequence"].strip().upper()


def query_id(row):
    return row["Hit to Query"].split()[0]


rows = read_table(large)
small_rows = read_table(small)

assert len(rows) == 228
assert len(small_rows) == 5

small_sequences = {
    sequence(r) for r in small_rows
}

orf_mapping = defaultdict(set)
catalogue_sequences = defaultdict(set)

with reference.open() as f:
    for row in csv.DictReader(f):
        seq = sequence(row)
        orf_id = row["orfID"]

        orf_mapping[seq].add(orf_id)
        catalogue_sequences[orf_id].add(seq)

assert len(catalogue_sequences) == 22428

assert all(
    len(s) == 1
    for s in catalogue_sequences.values()
)

# Collect sequence provenance

provenance = defaultdict(list)

for row in rows:

    seq = sequence(row)

    assert len(seq) == int(row["ORF length"])

    provenance[seq].append(row)

assert len(provenance) == 95

assert small_sequences <= set(provenance)

# Compare terminal stop status and catalogue membership

with_stop = {
    seq for seq, records in provenance.items()
    if any(
        r["STOP codon?"] == "YES"
        for r in records
    )
}

in_catalogue = set(provenance) & set(orf_mapping)

print("VALIDATION")
print("Prediction records:", len(rows))
print("Distinct sequences:", len(provenance))
print("Distinct sequences with reported stop:", len(with_stop))
print("Distinct sequences in ORF catalogue:", len(in_catalogue))

print("Stop-containing sequences absent from catalogue:",
      len(with_stop - in_catalogue))

print("Sequences in catalogue without reported stop:",
      len(in_catalogue - with_stop))

print("Exact agreement:",
      with_stop == in_catalogue)

# Check actual nucleotide sequences

terminal_stops = {"TAA", "TAG", "TGA"}

discordant = [
    row for row in rows
    if (
        sequence(row)[-3:] in terminal_stops
    ) != (
        row["STOP codon?"] == "YES"
    )
]

print("Terminal stop status discrepancies:",
      len(discordant))

# Assign retrospective identifiers

sequence_ids = {
    seq: f"ImmuneORF_{i:03d}"
    for i, seq in enumerate(sorted(provenance), 1)
}

# Write non-redundant nucleotide FASTA

outfile = outdir / "immunity_ORFs_unique.fasta"

with outfile.open("w") as f:

    for seq, uid in sequence_ids.items():

        f.write(f">{uid}\n")

        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")

print("\nOutput:", outfile)

# Write record-level annotation

outfile = outdir / "immunity_ORF_mapping.tsv"

with outfile.open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "ImmuneORF_ID",
        "Sample",
        "OriginalTranscriptID",
        "ReferenceQueryID",
        "ReferenceDescription",
        "ORFLength",
        "HistoricalStopStatus",
        "HistoricalORFCatalogueIDs",
        "PresentInSmallCollection",
        "OriginalHitDescription"
    ])

    for seq, records in provenance.items():

        for row in records:

            transcript = row["Hit ID"].split()[0]
            sample = transcript.split("_")[0]

            assert sample in samples

            writer.writerow([
                sequence_ids[seq],
                sample,
                transcript,
                query_id(row),
                row["Hit to Query"],
                len(seq),
                row["STOP codon?"],
                ";".join(sorted(orf_mapping.get(seq, set()))),
                int(seq in small_sequences),
                row["Hit ID"]
            ])

print("Output:", outfile)

# Write sequence-level summary

outfile = outdir / "immunity_ORF_unique_summary.tsv"

distribution = Counter()
group_distribution = Counter()

with outfile.open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "ImmuneORF_ID",
        "Length",
        "PredictionRecords",
        "ReferenceQueryIDs",
        "HistoricalStopStatus",
        "ORFCatalogueIDs",
        "PresentInSmallCollection",
        *[s + "_present" for s in samples],
        "NumberOfSamples",
        "GroupRepresentation"
    ])

    for seq, records in provenance.items():

        present = {
            row["Hit ID"].split("_")[0]
            for row in records
        }

        queries = sorted({
            query_id(row) for row in records
        })

        stop_status = sorted({
            row["STOP codon?"] for row in records
        })

        if present <= set(samples[:3]):
            group = "Infected_only"

        elif present <= set(samples[3:]):
            group = "Uninfected_only"

        else:
            group = "Both_groups"

        distribution[len(present)] += 1
        group_distribution[group] += 1

        writer.writerow([
            sequence_ids[seq],
            len(seq),
            len(records),
            ";".join(queries),
            ";".join(stop_status),
            ";".join(sorted(orf_mapping.get(seq, set()))),
            int(seq in small_sequences),
            *[int(s in present) for s in samples],
            len(present),
            group
        ])

print("Output:", outfile)

# Summarise multiple reference associations

multi_query = sum(
    len({query_id(r) for r in records}) > 1
    for records in provenance.values()
)

print("\nREFERENCE ASSOCIATIONS")
print("Sequences associated with multiple queries:",
      multi_query)

print("\nSAMPLE REPRESENTATION")

for n in range(1, 7):
    print(n, distribution[n], sep="\t")

print("\nINFECTION GROUP REPRESENTATION")

for group, n in sorted(group_distribution.items()):
    print(group, n, sep="\t")

print("\nPER-SAMPLE SUMMARY")
print("Sample\tRecords\tUniqueSequences\tUniqueWithStop")

for sample in samples:

    records = [
        r for r in rows
        if r["Hit ID"].split("_")[0] == sample
    ]

    print(
        sample,
        len(records),
        len({sequence(r) for r in records}),
        len({
            sequence(r) for r in records
            if r["STOP codon?"] == "YES"
        }),
        sep="\t"
    )

print("\nIntegration completed.")


