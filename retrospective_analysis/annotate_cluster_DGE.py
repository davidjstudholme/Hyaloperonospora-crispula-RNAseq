
import csv
from pathlib import Path
from collections import defaultdict

outdir = Path("retrospective_analysis")

source = Path(
    "01_RNAseq/04_Mapping/againstORFs/uniORFsummaryQuery.csv"
)

# Retrieve all historical reference protein associations
hits = defaultdict(set)

with source.open() as f:
    for row in csv.DictReader(f):
        orf = row["orfID"]
        hit = row["Hit.to.Query"].strip()

        if hit and hit != "NA":
            hits[orf].add(hit)

# Retrieve aggregated raw counts
with (outdir / "cluster_counts.tsv").open() as f:
    counts = {
        row["clusterID"]: row
        for row in csv.DictReader(f, delimiter="\t")
    }

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]

# Annotate the differential expression results
for suffix in ["all", "significant", "higher", "lower"]:

    infile = outdir / f"cluster_DGE_{suffix}.tsv"
    outfile = outdir / f"cluster_DGE_{suffix}_annotated.tsv"

    n = 0
    unannotated = 0

    with infile.open() as fin, outfile.open("w") as fout:

        reader = csv.DictReader(fin, delimiter="\t")

        fields = reader.fieldnames + samples + [
            "NumberOfReferenceProteins",
            "ReferenceProteins"
        ]

        writer = csv.DictWriter(
            fout,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()

        for row in reader:

            cid = row["clusterID"]
            members = row["Members"].split(";")

            assert len(members) == int(row["NumberOfORFs"])

            references = set()

            for orf in members:
                references.update(hits.get(orf, set()))

            for sample in samples:
                row[sample] = counts[cid][sample]

            row["NumberOfReferenceProteins"] = len(references)

            row["ReferenceProteins"] = "; ".join(
                sorted(references)
            )

            writer.writerow(row)

            n += 1

            if not references:
                unannotated += 1

    print(outfile)
    print("  Clusters:", n)
    print("  Without reference associations:", unannotated)

