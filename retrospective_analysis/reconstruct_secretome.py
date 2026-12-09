
import csv
import re
from pathlib import Path
from collections import defaultdict, Counter

outdir = Path("retrospective_analysis")

original = Path(
    "01_RNAseq/08_SPanalysis/"
    "HpcReseda_pex_noTM_noMito_109453.fasta"
)

unique = Path(
    "Hpc_AVR_R/From_Joe/"
    "HpcReseda_pex_noTM_noMito_109453.Unique.fasta"
)

wy_candidates = Path(
    "Hpc_AVR_R/WYcandidates/"
    "HpcReseda_pex_noTM_noMito_109453.WYsps.fasta"
)

wy_hits = Path(
    "01_RNAseq/08_SPanalysis/"
    "HpcReseda_pex_noTM_noMito_109453_hmmsearch_WY-fold_output2.txt"
)

samples = ["H21", "H31", "H42", "R13", "R21", "R31"]
infected = set(samples[:3])
uninfected = set(samples[3:])


def read_fasta(path):
    header = None
    parts = []

    with path.open() as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)

                header = line[1:]
                parts = []

            else:
                parts.append(line)

    if header is not None:
        yield header, "".join(parts)


# Read the historical non-redundant FASTA

unique_by_id = {}
unique_by_seq = {}

for header, seq in read_fasta(unique):
    uid = header.split()[0]

    assert uid not in unique_by_id
    assert seq not in unique_by_seq

    unique_by_id[uid] = seq
    unique_by_seq[seq] = uid

print("Unique secretome sequences:", len(unique_by_id))

assert len(unique_by_id) == 24382


# Read the historical WY candidate FASTA

historical_wy = set()

for header, seq in read_fasta(wy_candidates):
    uid = header.split()[0]

    assert uid in unique_by_id
    if uid == "SP.orfID_8710":
        assert unique_by_id[uid] == "MRTLTDL" + seq
        print("Verified historical N-terminal truncation:", uid)
    else:
        assert unique_by_id[uid] == seq
    assert uid not in historical_wy

    historical_wy.add(uid)

print("Historical WY candidates:", len(historical_wy))

assert len(historical_wy) == 37


# Read processed historical HMMER hits

hits = {}

with wy_hits.open() as f:
    header = next(f).split()

    assert header[8] == "ID"

    for line in f:
        fields = line.split()

        if not fields:
            continue

        assert len(fields) >= 9

        oid = fields[8]

        assert oid not in hits

        hits[oid] = {
            "FullSequenceEvalue": float(fields[0]),
            "BestDomainEvalue": float(fields[3]),
            "FullSequenceScore": float(fields[1])
        }

print("Processed WY hit records:", len(hits))


# Map all original sequences to unique peptide IDs

records = []
origins = defaultdict(Counter)
wy_by_unique = defaultdict(list)
first_occurrence = {}
seen = set()

for header, seq in read_fasta(original):

    oid = header.split()[0]

    assert oid not in seen
    seen.add(oid)

    assert seq in unique_by_seq, (
        "Unmatched original peptide: " + oid
    )

    uid = unique_by_seq[seq]

    sample = oid.split("_")[0]

    assert sample in samples

    contig = oid.rsplit("_pep_", 1)[0]

    match = re.search(
        r"_pep_([FR])(\d+)$", oid
    )

    assert match is not None

    orientation = match.group(1)
    peptide_number = match.group(2)

    coords = re.search(
        r"\[(\d+)\s*-\s*(\d+)\]", header
    )

    start = coords.group(1) if coords else ""
    end = coords.group(2) if coords else ""

    origins[uid][sample] += 1

    first_occurrence.setdefault(uid, oid)

    if oid in hits:
        wy_by_unique[uid].append(hits[oid])

    records.append([
        oid,
        uid,
        sample,
        contig,
        orientation,
        peptide_number,
        start,
        end,
        int(oid in hits),
        header
    ])


# Validation

assert len(records) == 109453
assert set(origins) == set(unique_by_id)
assert set(hits).issubset(seen)

print("\nSEQUENCE MAPPING")
print("Original records:", len(records))
print("Successfully mapped records:", len(records))
print("Represented unique sequences:", len(origins))
print("Unmatched WY hit IDs:", len(set(hits) - seen))


# Compare the historical WY selection with mapping by sequence

mapped_wy = set(wy_by_unique)

first_hit_wy = {
    uid for uid, oid in first_occurrence.items()
    if oid in hits
}

print("\nWY CANDIDATE VALIDATION")
print("Historical candidates:", len(historical_wy))
print("Unique peptides represented by HMM hits:", len(mapped_wy))
print("First-occurrence candidates:", len(first_hit_wy))
print("Shared:", len(historical_wy & mapped_wy))
print("Historical only:", len(historical_wy - mapped_wy))
print("Sequence-mapping only:", len(mapped_wy - historical_wy))
print("First-occurrence selection matches historical:",
      first_hit_wy == historical_wy)

for uid in sorted(mapped_wy - historical_wy):
    print("Additional candidate:", uid)


# Summarise sample representation

def summarise(label, ids):

    print("\n" + label)
    print("Sample\tRecords\tUnique_peptides")

    for sample in samples:
        n_records = sum(
            origins[uid][sample] for uid in ids
        )

        n_unique = sum(
            origins[uid][sample] > 0 for uid in ids
        )

        print(sample, n_records, n_unique, sep="\t")

    categories = Counter()
    distribution = Counter()

    for uid in ids:

        present = set(origins[uid])

        distribution[len(present)] += 1

        if present <= infected:
            categories["Infected_only"] += 1

        elif present <= uninfected:
            categories["Uninfected_only"] += 1

        else:
            categories["Both_groups"] += 1

    print("\nGroup representation")

    for category in [
        "Infected_only",
        "Uninfected_only",
        "Both_groups"
    ]:
        print(category, categories[category], sep="\t")

    print("\nNumber of samples represented")

    for n in range(1, 7):
        print(n, distribution[n], sep="\t")


summarise(
    "COMPLETE NON-REDUNDANT SECRETOME",
    set(unique_by_id)
)

summarise(
    "HISTORICAL WY CANDIDATES",
    historical_wy
)


# Write complete original-to-unique peptide mapping

outfile = outdir / "secretome_peptide_mapping.tsv"

with outfile.open("w") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "OriginalPeptideID",
        "UniquePeptideID",
        "Sample",
        "ContigID",
        "Orientation",
        "PeptideNumber",
        "Start",
        "End",
        "HistoricalWYHit",
        "OriginalHeader"
    ])

    writer.writerows(records)

print("\nOutput:", outfile)


# Write sample representation and HMMER annotation

def write_summary(filename, ids):

    outfile = outdir / filename

    with outfile.open("w") as f:

        writer = csv.writer(
            f, delimiter="\t", lineterminator="\n"
        )

        writer.writerow([
            "UniquePeptideID",
            "Length",
            "OriginalRecords",
            *[s + "_present" for s in samples],
            *[s + "_records" for s in samples],
            "NumberOfSamples",
            "GroupRepresentation",
            "HistoricalWYCandidate",
            "WYHitRecords",
            "BestFullSequenceEvalue",
            "BestDomainEvalue"
        ])

        for uid in sorted(
            ids, key=lambda x: int(x.split("_")[-1])
        ):

            present = set(origins[uid])

            if present <= infected:
                group = "Infected_only"

            elif present <= uninfected:
                group = "Uninfected_only"

            else:
                group = "Both_groups"

            evidence = wy_by_unique.get(uid, [])

            full_e = min(
                (h["FullSequenceEvalue"] for h in evidence),
                default=""
            )

            domain_e = min(
                (h["BestDomainEvalue"] for h in evidence),
                default=""
            )

            writer.writerow([
                uid,
                len(unique_by_id[uid].rstrip("*")),
                sum(origins[uid].values()),
                *[int(s in present) for s in samples],
                *[origins[uid][s] for s in samples],
                len(present),
                group,
                int(uid in historical_wy),
                len(evidence),
                full_e,
                domain_e
            ])

    print("Output:", outfile)


write_summary(
    "secretome_unique_summary.tsv",
    set(unique_by_id)
)

write_summary(
    "WY_candidates_summary.tsv",
    historical_wy
)

write_summary(
    "WY_all_mapped_hits_summary.tsv",
    mapped_wy
)

print("\nSecretome reconstruction completed.")

