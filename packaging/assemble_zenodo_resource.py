
from pathlib import Path
import csv
import hashlib
import shutil
from collections import Counter, defaultdict

source = Path.cwd().resolve()

destination = (
    Path.home()
    / "Zenodo_staging"
    / "Hp_crispula"
)

selection = source / "proposed_deposition_selection.tsv"

assert selection.is_file(), selection

# Prevent accidental copying into the original project.

assert destination.resolve() != source
assert source not in destination.resolve().parents

# Read the proposed selection.

with selection.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

assert len(rows) == 402

# Add documentation generated after the original inventory.

additional = [
    "retrospective_analysis/python_conda_packages.txt",
    "retrospective_analysis/python_pip_freeze.txt",
    "retrospective_analysis/ORFs_98id_100cov_cluster.reconstructed.tsv"
]

existing = {row["Path"] for row in rows}

for filename in additional:

    if filename not in existing:

        rows.append({
            "Path": filename,
            "InventorySizeBytes": "",
            "Group": "retrospective",
            "Status": "additional"
        })

assert len({r["Path"] for r in rows}) == len(rows)


def sha256(path):

    digest = hashlib.sha256()

    with path.open("rb") as f:

        for block in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            digest.update(block)

    return digest.hexdigest()


# Preliminary checks.

problems = []
changed = []
selected = []

print("PREFLIGHT VALIDATION")

for row in rows:

    relative = Path(row["Path"])
    lower = str(relative).lower()

    if relative.is_absolute() or ".." in relative.parts:
        problems.append(("Unsafe path", str(relative)))
        continue

    # Explicitly prohibit raw sequencing reads.

    if lower.endswith((
        ".fastq", ".fastq.gz",
        ".fq", ".fq.gz",
        ".fastq.bz2", ".fq.bz2",
        ".fastq.xz", ".fq.xz",
        ".sra"
    )):
        problems.append(("Raw reads", str(relative)))
        continue

    path = source / relative

    if not path.is_file():
        problems.append(("Missing", str(relative)))
        continue

    if not path.resolve().is_relative_to(source):
        problems.append(("External path", str(relative)))
        continue

    size = path.stat().st_size

    if size == 0:
        problems.append(("Empty", str(relative)))
        continue

    recorded_size = row.get("InventorySizeBytes", "")

    if recorded_size:

        if int(recorded_size) != size:

            changed.append((
                str(relative),
                recorded_size,
                size
            ))

    selected.append((row, relative, size))

print("Selected files:", len(selected))
print("Changed file sizes:", len(changed))
print("Problems:", len(problems))

for problem in problems:
    print(*problem, sep="\t")

if problems:
    raise SystemExit(
        "Preflight failed. No files copied."
    )

print("\nCHANGED FILE SIZES")

for record in changed:
    print(*record, sep="\t")

total_bytes = sum(size for _, _, size in selected)

print("\nTotal selected bytes:", total_bytes)
print("Total selected GB:", round(total_bytes / 1e9, 3))

# Avoid overwriting an existing staging resource.

if destination.exists():

    if any(destination.iterdir()):

        raise SystemExit(
            f"Staging directory is not empty: {destination}"
        )

destination.mkdir(parents=True, exist_ok=True)

# Copy and verify every selected file.

manifest = []
group_sizes = defaultdict(int)
group_counts = Counter()

for i, (row, relative, expected_size) in enumerate(
    selected, 1
):

    original = source / relative
    target = destination / relative

    target.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    print(
        f"[{i}/{len(selected)}] {relative}",
        flush=True
    )

    shutil.copy2(original, target)

    assert target.stat().st_size == expected_size
    assert original.stat().st_size == expected_size

    original_hash = sha256(original)
    copied_hash = sha256(target)

    assert original_hash == copied_hash, relative

    group = row["Group"]

    group_counts[group] += 1
    group_sizes[group] += expected_size

    manifest.append({
        "Path": relative.as_posix(),
        "SizeBytes": expected_size,
        "SHA256": copied_hash,
        "Group": group,
        "SelectionStatus": row["Status"]
    })

# Write preliminary staging manifest.

with (destination / "MANIFEST.tsv").open("w") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=[
            "Path",
            "SizeBytes",
            "SHA256",
            "Group",
            "SelectionStatus"
        ],
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()
    writer.writerows(manifest)

# Write SHA-256 checksum file.

with (destination / "CHECKSUMS.sha256").open("w") as f:

    for row in manifest:

        f.write(
            f'{row["SHA256"]}  {row["Path"]}\n'
        )

# Preserve the file-selection record.

shutil.copy2(
    selection,
    destination / selection.name
)

print("\nSTAGING SUMMARY")
print("Group\tFiles\tSizeMB")

for group in sorted(group_counts):

    print(
        group,
        group_counts[group],
        round(group_sizes[group] / 1e6, 2),
        sep="\t"
    )

print("\nFiles copied and verified:", len(manifest))
print("Total bytes:", total_bytes)
print("Destination:", destination)
print("Staging completed successfully.")

