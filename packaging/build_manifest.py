from pathlib import Path
import csv
import hashlib
import sys
from collections import Counter

root = Path.cwd()

if len(sys.argv) != 2:
    sys.exit("Usage: python3 build_manifest.py file_descriptions.tsv")

description_file = Path(sys.argv[1])

with description_file.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

descriptions = {row["Path"]: row for row in rows}

if len(descriptions) != len(rows):
    sys.exit("ERROR: Duplicate paths in descriptions.")

excluded = {
    "MANIFEST.tsv",
    "CHECKSUMS.sha256",
}

files = {
    p.relative_to(root).as_posix(): p
    for p in root.rglob("*")
    if p.is_file()
    and p.name != ".DS_Store"
    and p.relative_to(root).as_posix() not in excluded
}

missing = set(descriptions) - set(files)
undescribed = set(files) - set(descriptions)
empty = [name for name, p in files.items()
         if p.stat().st_size == 0]

for label, problems in [
    ("Missing files", missing),
    ("Undescribed files", undescribed),
    ("Empty files", empty)
]:
    if problems:
        print(label + ":")
        for name in sorted(problems):
            print("  " + name)

if missing or undescribed or empty:
    sys.exit("ERROR: Manifest validation failed.")

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

manifest = root / "MANIFEST.tsv"
checksums = root / "CHECKSUMS.sha256"

fields = [
    "Path",
    "SizeBytes",
    "SHA256",
    "Group",
    "Provenance",
    "Description"
]

records = []
groups = Counter()

for name in sorted(files):
    p = files[name]
    d = descriptions[name]

    record = {
        "Path": name,
        "SizeBytes": p.stat().st_size,
        "SHA256": sha256(p),
        "Group": d["Group"],
        "Provenance": d["Provenance"],
        "Description": d["Description"]
    }

    records.append(record)
    groups[d["Group"]] += 1

with manifest.open("w") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(records)

with checksums.open("w") as f:
    for row in records:
        f.write(f'{row["SHA256"]}  {row["Path"]}\n')

    f.write(f"{sha256(manifest)}  MANIFEST.tsv\n")

print("Described payload files:", len(records))
print("Payload bytes:", sum(r["SizeBytes"] for r in records))

for group, count in sorted(groups.items()):
    print(group, count, sep="\t")

print("MANIFEST.tsv and CHECKSUMS.sha256 updated.")
