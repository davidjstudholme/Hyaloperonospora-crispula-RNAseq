#!/usr/bin/env python3
"""Build and verify a PRE-RELEASE package from a curated manifest.
Run with Python >=3.11. No third-party packages required.
"""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path, PurePosixPath
import shutil
import tarfile
from collections import defaultdict
import tempfile

ARCHIVES = {
    '01_transcriptome_assemblies.tar.gz': {'assemblies'},
    '02_historical_analyses.tar.gz': {'BAK1_EFR', 'NLR', 'ORF', 'effectors', 'expression', 'immunity', 'reference_review'},
    '03_retrospective_analyses.tar.gz': {'retrospective', 'scripts', 'software'},
    '04_publication_figures.tar.gz': {'figures'},
    '05_historical_BLAST_outputs.tar.gz': {'historical_BLAST'},
}
DIRECT = {'documentation'}
CONTROL = {'MANIFEST.tsv', 'CHECKSUMS.sha256'}
READ_SUFFIXES = ('.fastq', '.fq', '.sra', '.fastq.gz', '.fq.gz', '.fastq.bz2', '.fq.bz2', '.fastq.xz', '.fq.xz', '.fastq.zst', '.fq.zst')


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path.home() / 'Zenodo_staging/Hp_crispula')
    parser.add_argument('--output', type=Path, default=Path.home() / 'Zenodo_packages/Hp_crispula_draft')
    args = parser.parse_args()
    root = args.source.resolve(strict=True)
    output = args.output.resolve()
    require(root != output and root not in output.parents and output not in root.parents, 'Source and output must be separate directories')
    require(not output.exists(), f'Output already exists: {output}; choose a new --output path')
    with (root / 'MANIFEST.tsv').open(newline='', encoding='utf-8') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    require(rows and {'Path', 'SizeBytes', 'SHA256', 'Group'} <= set(rows[0]), 'Invalid manifest')
    by_path = {r['Path']: r for r in rows}
    require(len(by_path) == len(rows), 'Duplicate manifest paths')
    groups = {g: name for name, members in ARCHIVES.items() for g in members}
    buckets = defaultdict(list)
    direct = []
    for name, row in sorted(by_path.items()):
        rel = PurePosixPath(name)
        require(not rel.is_absolute() and '..' not in rel.parts and rel.as_posix() == name and name not in CONTROL and '\n' not in name and '\r' not in name, f'Unsafe path: {name}')
        require(not name.lower().endswith(READ_SUFFIXES), f'Raw reads prohibited: {name}')
        p = root / name
        require(p.is_file() and not p.is_symlink() and p.resolve().is_relative_to(root) and not any(q.is_symlink() for q in p.parents if q != root and root in q.parents), f'Missing or unsafe source: {name}')
        require(p.stat().st_size == int(row['SizeBytes']) > 0, f'Size mismatch: {name}')
        require(digest(p) == row['SHA256'], f'Checksum mismatch: {name}')
        group = row['Group']
        if group in DIRECT:
            require(len(rel.parts) == 1, f'Documentation must be a root-level file: {name}')
            direct.append(name)
        else:
            require(group in groups, f'Unrecognised group: {group}')
            buckets[groups[group]].append(name)
    actual = {p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file() and p.name != '.DS_Store'}
    require(actual == set(by_path) | CONTROL, f'Inventory differs: extra={sorted(actual-set(by_path)-CONTROL)}, missing={sorted((set(by_path)|CONTROL)-actual)}')
    expected = {name: row['SHA256'] for name, row in by_path.items()}
    expected['MANIFEST.tsv'] = digest(root / 'MANIFEST.tsv')
    checks = {}
    for line in (root / 'CHECKSUMS.sha256').read_text(encoding='utf-8').splitlines():
        h, name = line.split('  ', 1)
        require(name not in checks, f'Duplicate checksum entry: {name}')
        checks[name] = h
    require(checks == expected, 'CHECKSUMS.sha256 does not agree with manifest')
    require(set(buckets) == set(ARCHIVES), 'One or more archive groups empty')
    print(f'Preflight passed: {len(rows)} payload files', flush=True)
    print('PRE-RELEASE ONLY: reference redistribution and remaining R tests pending.', flush=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.packaging-', dir=output.parent) as tmp:
        work = Path(tmp) / 'package'
        work.mkdir()
        for archive in ARCHIVES:
            names = sorted(buckets[archive])
            target = work / archive
            print(f'Building {archive}: {len(names)} files', flush=True)
            with target.open('wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, compresslevel=6, mtime=0) as gz, tarfile.open(fileobj=gz, mode='w|', format=tarfile.PAX_FORMAT) as tar:
                for name in names:
                    info = tarfile.TarInfo(name)
                    info.size = int(by_path[name]['SizeBytes'])
                    info.mode = 0o755 if Path(name).suffix in {'.py', '.pl', '.sh', '.R'} else 0o644
                    info.mtime = 0
                    with (root / name).open('rb') as handle:
                        tar.addfile(info, handle)
            seen = set()
            with tarfile.open(target, 'r|gz') as tar:
                for member in tar:
                    name = member.name
                    require(member.isfile() and name in names and name not in seen, f'Unexpected archive member: {name}')
                    require(member.size == int(by_path[name]['SizeBytes']), f'Archived size mismatch: {name}')
                    with tar.extractfile(member) as handle:
                        require(hashlib.file_digest(handle, 'sha256').hexdigest() == expected[name], f'Archived checksum mismatch: {name}')
                    seen.add(name)
            require(seen == set(names), f'Missing archive members: {archive}')
            print(f'Verified {len(seen)} members; {target.stat().st_size:,} compressed bytes', flush=True)
        for name in sorted(set(direct) | CONTROL):
            shutil.copyfile(root / name, work / name)
            require(digest(work / name) == (expected[name] if name in expected else digest(root / name)), f'Document copy mismatch: {name}')
        # Recheck copied checksum list, including the manifest, against preflight.
        require((work / 'CHECKSUMS.sha256').read_text(encoding='utf-8') == (root / 'CHECKSUMS.sha256').read_text(encoding='utf-8'), 'Checksum list changed during packaging')
        require({line.split('  ',1)[1]: line.split('  ',1)[0] for line in (work / 'CHECKSUMS.sha256').read_text().splitlines()} == expected, 'Copied checksum list inconsistent')
        with (work / 'ARCHIVE_CHECKSUMS.sha256').open('w', encoding='utf-8') as handle:
            for p in sorted(work.iterdir()):
                if p.name != 'ARCHIVE_CHECKSUMS.sha256':
                    handle.write(f'{digest(p)}  {p.name}\n')
        require(not output.exists(), f'Output appeared during packaging: {output}')
        work.rename(output)
    print('\nPACKAGE SUMMARY (PRE-RELEASE)')
    for archive in ARCHIVES:
        print(f'{archive}\t{len(buckets[archive])}\t{(output/archive).stat().st_size}')
    print(f'Standalone payload documents: {len(direct)}')
    print(f'Total payload members verified: {sum(map(len, buckets.values())) + len(direct)}')
    print(f'Total package bytes: {sum(p.stat().st_size for p in output.iterdir())}')
    print(f'Output: {output}')
    print('Packaging completed successfully. Not approved for public release.')


if __name__ == '__main__':
    main()
