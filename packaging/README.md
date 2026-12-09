# Data resource preparation and packaging

This directory contains scripts and metadata used in the
curation and packaging of the Zenodo data resource.

## Current packaging tools

- `build_manifest.py`: generates the descriptive file
  manifest and SHA-256 checksum register.
- `file_descriptions.tsv`: curated descriptions and
  provenance classifications for the deposited files.
- `build_zenodo_archives.py`: builds and verifies the
  compressed deposition archives from the curated resource.

These tools require access to the full staged data resource,
which is not included in this GitHub repository.

## Historical staging procedure

`assemble_zenodo_resource.py` is retained as a provenance
record of the initial selection and copying of files from
the recovered historical project.

It depends on the original project directory structure
and historical selection table. It predates subsequent
additions and revisions to the curated resource and is
not intended to reconstruct the final deposition.

## Safety

The curated data resource should be preserved independently
of this repository. Packaging operations should use a new
output directory and should not overwrite the original
research data or validated staging resource.
