# Private pre-release checkpoint

12 December 2026. This document is for internal project continuity, not authorization to publish. The repository remains private and the existing licensing and release conditions apply.

## Cross-check of retained summary records

The six rows of [SRA_accessions.tsv](SRA_accessions.tsv) give the following group totals. These are library read-pair counts, not numbers of independent biological replicates.

| Condition | Libraries | Raw read pairs | Trimmed read pairs | Retained (%) |
| --- | ---: | ---: | ---: | ---: |
| Infected | 3 | 187409908 | 177902934 | 94.93 |
| Uninfected | 3 | 162777811 | 155450014 | 95.50 |
| Total | 6 | 350187719 | 333352948 | 95.19 |

The raw total agrees with the README. The 421 data rows in [MANIFEST.tsv](MANIFEST.tsv) also agree with its stated staged payload count. The manifest describes the staged resource rather than all files in this Git repository. No payload checksums were recalculated in this documentation review.

![Library accounting](docs/figures/library-accounting.svg)

The [validation report](VALIDATION.md) documents author-performed reruns of 29 retrospective scripts, 93 byte-identical regenerated outputs and three content-equivalent aggregation tables. This is not a new independent replication. Figure 5 was subsequently amended, as described in the validation report. The earlier 414-file trial archive must not be confused with the revised 421-file manifest.

## Remaining release gates

| Gate | Status recorded in repository | Next evidence needed |
| --- | --- | --- |
| Sample provenance | Six libraries; independence not established | Confirm available experimental design records and retain caveats |
| Taxonomic designation | Working organism name | Reconcile archive designation with manuscript |
| Manuscript and citation | Reserved manuscript and dataset DOIs | Confirm authorship, citation and final metadata |
| Rights and permissions | Pending | Record approvals privately; review third-party scope |
| Final packaging | Earlier trial validated | Rebuild revised release and verify extraction and checksums after approval |
| Public release | Not authorized | Confirm approval before changing visibility or publishing deposits |

See [LICENSING.md](LICENSING.md), [REFERENCE_DATA.md](REFERENCE_DATA.md), [VALIDATION.md](VALIDATION.md), [DATA_RESOURCE_GUIDE.md](DATA_RESOURCE_GUIDE.md) and [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for authoritative detail. This checkpoint does not change licensing, visibility, reserved DOI status, scientific conclusions or any analytical file.

## Resuming work

Begin by checking the existing local staging resource and manuscript status against these gates. Do not duplicate the historical analyses or treat the previously validated trial archive as the final release. No new computational analysis, public record retrieval, archive construction or permission verification was performed here.
