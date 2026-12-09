# Proposed licensing and release permissions

**PRIVATE WORKING DRAFT — 9 December 2026. Not a grant of licence or authorisation to publish.**

Resource: RNA-seq resource for the *Hyaloperonospora crispula–Reseda luteola* pathosystem. Final author list, copyright holders, institutional approvals and citation are pending.

Reserved dataset DOI: [10.5281/zenodo.25011550](https://doi.org/10.5281/zenodo.25011550). Reserved companion manuscript DOI: [10.5281/zenodo.25011607](https://doi.org/10.5281/zenodo.25011607). Both records are unpublished; DOI resolution and public access are expected upon publication. The [companion GitHub repository](https://github.com/davidjstudholme/Hyaloperonospora-crispula-RNAseq) is currently private.

## Proposed allocation of licences

| Material | Proposed licence or treatment | Status |
|---|---|---|
| Study-generated historical datasets (2015) | CC BY 4.0, where authorised | Original investigators and applicable institutional rights holders to confirm |
| Retrospective study-generated data, tables and figures (2026) | CC BY 4.0 | Rights-holder approval pending; embedded third-party material excepted |
| Newly written analytical and packaging scripts | MIT | Confirm ownership and permission; inspect for incorporated third-party code |
| Historical Perl and R scripts | Existing licence if established; otherwise MIT only with express authorisation | Review headers and obtain permission from appropriate rights holders |
| Project documentation | CC BY 4.0 | Approval pending; third-party quotations and material excepted |
| Reference sequences and database-derived content | Retain applicable upstream terms | See REFERENCE_DATA.md; exact historical release identification and attribution remain open |
| Third-party figures, annotations, alignments, logs and mixed-content files | Retain original terms; assess components individually | Review before release; exclude or replace material where permission cannot be established |

Proposed standard licence texts: [MIT](https://opensource.org/license/mit) and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/legalcode). Do not add operative licence notices or invent copyright holders before approval. Neither licence is intended to override third-party terms. Raw reads are separately deposited at SRA (PRJNA1536984) and are outside this licensing proposal.

## Release approval checklist

- [ ] Confirm authority to release original research data and code with the original investigators and applicable institutional rights holders.
- [ ] Confirm that authorised retrospective code may be MIT-licensed and authorised research data, documentation and figures may be CC BY 4.0-licensed.
- [ ] Review historical source code headers, third-party dependencies and any reused code; retain existing notices.
- [ ] Resolve public-release provenance and attribution for reference proteomes; record exact accessions, source publications and applicable terms for remaining references.
- [ ] Review mixed-content files, historical images, logs, environment inventories and the selection record for private details, copyright and redistribution restrictions.
- [ ] Record written permissions privately; do not publish correspondence or administrative records.
- [ ] Confirm authorship, contributions, funding, citation and institutional requirements.
- [ ] Exclude unresolved material from the public release, with retrieval instructions and explicit reproducibility limitations where appropriate.
- [ ] Finalise file-level licence scope, copyright notices and standard licence texts; update manifest and documentation and verify the resulting archives.

## Repository implementation

The private GitHub repository should contain only reviewed code, documentation, packaging tools and selected small study-derived outputs. Keep historical datasets and large archives in local staging unless institutional and rights-holder arrangements permit private draft upload or review. Public release requires approval. Do not enable a public release or automatic Zenodo software archiving before approval. Use explicit file/path-level licence scope for the final GitHub repository and Zenodo dataset; a root MIT notice must not imply that all data or third-party files are MIT-licensed.

Zenodo supports multiple licences and custom rights statements ([licensing guidance](https://help.zenodo.org/docs/deposit/describe-records/licenses/)); its [policies](https://about.zenodo.org/policies/) require a licence for publicly available files. At release, choose metadata consistent with the approved scope and explain exceptions clearly. Do not treat a draft rights statement as a licence for unresolved files.

The analytical validation and archive integrity checks establish reproducibility and file integrity, not permission to redistribute.
