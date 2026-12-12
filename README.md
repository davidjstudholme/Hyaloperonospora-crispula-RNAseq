# RNA-seq resource for the *Hyaloperonospora crispula–Reseda luteola* pathosystem

Recovery, curation and retrospective analysis of a historical RNA-seq dataset generated in 2015.

**Pre-release repository — December 2026.** The accompanying manuscript, Zenodo deposit, author list, taxonomic designation and licensing arrangements are being finalised. Public redistribution is pending approval.

## Overview

This project preserves transcriptomic data from infected and uninfected *Reseda luteola* and makes historical analyses accessible alongside curated datasets and retrospective analyses performed in 2026. The resource supports investigation of oomycete effector candidates, plant immunity-related sequences, host-associated gene expression and the influence of transcript sequence redundancy on downstream analyses.

This repository contains analytical scripts, selected results, publication figures and documentation. The full processed data resource is intended for deposition in Zenodo; the raw sequencing reads are available separately through NCBI SRA.

| Resource | Scale |
|---|---:|
| RNA-seq samples | 6 (3 infected, 3 uninfected) |
| Paired-end sequencing read pairs | 350,187,719 |
| Sample-specific de novo transcriptome assemblies | 12 (6 per strategy) |
| Primary combined transcript records | 722,663 |
| Distinct reference-associated ORF nucleotide sequences | 22,428 |
| Retrospective MMseqs2 sequence clusters | 15,932 |

## Experimental and analytical workflow

![Overview of the historical and retrospective analytical workflow](retrospective_analysis/workflow.png)

*Figure 1. Overview of the RNA-seq resource and analytical workflow.*

## Scientific highlights

### Transcriptome recovery and reference-associated ORFs

Two sets of sample-specific assemblies and the historical catalogue of 22,428 distinct reference-associated ORF nucleotide sequences provide a basis for comparing sequence recovery across samples.

Explore the [ORF recovery summary](retrospective_analysis/ORF_recovery_summary.tsv), [sample-level ORF detection summary](retrospective_analysis/ORF_detection_summary.tsv) and [Figure 2](retrospective_analysis/ORF_recovery.png).

### Host-associated expression and sequence redundancy

Retrospective differential expression analyses identified 893 significant ORFs and 972 significant sequence clusters (adjusted *P* < 0.01). The comparison illustrates how clustering closely related transcript sequences can affect differential expression results.

![Principal component analysis and sample correlations for host-associated expression](retrospective_analysis/host_expression.png)

*Figure 3. Host-associated expression profiles across the six RNA-seq samples.*

Explore the [PCA coordinates](retrospective_analysis/host_expression_PCA.tsv), [sample correlation matrix](retrospective_analysis/host_expression_correlation.tsv), [ORF-versus-cluster comparison (Figure 4)](retrospective_analysis/DGE_redundancy.png) and [supplementary expression plots (Figure S1)](retrospective_analysis/Supplementary_Figure_S1.png).

### Candidate secreted proteins and effectors

The historical secretome contains 109,453 peptide records, representing 24,382 distinct peptide sequences. Retrospective analyses revisit the 37 historical WY candidate identifiers and the provenance of ATR1-like and ATR39-like sequences.

![Summary of historical WY candidates and their sequence relationships](retrospective_analysis/WY_candidates.png)

*Figure 5. Retrospective characterisation of historical WY candidates.*

Explore the [integrated WY candidate annotations](retrospective_analysis/WY_candidates_integrated.tsv), [WY sequence clusters](retrospective_analysis/WY_sequence_clusters.tsv), [ATR1 candidate mapping](retrospective_analysis/ATR1_candidate_mapping.tsv) and [ATR39 candidate mapping](retrospective_analysis/ATR39_candidate_mapping.tsv).

### Plant immunity-related sequences

The resource includes 2,882 historical NLR prediction records, 149 distinct extracted NB-ARC sequence strings across the two assembly sets, and 95 distinct targeted immunity-related ORF nucleotide sequences. Curated near-full-length BAK1-like sequences comprise 15 nucleotide variants encoding six distinct protein variants. EFR-like sequences are also compared.

![Variation among curated BAK1-like protein sequences](retrospective_analysis/BAK1_protein_variation.png)

*Figure 7. Protein sequence variation among curated BAK1-like candidates.*

Explore the [NLR prediction summary](retrospective_analysis/NLR_prediction_summary.tsv), [NB-ARC assembly comparison](retrospective_analysis/NBARC_assembly_comparison.tsv), [NLR comparison figure (Figure 6)](retrospective_analysis/NLR_comparison.png), [BAK1 protein pairwise identities](retrospective_analysis/BAK1_protein_pairwise_identity.tsv) and [EFR protein pairwise identities](retrospective_analysis/EFR_protein_pairwise_identity.tsv).

### Interpretation and limitations

Counts refer to sequence records, distinct sequence strings, predictions or computational clusters, not necessarily distinct genomic loci. Sequence similarity and transcript recovery do not establish organismal origin, orthology, biological activity or genomic presence/absence. Expression differences are associations with infection status rather than proof of a causal response to infection. The recovered records do not establish that the six samples represent six independent plants. *H. crispula* is the working organism name, pending taxonomic reconciliation with the sequence archive.

## Data availability

### Raw sequencing reads

NCBI Sequence Read Archive: [BioProject PRJNA1536984](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1536984). The six libraries contain paired-end reads of 101 bases per read.

| Sample | Historical library | Condition | SRA run | Read pairs |
|---|---|---|---|---:|
| H21 | Hpc_2 | infected | [SRR40945070](https://www.ncbi.nlm.nih.gov/sra/SRR40945070) | 67,521,575 |
| H31 | Hpc_3 | infected | [SRR40945069](https://www.ncbi.nlm.nih.gov/sra/SRR40945069) | 58,738,868 |
| H42 | Hpc_4 | infected | [SRR40945068](https://www.ncbi.nlm.nih.gov/sra/SRR40945068) | 61,149,465 |
| R13 | Reseda_1 | uninfected | [SRR40902859](https://www.ncbi.nlm.nih.gov/sra/SRR40902859) | 50,303,878 |
| R21 | Reseda_2 | uninfected | [SRR40902858](https://www.ncbi.nlm.nih.gov/sra/SRR40902858) | 50,821,711 |
| R31 | Reseda_3 | uninfected | [SRR40902857](https://www.ncbi.nlm.nih.gov/sra/SRR40902857) | 61,652,222 |

See also [sample metadata](retrospective_analysis/sample_metadata.tsv) and the [SRA accession register](SRA_accessions.tsv).

### Curated processed datasets

Reserved dataset DOI: [10.5281/zenodo.25011550](https://doi.org/10.5281/zenodo.25011550). Reserved companion manuscript DOI: [10.5281/zenodo.25011607](https://doi.org/10.5281/zenodo.25011607). Both records are unpublished; DOI resolution and public access are expected upon publication. The [companion GitHub repository](https://github.com/davidjstudholme/Hyaloperonospora-crispula-RNAseq) is currently private.

 The planned deposit includes transcriptome assemblies, historical analytical outputs, retrospective datasets and scripts, publication figures in PNG/PDF/SVG formats, and historical BLAST outputs. The current working inventory comprises 421 payload files (approximately 4.77 GB uncompressed), subject to final release review.

The [manifest](MANIFEST.tsv) describes the **full staged data resource**, not the contents of this GitHub repository. See the [data resource guide](DATA_RESOURCE_GUIDE.md) for directory structure, planned archives and extraction instructions.

### This repository

- [`retrospective_analysis/`](retrospective_analysis/) — 29 analytical and plotting scripts, selected summary tables and eight publication PNGs.
- [`packaging/`](packaging/) — resource preparation and packaging tools, including the historical staging procedure.

The repository alone does not contain all inputs required to rerun the scripts. Full reproduction requires the relevant processed datasets from the planned Zenodo deposit.

## Reproducibility

All 29 retrospective scripts were successfully executed during validation of the curated resource:

- 93 distinct regenerated outputs were byte-identical to their archived counterparts.
- Three aggregation tables were content-equivalent after normalising row and member order.
- All 22,428 representative/member pairs in the recovered original MMseqs2 membership table matched the reconstructed table, ignoring row order.
- All eight original publication PNGs matched, including repeat regeneration of Figures 3, 4 and S1 after upstream expression analysis.

The original validation included eight byte-identical PNGs. On 9 December 2026, Figure 5 panel C was relabelled to reflect BLASTP reference proteins from multiple oomycete species and regenerated in PNG, PDF and SVG formats on the desktop using Matplotlib 3.11.2. Numerical summaries agreed with the earlier results; the revised PNG was visually inspected. The byte-identical result for Figure 5 refers to its previous version, not the revised figure.

- Two additional expression tables were checked for integrity only.

These tests do not establish exact reconstruction of the complete 2015 workflow from raw reads. Some historical software versions, parameters and intermediate files were not recovered. See [VALIDATION.md](VALIDATION.md) for the scope and limitations of the checks.

To rerun analyses, extract the relevant data archives into a common resource root, preserve the original relative paths and run scripts from that root rather than from inside `retrospective_analysis/`. Consult the [reproducibility guide](REPRODUCIBILITY.md) for individual commands and dependencies, and [requirements.txt](requirements.txt) for Python dependencies.

## Documentation

For internal continuation, see the [private release checkpoint](RELEASE_CHECKPOINT.md), including a read-pair accounting summary and outstanding release gates. Public redistribution remains pending approval.

| Document | Contents |
|---|---|
| [Data resource guide](DATA_RESOURCE_GUIDE.md) | Detailed dataset inventory, directory structure and archive guide |
| [Data provenance](DATA_PROVENANCE.md) | Historical and retrospective analytical provenance and caveats |
| [Reproducibility](REPRODUCIBILITY.md) | Analysis commands and software dependencies |
| [Validation](VALIDATION.md) | Regeneration tests and integrity checks |
| [Reference data](REFERENCE_DATA.md) | Third-party reference sequence provenance and reuse considerations |
| [Licensing](LICENSING.md) | Proposed licensing arrangements and outstanding approvals |
| [Packaging guide](packaging/README.md) | Resource preparation and archive-building procedures |

## Citation and licensing

Upon publication, please cite the accompanying manuscript (DOI 10.5281/zenodo.25011607) and dataset (DOI 10.5281/zenodo.25011550), and cite NCBI BioProject PRJNA1536984 for the raw sequencing reads. Formal citation metadata will be added before public release.

The proposed licensing framework is CC BY 4.0 for eligible research data, figures and documentation, and MIT for eligible code, subject to rights-holder approval. Third-party reference material and historical scripts remain subject to their applicable original terms and permissions. No blanket licence or public redistribution permission is granted by this pre-release README. See [LICENSING.md](LICENSING.md) and [REFERENCE_DATA.md](REFERENCE_DATA.md).
