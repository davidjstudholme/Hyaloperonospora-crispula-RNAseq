# RNA-seq resource for the Hyaloperonospora crispula–Reseda luteola pathosystem

**Documentation draft — December 2026.** This document describes the curated working resource; both Zenodo DOIs have been reserved; formal citation, author list and licensing remain to be confirmed before release.

Reserved dataset DOI: [10.5281/zenodo.25011550](https://doi.org/10.5281/zenodo.25011550). Reserved companion manuscript DOI: [10.5281/zenodo.25011607](https://doi.org/10.5281/zenodo.25011607). Both records are unpublished; DOI resolution and public access are expected upon publication. The [companion GitHub repository](https://github.com/davidjstudholme/Hyaloperonospora-crispula-RNAseq) is currently private.

## Overview

This resource preserves RNA-sequencing-derived datasets generated in 2015 for infected and uninfected *Reseda luteola* and their retrospective reconstruction in 2026. It includes two sets of sample-specific de novo transcriptome assemblies, a reference-associated coding-sequence catalogue, expression counts and differential expression results, candidate secreted proteins and effectors, NLR predictions, and targeted analyses of plant immunity-related sequences, including BAK1-like and EFR-like sequences. Historical outputs are retained alongside curated tables and scripts where they support interpretation and reproducibility.

*Hyaloperonospora crispula* is used as the working organism name in this resource; the taxonomic designation should be reconciled with the sequence archive and confirmed before publication. Sequence similarity and recovery from an assembled transcriptome do not establish organismal origin, gene orthology, biological activity or genomic presence/absence.

## Raw sequencing data

Raw reads are **not duplicated in this deposit**. They are available from the NCBI Sequence Read Archive (SRA), BioProject [PRJNA1536984](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1536984). Six paired-end RNA-seq libraries comprise 350,187,719 read pairs (101 bases per read).

| Sample | Historical library | Condition | SRA run | Read pairs |
|---|---|---|---|---:|
| H21 | Hpc_2 | infected | SRR40945070 | 67,521,575 |
| H31 | Hpc_3 | infected | SRR40945069 | 58,738,868 |
| H42 | Hpc_4 | infected | SRR40945068 | 61,149,465 |
| R13 | Reseda_1 | uninfected | SRR40902859 | 50,303,878 |
| R21 | Reseda_2 | uninfected | SRR40902858 | 50,821,711 |
| R31 | Reseda_3 | uninfected | SRR40902857 | 61,652,222 |

The labels denote six samples; the available records do not establish that they represent six independent plants. Separate RenSeq, cloning and other research datasets are outside the scope of this resource.

## Directory guide

Historical relative paths have been preserved deliberately so that the retrospective scripts can find their inputs. Run scripts from the resource root, not from inside `retrospective_analysis/`. If supplied as multiple archives, extract them into a common root without flattening the paths.

| Directory | Contents |
|---|---|
| `01_RNAseq/00_Assembly/` | Six primary assemblies, combined prefixed assembly, six alternative assemblies in `Schudoma/`, historical translation script |
| `01_RNAseq/01_NLRparser/` | Historical NLR prediction tables and alternative historical extracted contigs |
| `01_RNAseq/03_DATA/` | Historical reference proteomes (redistribution review pending) |
| `01_RNAseq/04_Mapping/` | Mapping reference, GTF, historical ORF annotation table, Cufflinks results, mapping script and IGV snapshots |
| `01_RNAseq/05_ORFscan/` | Reference searches, ORF extraction tables and FASTAs, non-redundant catalogue, historical scripts |
| `01_RNAseq/06_ATR/` | Historical ATR1-like and ATR39-like sequences and alignment image |
| `01_RNAseq/08_SPanalysis/` | Historical secretome, WY HMMER results, analytical log and R script |
| `01_RNAseq/09_DiffExpress/` | Six historical HTSeq count tables |
| `Hpc_AVR_R/BAK1/` | Historical BAK1 and EFR sequences, alignments, trees and PAML files |
| `Hpc_AVR_R/Contigs/`, `RgeneBlast/`, `From_Joe/` (under `Hpc_AVR_R/`) | Targeted immunity reference queries, ORF results, historical extraction scripts and deduplicated secretome |
| `Hpc_AVR_R/NLR annotations SK Nov 27 2015/` | Original manual annotation records |
| `Hpc_AVR_R/WYcandidates/` | Historical WY sequences, alignments, trees and similarity annotations |
| `downloads-from-sophien/` | Historical differential expression workbook |
| `retrospective_analysis/` | Curated datasets, analytical scripts, figures, intermediate results and environment records |

## Where to start

All paths in the following table are relative to `retrospective_analysis/`, unless otherwise indicated.

| Interest | Recommended files |
|---|---|
| Sample design | `sample_metadata.tsv` and the SRA table above |
| Reference-associated ORF catalogue | `../01_RNAseq/05_ORFscan/uniORFs.fasta`, `ORF_categories.tsv`, `ORF_counts.tsv` |
| Host-associated expression | `host_expression_PCA.tsv`, `host_expression_correlation.tsv`, `host_DGE_all.tsv`, `host_DGE_all_annotated.tsv` |
| Sequence redundancy | `ORF_to_cluster.tsv`, `cluster_annotations.tsv`, `cluster_counts.tsv`, `cluster_DGE_all_annotated.tsv`, `ORF_vs_cluster_DGE.tsv` |
| Historical expression comparison | `historical_vs_retrospective_DGE.tsv` |
| Secreted peptides and WY candidates | `secretome_peptide_mapping.tsv`, `secretome_unique_summary.tsv`, `WY_candidates_integrated.tsv`, `WY_sequence_clusters.tsv` |
| NLR predictions and NB-ARC diversity | `NLR_predictions_all.tsv`, `NLR_transcript_mapping.tsv`, `NLR_candidate_transcripts/`, `NBARC_unique.fasta`, `NBARC_sequence_mapping.tsv` |
| Targeted and manual immunity annotations | `immunity_ORFs_unique.fasta`, `immunity_ORF_mapping.tsv`, `manual_immunity_annotations.tsv` |
| ATR-like candidates | `ATR1like_unique.fasta`, `ATR1_candidate_mapping.tsv`, `ATR39like_unique.fasta`, `ATR39_candidate_mapping.tsv`, associated validated CDS and transcript FASTAs |
| EFR-like candidates | `EFRlike_unique.fasta`, `EFR_candidate_mapping.tsv`, `EFRlike_with_reference.aligned.fasta`, `EFR_protein_pairwise_identity.tsv` |
| BAK1-like variation | `BAK1_nucleotide_variants.tsv`, `BAK1_protein_variants.tsv`, `BAK1_protein_variants.aligned.fasta`, `BAK1_amino_acid_polymorphisms.tsv`, `BAK1_ORF_mapping.tsv` |

## Key dataset dimensions

| Dataset | Count |
|---|---:|
| Sample-specific transcriptome assemblies | 12 (6 per assembly strategy) |
| Primary combined transcript records | 722,663 |
| Distinct reference-associated ORF nucleotide sequences | 22,428 |
| Retrospective MMseqs2 clusters | 15,932 |
| ORFs significantly differentially expressed in host-associated analysis | 893 |
| Clusters significantly differentially expressed in host-associated analysis | 972 |
| Historical secretome peptide records | 109,453 |
| Distinct secretome peptide sequences | 24,382 |
| Historical WY candidate identifiers | 37 |
| Historical NLR prediction records | 2,882 |
| Distinct extracted NB-ARC sequence strings across both assembly sets | 149 |
| Distinct targeted immunity-related ORF nucleotide sequences | 95 |
| Curated near-full-length BAK1-like nucleotide / protein variants | 15 / 6 |

These counts refer to sequence records, exact sequence strings, predictions or computational clusters, not necessarily distinct genomic loci. Differential expression uses adjusted P < 0.01; infected/uninfected differences are associations, not proof of a causal response to infection. See `DATA_PROVENANCE.md` for the historical and retrospective definitions and caveats.

## Publication figures

The following base filenames occur in `retrospective_analysis/` in PDF, SVG and PNG formats, alongside their plotting scripts and underlying tables.

| Figure | Base filename |
|---|---|
| 1 | `workflow` |
| 2 | `ORF_recovery` |
| 3 | `host_expression` |
| 4 | `DGE_redundancy` |
| 5 | `WY_candidates` |
| 6 | `NLR_comparison` |
| 7 | `BAK1_protein_variation` |
| S1 | `Supplementary_Figure_S1` |

## Reuse and reproducibility

The curated tables provide starting points for plotting and downstream analysis; the historical processed data support reconstruction of many retrospective analyses. Exact reconstruction of the entire 2015 workflow from raw reads is not claimed. Some historical software versions, parameters and intermediate files were not recovered. See `DATA_PROVENANCE.md` for known discrepancies and `REPRODUCIBILITY.md` for commands and dependencies.

The reconstructed MMseqs2 cluster table was tested in an isolated directory: the aggregation script reproduced all three archived output tables after normalising row and member order. The original 2026 MMseqs2 membership table was subsequently recovered and all 22,428 representative/member pairs matched the reconstructed table, ignoring row order. Both are included, with the sanitised clustering log. Across the laptop and desktop, all 29 retrospective scripts executed successfully; 93 distinct regenerated outputs were byte-identical and three aggregation tables were content-equivalent. Two additional expression tables were checked for integrity only. All eight original publication PNGs matched, including repeat regeneration of Figures 3, 4 and S1 after upstream expression analysis. The original validation included eight byte-identical PNGs. On 9 December 2026, Figure 5 panel C was relabelled to reflect BLASTP reference proteins from multiple oomycete species and regenerated in PNG, PDF and SVG formats on the desktop using Matplotlib 3.11.2. Numerical summaries agreed with the earlier results; the revised PNG was visually inspected. The byte-identical result for Figure 5 refers to its previous version, not the revised figure. See `VALIDATION.md` for details and limitations.

## Download and extraction

The five planned archives preserve the original relative paths. Download the standalone documentation and checksum files as well. For full reproduction, extract all five archives into a common directory.

| Archive | Contents |
|---|---|
| `01_transcriptome_assemblies.tar.gz` | Transcriptome assemblies and associated script |
| `02_historical_analyses.tar.gz` | Historical processed analytical datasets and reference collections, subject to reuse review |
| `03_retrospective_analyses.tar.gz` | Retrospective tables, scripts and environment records |
| `04_publication_figures.tar.gz` | Eight figures in PDF, SVG and PNG |
| `05_historical_BLAST_outputs.tar.gz` | Large historical similarity-search outputs |

The trial package was approximately 1.31 GB compressed. Its package-level checksums and full extraction checksums passed. A new pre-release package will be rebuilt and verified for private review; final public archives remain subject to licensing and collaborator approval. Verify downloads against `ARCHIVE_CHECKSUMS.sha256` before extraction, and verify the extracted resource against `CHECKSUMS.sha256` after copying standalone payload documents and `MANIFEST.tsv` into the extraction root. Partial downloads cannot pass the full resource checksum list.

## Integrity and citation

The initial curated staging operation comprised 404 selected scientific files (4,768,797,259 bytes), all verified against their source files by SHA-256 during copying. The trial manifest subsequently described 414 payload files; six provenance and validation files and the licensing document have since been added, giving 421 payload files in the current pre-release inventory, subject to final review. The manifest is authoritative for the final inventory. The final `MANIFEST.tsv` and `CHECKSUMS.sha256` will be regenerated after documentation and final review. From the extracted resource root, checksums can be checked on macOS with `shasum -a 256 -c CHECKSUMS.sha256` or on Linux with `sha256sum -c CHECKSUMS.sha256`.

Upon publication, please cite the accompanying manuscript (DOI 10.5281/zenodo.25011607) and dataset (DOI 10.5281/zenodo.25011550), and cite BioProject PRJNA1536984 for the raw reads. Third-party reference data and historical software require separate review of redistribution terms; no blanket licence is assigned by this draft.
