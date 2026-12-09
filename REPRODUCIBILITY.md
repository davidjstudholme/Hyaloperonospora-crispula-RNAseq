# Reproducing the retrospective analyses

Draft for author review — December 2026. Read alongside README.md and DATA_PROVENANCE.md. This guide describes the 2026 analyses, not a fully automated reconstruction of the 2015 experiment. All commands assume a POSIX shell and the common extracted resource root as working directory.

## 1. Starting point and safety

Extract all thematic archives into the same directory, retaining historical filenames and relative paths. Verify the release checksums before running anything (`shasum -a 256 -c CHECKSUMS.sha256` on macOS or `sha256sum -c CHECKSUMS.sha256` on Linux). Work on a separate copy: scripts write results into `retrospective_analysis/` and may overwrite archived tables and figures. The historical directories are inputs. Do not run the old R or Perl scripts indiscriminately: some historical dependencies and settings are missing. The raw reads are available at SRA (PRJNA1536984), not in these archives. `SRA_accessions.tsv` maps the six libraries to their public identifiers.

Three levels of reuse are supported: regenerate figures from curated tables; reconstruct retrospective analyses from historical processed inputs; undertake new analyses from raw reads. Exact reproduction of the original Trinity assemblies, mapping, BLASTCLUST groups and secretome predictions is not established. As of 9 December 2026, all 29 scripts have passed rerun tests, with 93 distinct byte-identical regenerated outputs and three content-identical aggregation tables. Two additional expression tables were checked for integrity only. See VALIDATION.md for scope and cross-computer tests; this is not a claim of a successful end-to-end run. The original validation included eight byte-identical PNGs. On 9 December 2026, Figure 5 panel C was relabelled to reflect BLASTP reference proteins from multiple oomycete species and regenerated in PNG, PDF and SVG formats on the desktop using Matplotlib 3.11.2. Numerical summaries agreed with the earlier results; the revised PNG was visually inspected. The byte-identical result for Figure 5 refers to its previous version, not the revised figure.

Reserved dataset DOI: [10.5281/zenodo.25011550](https://doi.org/10.5281/zenodo.25011550). Reserved companion manuscript DOI: [10.5281/zenodo.25011607](https://doi.org/10.5281/zenodo.25011607). Both records are unpublished; DOI resolution and public access are expected upon publication. The [companion GitHub repository](https://github.com/davidjstudholme/Hyaloperonospora-crispula-RNAseq) is currently private.

## 2. Software

The final inspected Python environment was Python 3.15.2 (conda-forge), Biopython 1.88, NumPy 2.5.5, Matplotlib 3.11.2, SciPy 1.18.1 and pandas 3.1.2. `requirements.txt` records these observed versions and the two additional Excel readers (openpyxl for .xlsx and xlrd for .xls), whose historical versions are unknown. The initial environment snapshots lacked both Excel readers; openpyxl 3.1.5 and xlrd 2.0.2 (with et_xmlfile 2.0.0) were subsequently installed for validation without upgrading existing packages. The supplementary laptop validation snapshots (`python_validation_conda_packages.txt`, `python_validation_pip_freeze.txt`) and desktop snapshots (`python_expression_validation_conda_packages.txt`, `python_expression_validation_pip_freeze.txt`) record the tested environments separately. The complete package lists in `retrospective_analysis/python_conda_packages.txt` and `python_pip_freeze.txt` are snapshots, not cross-platform lockfiles. Use a new environment with compatible builds; the combination was used for validation in the existing Conda environment, but a fresh cross-platform installation has not been tested.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Alternatively use an isolated Conda environment if compatible wheels are unavailable. Record any substitutions. Do not publish machine-specific paths or credentials from environment files without reviewing them.

R environment: R 4.5.2, Bioconductor 3.22, DESeq2 1.50.2, ggplot2 4.0.1, pheatmap 1.0.13. Consult `R_sessionInfo.txt`, `host_DGE_sessionInfo.txt` and `cluster_DGE_sessionInfo.txt` under `retrospective_analysis/`. Install DESeq2 using BiocManager with the corresponding Bioconductor release, and ggplot2/pheatmap using appropriate package versions. The desktop validation session is recorded in `R_validation_sessionInfo.txt`; S4Vectors and Biobase build-version warnings were non-fatal. The following is a general installation procedure, not an exact version lock:

```r
install.packages("BiocManager")
BiocManager::install("DESeq2")
install.packages(c("ggplot2", "pheatmap"))
```

Upstream command-line tools: MMseqs2 v20.ae60e, BLAST+ 2.15.0+, MAFFT 7.520, SeqKit 2.14.0. These are not required for all downstream scripts. Historical programs and settings are discussed in DATA_PROVENANCE.md. No current versions are silently substituted for historical predictions.

## 3. Regenerate the publication figures

The curated resource includes all necessary published-figure inputs. From the root of a working copy:

```sh
for script in plot_workflow plot_ORF_recovery plot_host_expression plot_DGE_redundancy plot_WY_candidates plot_NLR_comparison plot_BAK1_variation plot_Supplementary_Figure_S1; do
    python "retrospective_analysis/${script}.py" || break
done
```

| Figure | Script (under retrospective_analysis/) | Principal inputs |
|---|---|---|
| 1 | plot_workflow.py | Embedded workflow labels and counts |
| 2 | plot_ORF_recovery.py | ORF_categories.tsv, ORF_counts.tsv, historical uniORFsummaryQuery.csv |
| 3 | plot_host_expression.py | host_expression_PCA.tsv, host_expression_correlation.tsv |
| 4 | plot_DGE_redundancy.py | ORF_vs_cluster_DGE.tsv, ORF_counts.tsv, cluster_counts.tsv |
| 5 | plot_WY_candidates.py | WY_candidates_integrated.tsv, WY_sequence_clusters.tsv, secretome_peptide_mapping.tsv |
| 6 | plot_NLR_comparison.py | NLR_prediction_summary.tsv, NLR_predictions_all.tsv, NBARC_sequence_mapping.tsv, NBARC_assembly_comparison.tsv |
| 7 | plot_BAK1_variation.py | BAK1 variant tables and protein alignment |
| S1 | plot_Supplementary_Figure_S1.py | host_DGE_all.tsv, cluster_DGE_all.tsv |

Figures are generated as PDF, SVG and PNG. Compare underlying summary tables and visual appearance, not binary checksums of regenerated PDFs: metadata, fonts and rendering libraries can differ. The S1 significance threshold is adjusted P < 0.01; missing adjusted P-values are not significant calls and are not plotted as finite adjusted P-values on volcano plots.

## 4. ORF counts, metadata and reference associations

The deposited `ORF_counts.tsv`, `ORF_categories.tsv` and `sample_metadata.tsv` are the starting inputs for expression analysis. The 29-script collection does not include a standalone historical-to-retrospective count/category construction script. The following explicit reconstruction recipe is provided for checking these inputs; it writes nothing. The sample order is H21, H31, H42, R13, R21, R31. Galaxy HTSeq IDs in that order are 531, 533, 535, 537, 539, 541. Each original count table has 22,428 unique ORF identifiers, with totals checked against the six original uploaded tables.

```sh
python - <<'PY'
import csv
from pathlib import Path
samples = ['H21','H31','H42','R13','R21','R31']
ids = [531,533,535,537,539,541]
r = Path('retrospective_analysis')
with (r/'ORF_counts.tsv').open() as f:
    archived = {x['orfID']: x for x in csv.DictReader(f, delimiter='\t')}
assert len(archived) == 22428
for sample, gid in zip(samples, ids):
    files = list(Path('01_RNAseq/09_DiffExpress').glob(f'Galaxy{gid}-*.tabular'))
    assert len(files) == 1
    with files[0].open() as f:
        pairs = list(csv.reader(f, delimiter='\t'))
    counts = {k: int(v) for k,v in pairs}
    assert len(counts) == len(pairs) == len(archived)
    assert counts == {k: int(x[sample]) for k,x in archived.items()}
    print(sample, sum(counts.values()), 'matches archived counts')
PY
```

Reference categories are based on the union of historical plant and Hpa reference associations across the 33,885 rows in `01_RNAseq/04_Mapping/againstORFs/uniORFsummaryQuery.csv`, not on organism assignment or a single preferred hit. The file has CR line endings; use universal newline handling. Expected categories: Plant_only 12,702; Hpa_only 9,467; Both_proteomes 259. The exact original interactive category-construction command is not included in the script collection; use the deposited validated categories for downstream reproduction. Figure 2 independently uses the sample-specific columns and targeted record prefixes to recover sample provenance. Metadata condition labels are retained as archived; sample independence is not established.

## 5. Expression and sequence clustering

Run these commands in order, using the archived starting inputs above:

```sh
Rscript retrospective_analysis/host_expression_PCA.R
Rscript retrospective_analysis/host_DGE.R
python retrospective_analysis/aggregate_cluster_counts.py
Rscript retrospective_analysis/cluster_DGE.R
python retrospective_analysis/annotate_cluster_DGE.py
python retrospective_analysis/compare_ORF_cluster_DGE.py
```

The PCA script creates `host_dds.rds`, required by host_DGE.R. Both DGE analyses use the exclusively Plant_only category, counts >=10 in at least three samples and adjusted P <0.01. The cluster annotation script uses the historical association CSV. The comparison script also needs `downloads-from-sophien/ORF.OTU.DiffExpressSummary.xlsx`. The archived annotated individual ORF results and `historical_vs_retrospective_DGE.tsv` were produced in interactive steps; no standalone generation script for these particular outputs is present. Preserve these archived outputs and do not assume the commands above regenerate them.

Expected checks: 7,189 individual ORFs passing filter; 893 significant (441 higher, 452 lower). 6,622 clusters passing filter; 972 significant (460 higher, 512 lower). Significant clusters contain 1,240 ORFs, of which 760 are significant individually. The archived historical workbook contains 289 identifiers.

### Cluster membership and validated aggregation

The corrected script reads `retrospective_analysis/ORFs_98id_100cov_cluster.reconstructed.tsv`. This two-column file (representative, member; no header) was recovered from the archived ORF_to_cluster.tsv, not by reclustering. A clean isolated test successfully regenerated `cluster_counts.tsv`, `cluster_annotations.tsv` and `ORF_to_cluster.tsv`, comparing all fields after normalising row ordering and semicolon-separated member ordering. All six sample count totals were conserved. Expected clusters: 15,932, including 11,132 singletons and 4,800 multi-member clusters. This isolated aggregation test is not an independent rerun of MMseqs2. The original 2026 membership output was subsequently recovered and retained as `ORFs_98id_100cov_cluster.tsv`. All 22,428 representative/member pairs agree exactly with the reconstructed file, allowing for row ordering. `MMseqs2_clustering.log` records the actual command and version, with local working-directory paths replaced by MMSEQS_WORKDIR.

For an optional new clustering run, the recorded settings were as follows (use a disposable directory, not the deposited MMseqs output prefix):

```sh
work=$(mktemp -d)
mmseqs easy-cluster 01_RNAseq/05_ORFscan/uniORFs.fasta "$work/ORFs_98id_100cov" "$work/tmp" --dbtype 2 --min-seq-id 0.98 -c 1 --cov-mode 0 --cluster-mode 1 --alignment-mode 3 --single-step-clustering 1 --threads 4
```

Compare cluster memberships and representatives, allowing for ordering differences. A new run may differ in representative selection or grouping; use the reconstructed 2026 membership for reproducing the deposited statistical results. The historical BLASTCLUST grouping is distinct and its exact membership is unavailable.

## 6. Secretome, WY and ATR candidates

```sh
python retrospective_analysis/reconstruct_secretome.py
python retrospective_analysis/integrate_WY_annotations.py
python retrospective_analysis/cluster_WY_candidates.py
python retrospective_analysis/integrate_ATR1.py
python retrospective_analysis/validate_ATR1_sequences.py
python retrospective_analysis/integrate_ATR39.py
```

Inputs include the original secretome FASTA and processed WY hits under `01_RNAseq/08_SPanalysis/`, the unique secretome in `Hpc_AVR_R/From_Joe/`, historical WY FASTA and .xls workbook in `Hpc_AVR_R/WYcandidates/`, ATR alignments and sequences in `01_RNAseq/06_ATR/`, and primary assemblies. ATR39 also reads the original unfiltered WY HMMER output. Expected: 109,453 original peptide records, 24,382 distinct peptides, 37 WY candidate identifiers and 25 WY groups at 98% identity and 90% bilateral alignment coverage. ATR1 validation recovers ten transcript records encoding five distinct historical protein candidates; ATR39 recovers six records encoding three distinct candidates.

The WY clustering script reads the archived `WY_all_vs_all.blastp.tsv` rather than running BLAST itself. Its twelve columns are query ID, subject ID, query length, subject length, percent identity, alignment length, query start, query end, subject start, subject end, E-value and bit score. For an optional fresh comparison, a compatible BLASTP command is shown below; it is not asserted to reproduce the original interactive invocation or HSP set exactly. Use the archived table to reproduce deposited groups.

```sh
blastp -query Hpc_AVR_R/WYcandidates/HpcReseda_pex_noTM_noMito_109453.WYsps.fasta \
  -subject Hpc_AVR_R/WYcandidates/HpcReseda_pex_noTM_noMito_109453.WYsps.fasta \
  -outfmt '6 qseqid sseqid qlen slen pident length qstart qend sstart send evalue bitscore' \
  -out WY_new_comparison.tsv
```

The historical WY HMM profile is unavailable; do not treat a contemporary domain search as a reproduction of the original prediction. Preserve the archived truncation of SP.orfID_8710 and the documented workbook identifier correction.

## 7. NLR and immunity-related sequences

```sh
python retrospective_analysis/summarise_NLR_predictions.py
python retrospective_analysis/compare_NBARC_sequences.py
python retrospective_analysis/extract_NLR_transcripts.py
python retrospective_analysis/integrate_immunity_ORFs.py
python retrospective_analysis/integrate_manual_annotations.py
```

The NLR scripts require the twelve historical prediction tables and twelve sample-specific assemblies, retaining Galaxy filenames. Expected: 2,882 prediction records, 2,875 distinct sample/assembly/transcript combinations and 149 distinct NB-ARC sequence strings across both sets. Targeted immunity integration uses the historical ORF tables and annotation CSV; manual integration uses the primary H21 assembly and curated NLR/targeted mappings. Historical manual annotation facts are transcribed into the script; original records are preserved for audit. The 95 distinct targeted ORF sequences and manual candidates are not independently confirmed genes.

## 8. EFR and BAK1 variation

After immunity integration:

```sh
python retrospective_analysis/integrate_EFR.py
python retrospective_analysis/analyse_EFR_variation.py
python retrospective_analysis/integrate_BAK1.py
python retrospective_analysis/analyse_BAK1_polymorphisms.py
```

EFR variation requires the deposited `EFRlike_with_reference.aligned.fasta`. For a new alignment, the recorded MAFFT 7.520 options were:

```sh
mafft --localpair --maxiterate 1000 retrospective_analysis/EFRlike_with_reference.fasta > EFR_new_alignment.fasta
```

The archived alignment is the authoritative input for reproducing the deposited identity summaries. Expected: four aligned proteins including the reference; 1,059 alignment columns. BAK1 uses the historical variant FASTAs, summary and Reseda-only codon alignment; expect 15 nucleotide variants, six protein variants, 614 protein alignment positions and 107 variable positions. Historical phylogenies and codeml results are retained, not rerun by these scripts. Refer to DATA_PROVENANCE.md for PAML model settings and optimisation caveats. The two PAML directories contain separate archived analyses; do not overwrite them with a fresh run.

## 9. Final verification and limitations

After rerunning a branch, compare identifier-keyed tables with the release, including membership sets, sample counts and reference associations. Compare floating-point estimates with explicitly stated numerical tolerances, not byte identity; compare significant feature sets and counts separately. Keep a log of commands, tool versions and discrepancies. Regenerate figures only after their upstream tables are available. The final release should include the exact script versions tested, revised manifest and checksums. All 29 scripts have been rerun successfully, including the five expression-related scripts on the desktop; 13 recorded script/input checksums and 18 expression table checksums matched staging. The three expression figures were then reproduced byte-for-byte as PNGs on the laptop. These tests used existing output-containing working copies except for the isolated aggregation test. Outstanding release checks include final visual inspection, third-party redistribution review and verification of the rebuilt release archives. No raw read or historical end-to-end rerun is required to use the deposited curated tables.
