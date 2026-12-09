# Reference data: provenance and reuse

This document records third-party sequence inputs retained to support the historical analyses of *Hyaloperonospora crispula* and *Reseda luteola*. These are not newly generated reference proteomes. Source identification is provisional; the checksums identify the recovered local copies, not independently verified upstream releases.

## Historical reference proteomes

| Property | Arabidopsis thaliana | Hyaloperonospora arabidopsidis |
|---|---|---|
| File | `01_RNAseq/03_DATA/AtProteome.fasta` | `01_RNAseq/03_DATA/Hyaloperonospora_arabidopsidis.HyaAraEmoy2_2.0.29.pep.all.fa` |
| Probable source | TAIR10, possibly TAIR10_pep_20101214 | Ensembl Genomes / Ensembl Protists, probable release 29 |
| Protein records | 35,386 | 14,321 |
| Amino acid residues | 14,482,855 | 4,626,401 |
| Size (bytes) | 20,006,407 | 6,340,748 |
| SHA-256 | `2edab53dc32790de7e0591e7964c66555de4908be385e872171f08b7c452f068` | `8cfcdab06be76924f5ffb0b41f11eec88dccf8349b4f76f920e21fabb54c1d61` |

The Arabidopsis FASTA header syntax and record count support the probable TAIR10 identification. The oomycete file name and headers identify HyaAraEmoy2_2.0 and suggest release 29. Neither identification has been confirmed by comparison with a canonical archived release. Both files have a recovered modification timestamp of 25 September 2026; this is not evidence of their original download dates.

These sequences were used in historical reference-guided ORF extraction. Substitution of modern proteome releases could change the results. Keep the recovered copies in the private staging resource pending final review.

## Other reference material

### Targeted immunity query proteins

The recovered FASTA `Hpc_AVR_R/Contigs/Rgene.fasta` contains 16 *Arabidopsis thaliana* protein records. Source assignments below are based on original headers, not independent sequence comparisons.

| Apparent source | Identifiers |
|---|---|
| TAIR (12 records) | AT3G44480.1, AT3G46530.1, AT5G45250.1, AT4G26090.1, AT3G25070.1, AT5G48380.1, AT4G33430.1, AT5G46330.1, AT5G20480.1, AT5G45260.1, AT2G05940.1, AT3G07040.1 |
| INSDC (3 records) | CAB96660.1, AAF42832.1, AFD62208.1 |
| UniProtKB/Swiss-Prot (1 record) | F4JNB7.1 |

Original identifiers and descriptions are retained. The exact historical releases and sequence identity to current records have not been independently checked.

### Other embedded or standalone references

- `retrospective_analysis/BAP68897.1.fasta`: RxLR effector candidate protein from *H. arabidopsidis* Emoy2, as identified in its header; used in checking the historical WY candidate identifier.
- Historical ATR1, EFR and BAK1 sequence collections and alignments include reference sequences alongside study-derived candidates. Reference identifiers in the original headers should be retained, including ATR1_Emoy2, AT5G20480.1 and AT4G33430.1 where applicable. The ATR39 historical query was not recovered; its identity must not be inferred from candidate names alone.
- Historical BLAST outputs, manual annotations and sequence alignments may reproduce portions of reference sequences or database annotations; review their applicable terms as well.

## Published reuse policies (reviewed 9 December 2026)

| Provider | Policy and applicability |
|---|---|
| TAIR | [Terms of use](https://phoenixbioinformatics.atlassian.net/wiki/spaces/COM/pages/42216430/TAIR%2BTerms%2Bof%2BUse): public release directory files are CC BY 4.0; cite a TAIR publication as specified by TAIR. Applicability to the recovered historical copy remains conditional on release provenance. |
| Ensembl | [Data disclaimer](https://useast.ensembl.org/info/about/legal/disclaimer.html): Ensembl does not restrict use of its data, but third-party conditions may apply. Do not assign a new licence to the historical proteome. |
| INSDC/GenBank | [GenBank policy](https://www.ncbi.nlm.nih.gov/genbank/about/): NCBI does not restrict distribution or use of GenBank data; third-party rights may nevertheless apply. Preserve accession identifiers and cite original submissions/publications where known. |
| UniProt | [Licence](https://www.uniprot.org/help/license): CC BY 4.0 for copyrightable database material, subject to other rights; retain source attribution and accession. See also the [UniProt 2021 database paper](https://doi.org/10.1093/nar/gkaa1100). |

These policies support retaining the reference files in private staging while release checks are completed. They do not independently establish permission for every recovered file or embedded annotation. No canonical upstream proteome was retrieved or sequence-compared in this review.

## Attribution and release checks

Consult the source providers' terms and citations before public release: [TAIR](https://www.arabidopsis.org/), [TAIR terms](https://phoenixbioinformatics.atlassian.net/wiki/spaces/COM/pages/42216430/TAIR%2BTerms%2Bof%2BUse), [Ensembl Protists](https://protists.ensembl.org/), [Ensembl legal disclaimer](https://www.ensembl.org/info/about/legal/disclaimer.html) and [NCBI](https://www.ncbi.nlm.nih.gov/). General current reuse policies do not establish the terms applicable to these particular recovered copies. Confirm public-release provenance and attribution, document the applicable licences or permissions, and obtain any necessary consent before depositing them. If reuse cannot be established, exclude affected third-party files from the public archive and provide retrieval instructions and checksums where possible, noting any resulting reproducibility limitation.

The licence selected for newly generated research data must not be represented as overriding third-party terms. This is a provisional reference-data register, not a grant of redistribution permission. See DATA_PROVENANCE.md and REPRODUCIBILITY.md for the scientific context.
