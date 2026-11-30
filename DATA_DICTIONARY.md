# Data dictionary — scHDAPA v1.0

## pac_catalog.tsv.gz
| Column | Definition |
|---|---|
| chr | Chromosome (hg38) |
| pos_start / pos_end | Cleavage-site interval start/end (1-based) |
| site_id | Stable site identifier |
| score | Aggregate cleavage score |
| strand | Genomic strand (+/-) |
| gene | Assigned gene symbol |
| n_gue | Number of gUE-sites merged into this site |
| n_raw_sites | Number of raw cleavage supports |
| novel_25 / novel_50 | Novelty flags versus PolyASite v3.0 at +/-25 and +/-50 nt (true = not matched). These columns were not computed against PolyA_DB. |

## pooled_dapa_significant.tsv.gz
| Column | Definition |
|---|---|
| study_id | GEO accession |
| comparison | case_vs_control contrast label |
| gene_symbol | Gene |
| log2_dpas | log2 dPAS effect (pooled usage) |
| log2_ppas | log2 pPAS effect |
| group | Direction call (Shorter / Longer) |
| p_value | Sample-level Wilcoxon P (per-sample PDUI) |

Notes: calls combine pooled usage counts with effect-size criteria;
P values are exploratory (see manuscript Methods, donor-aware sensitivity analysis).

## celltype_differential_apa.tsv.gz
| Column | Definition |
|---|---|
| study_id | GEO accession |
| comparison | case_vs_control contrast |
| cell_type | Cell type (child level; see granularity) |
| granularity | Annotation level (parent/child) |
| gene | Gene symbol |
| delta_pdui | Case minus control PDUI difference |
| p_value / p_adj | Raw and BH-adjusted P |
| n_case / n_control | Cells per group |
| direction | Shorter / Longer |

## apa_rna_pairs.tsv.gz
| Column | Definition |
|---|---|
| study_id, comparison, gene | Keys as above |
| log2_dpas | APA effect (log2 dPAS) |
| apa_p | APA P value |
| apa_sig | Significant APA flag |
| rna_log2fc | RNA expression log2 fold-change |
| rna_padj | RNA DE adjusted P |
| case_disease | Disease of the case group |
| apa_dir / rna_dir | Direction calls |
| quadrant | APA-RNA concordance quadrant |
| coupling | Coupling class (e.g. APA-only, concordant) |

## scHDAPA_study_manifest.csv
See Supplementary Table S1 header row; one row per study.
