# analysis_scHDAPA release notes

## v1.0.1 — documentation corrections only

No result tables were recomputed. v1.0.0 numerical outputs are unchanged.

- `templates/apa/02_movAPA.R`: the reference BED used in production is PolyASite v3.0, not PolyA_DB. Help text and log messages now say so. The matching code is unchanged.
- `stage1_annotation/04b_add_scatter_pvalue.R`: `log2_dpas` and `log2_ppas` are documented as pseudocounted log2 fold-changes of distal and proximal UMI counts. They are not the log2 ratio of case and control D/P ratios. The formula is unchanged.
- `DATA_DICTIONARY.md`: `novel_25` / `novel_50` are novelty flags versus PolyASite v3.0. The data archive doi:10.5281/zenodo.22904033 still contains the previous dictionary wording until a new data version is deposited.

## v1.0.0

Code release corresponding to the revised manuscript:
> **scHDAPA: a single-cell database of human disease-associated alternative polyadenylation** (*BMC Bioinformatics*)

- **Web Portal**: https://www.schdapa.com
- **Repository**: https://github.com/zijunmeng/analysis_scHDAPA (MIT License)
- **Processed Data Archive**: [doi:10.5281/zenodo.22904033](https://doi.org/10.5281/zenodo.22904033)

## Highlights in v1.0.0

1. **Four-Stage Production Workflow**
   - **`stage1_annotation/`** — Per-study RNA module (5-step QC: adaptive MAD/quantile filtering → `scDblFinder` v1.16.0 doublet removal → cell-level `DecontX` v1.0.0 / `celda` v1.18.2 droplet filtering with `use_corrected_counts = FALSE` and raw counts retained → `SCTransform`/`LogNormalize` + `Harmony` v1.2.3 integration/clustering → marker-guided hierarchical cell-type annotation) and APA module (`scAPAtrap` v0.2.0 via `movAPA` v0.2.0; `mergePACds` with `merge_dist = 24`; 2,000-bp 3'UTR extension; `PolyASite v3.0` internal-priming rescue within ±50 nt; `get3UTRAPApd` proximal/distal selection with `minDist = 50`, `maxDist = 10000`, `minRatio = 0.1`, `fixDistal = FALSE`; strand-aware `gap > 50 nt` cross-study clustering).
   - **`stage2_bigwig/`** — Aligned BAM to normalized cell-type BigWig coverage tracks (`samtools` environment per `envs/samtools.yml`).
   - **`stage3_gsm_export/`** — Sample-level (GSM) APA summary exports.
   - **`stage4_mechanism/`** — `cis`-regulatory RBP and miRNA annotation tracks (FIMO motif scanning, TargetScan/miRanda prediction, and Spearman correlation of factor expression vs target PDUI across child cell-type strata).

2. **Platform-Specific FASTQ-to-BAM Reconstruction (`fastq_to_bam/`)**
   - Full set of alignment, technical-read reconstruction, SRA download, BAM repair, and matrix-to-H5 conversion scripts across 10x Genomics 3' (Cell Ranger), BD Rhapsody (STARsolo 1MM), Drop-seq (STARsolo), and general 3'-tag protocols.

3. **Pinned Software Environments (`envs/`) & Reusable Templates (`templates/`, `utils/`)**
   - `envs/r442.yml` (R v4.4.2 production environment), `envs/samtools.yml`, `envs/celloracle.yml`, and `envs/rlibs_seuratV5_versions.tsv` (exact per-package versions of the shared Seurat v5 / Bioconductor library).

4. **Reference & Reproducibility Notes**
   - **Reference files**: **PolyASite v3.0** (Moon et al., *Nucleic Acids Research* 2025; `atlas.clusters.3.0.GRCh38.GENCODE_42.bed`, 18,432,135 human PASs) for internal-priming rescue and concordance (54.9% ±25 nt; 37.7% → 90.1% across study-recurrence bins), cross-validated against independent **PolyA_DB v3.2** (liftOver to GRCh38; 1.89% all sites, 14.79% in 3'UTRs) and **PolyA_DB v4.1** (Yu et al., *Nucleic Acids Research* 2026; hg38-native; `v4.Max` 5.36% all / 20.19% 3'UTR, `v4.Main` 1.88% all / 16.46% 3'UTR); GENCODE v44 gene annotations; `TxDb.Hsapiens.UCSC.hg38.knownGene` / `BSgenome.Hsapiens.UCSC.hg38` v1.4.5.
   - **Environment setup**: Run `conda env create -f envs/r442.yml` and install the R/Bioconductor package versions listed in `envs/rlibs_seuratV5_versions.tsv` (`requirements.txt` covers auxiliary Python utilities).
