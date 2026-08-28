# scHDAPA Analysis Pipeline

Analysis pipeline for [scHDAPA](https://www.schdapa.com/) — a disease-oriented single-cell atlas of human alternative polyadenylation (APA).

## Overview

Each dataset is processed in four stages:

```
Stage 1: Cell annotation + frontend data (R)
Stage 2: BAM → BigWig tracks (Python + samtools)
Stage 3: GSM-level exports (R + Python)
Stage 4: RBP/miRNA mechanism tracks (Python + R)
```

Stages 2–4 depend only on Stage 1 and can run in parallel.

## Stage 1: Cell Annotation + DAPA Testing

**Entry point:** `stage1_annotation/04_run_full_pipeline.sh`

Sub-steps:
- `00_init_gse_directory.sh` — Initialize per-GSE directory structure
- `01_h5_transfer.sh` — Transfer H5 files
- `02_run_rna_pipeline.sh` — RNA modality: QC → doublet detection → ambient RNA removal → clustering → LLM annotation
- `03_run_apa_pipeline.sh` — APA modality: movAPA PAC calling → PDUI quantification → export
- `04b_add_scatter_pvalue.R` — **DAPA effect score computation and direction classification** ★

### DAPA Significance Rule

A signal is cataloged as a cell-level DAPA event when both APA effect-score indices exceed a threshold of 1 in opposite directions:

- **Lengthening:** log₂(dpas) > +1 AND log₂(ppas) < −1
- **Shortening:** log₂(dpas) < −1 AND log₂(ppas) > +1

where:
```
log₂(dpas) = log₂[(distal PAC usage_case + 1) / (distal PAC usage_control + 1)]
log₂(ppas) = log₂[(proximal PAC usage_case + 1) / (proximal PAC usage_control + 1)]
```
(pseudocount +1 on pooled usage counts; samples with <5 cells excluded)

In parallel, a sample-level Wilcoxon rank-sum test on per-sample PDUI is computed, with BH-adjusted P values recorded alongside the effect-based call.

## Stage 2: BigWig Tracks

**Entry point:** `stage2_bigwig/bam_to_bigwig_v6.py`

Converts aligned BAM files to normalized BigWig coverage tracks for genome-browser visualization.

## Stage 3: GSM-Level Exports

**Entry point:** `stage3_gsm_export/02_run_gsm_apa_exports.sh`

Per-sample (GSM) APA metrics export: PDUI stats, PAC counts, PAS distribution, GO enrichment, cell-type composition.

## Stage 4: RBP/miRNA Mechanism Tracks

**Entry point:** `stage4_mechanism/01_prepare_track_data.py`

Predicted miRNA binding sites (TargetScan v7.2) and RBP/CPA factor expression tracks per study.

## Templates

Reusable R templates called by the pipeline:

| Directory | Contents |
|---|---|
| `templates/rna/` | RNA modality: loading/QC, doublets, ambient removal, clustering, LLM annotation |
| `templates/apa/` | APA modality: merge, movAPA calling, cell-type specificity, APAinfo export, correlation, GLM |

## Requirements

### R packages
- Seurat (≥5.0)
- movAPA
- ggplot2, dplyr, tidyr
-SeuratObject

### Python packages
- pysam
- numpy, pandas, scipy
- matplotlib

### System
- samtools (≥1.17)
- bedtools (≥2.30)

See `PIPELINE_GUIDE.md` for detailed environment setup and execution instructions.

## Data Sources

Source datasets are obtained from:
- [GEO](https://www.ncbi.nlm.nih.gov/geo/)
- [DISCO](https://www.immunesinglecell.org/)
- [TISCH2](https://tisch.comp-genomics.org/)
- [CancerSEA](http://biocc.hrbmu.edu.cn/CancerSEA/)
- [DiSignAtlas](https://disignat.biomix.cn.edu.cn/)

## Citation

If you use this pipeline, please cite:
```
Meng Z, et al. scHDAPA: a disease-oriented single-cell atlas of human alternative polyadenylation.
```

## License

MIT License

## Contact

For questions, please open a [GitHub Issue](https://github.com/zijunmeng/analysis_scHDAPA/issues).
