# MMP/TIMP Axis in Flexor Tendon Adhesion and Dupuytren's Disease

Independent study (Bio 593) analyzing the matrix metalloproteinase (MMP) family and its tissue inhibitors (TIMPs) in flexor tendon adhesion and hand fibrosis, using public transcriptomic data.

## Summary

TIMP3, a broad-spectrum MMP inhibitor, is reproducibly reduced in fibrotic tissue across mouse tendon healing and human Dupuytren's disease. The reduction is localized to fibroblasts and occurs against a background of broad MMP induction, making loss of TIMP3 a candidate contributor to the shift toward fibrotic remodeling.

- **Mouse flexor tendon, injured vs. uninjured** — TIMP3 (and TIMP4) down; most MMPs strongly up
- **Timing (2 vs. 4 weeks)** — TIMP3 suppression is sustained, not an early-only event, while MMP induction intensifies into the remodeling phase
- **Human Dupuytren's tissue, bulk** — TIMP3 down
- **Human Dupuytren's fibroblasts, single-cell** — TIMP3 down; MMP2 and MMP14 up in the same cells

In the reduced-adhesion PAI-1 (Serpine1) knockout, the MMP/TIMP transcriptome is largely unchanged, consistent with PAI-1 acting on protease activity rather than on gene expression.

## Data (downloaded from GEO, not included in repo)

- GSE125026 — mouse flexor tendon RNA-seq (bulk)
- GSE75152 — human Dupuytren's microarray (bulk)
- GSE173252 — human Dupuytren's single-cell RNA-seq

## Scripts

- `analysis.R` — mouse bulk RNA-seq (DESeq2) and human microarray (limma) differential expression
- `singlecell.R` — single-cell analysis (Seurat), enrichment, and single-cell figures

## Results

- `GSE125026_coldata.csv` — verified sample-to-condition map for the mouse data
- `DE_WT_2wk_vs_uninjured.csv`, `DE_WT_4wk_vs_uninjured.csv`, `DE_PAI1_vs_WT_2wk.csv` — mouse differential-expression tables
- `GSE173252_fibroblast_DD_vs_SF_allgenes.csv` — single-cell DD vs. fascia fibroblast differential expression
- `enrichment_UP_in_DD.csv` — GO enrichment for genes up-regulated in Dupuytren fibroblasts
- `Fig2`–`Fig5` (PNG) — MMP/TIMP family, healing time-course, single-cell volcano, and enrichment figures

## Exploratory (not in the manuscript)

The `L1000*` files are from an earlier drug-repurposing screen (L1000CDS2) that is retained here for reference but is not part of the current paper.
