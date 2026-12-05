# ── Single-cell analysis: GSE173252 Dupuytren (TIMP3 in fibroblasts) ──
library(Seurat); library(R.utils)

# ---- Load the pre-processed Seurat object (first-time setup only) ----
# The GEO file was double-gzipped, so it was unpacked twice, updated to the
# current Seurat structure, and saved as dd_seurat.rds. Raw data is not in the repo.
# R.utils::gunzip("GSE173252/GSE173252_dd.rds.gz", destname="GSE173252/dd_unzipped",
#                 remove=FALSE, overwrite=TRUE)
# R.utils::gunzip("GSE173252/dd_unzipped", destname="GSE173252/dd_final.rds",
#                 remove=FALSE, overwrite=TRUE)
# dd <- UpdateSeuratObject(readRDS("GSE173252/dd_final.rds"))
# saveRDS(dd, "GSE173252/dd_seurat.rds")

# ---- Fibroblast DE: DD vs non-pathogenic fascia ----
# Rebuilds the table only if the raw object is present; otherwise the committed
# CSV is used by the figures below.
if (file.exists("GSE173252/dd_seurat.rds")) {
  dd    <- readRDS("GSE173252/dd_seurat.rds")
  fibro <- subset(dd, subset = annotation == "Mesenchyme")
  fibro <- subset(fibro, subset = source %in% c("DD", "SF"))
  DefaultAssay(fibro) <- "RNA"; fibro <- NormalizeData(fibro); Idents(fibro) <- "source"
  de_all <- FindMarkers(fibro, ident.1 = "DD", ident.2 = "SF",
                        min.pct = 0.1, logfc.threshold = 0.25)
  write.csv(de_all, "GSE173252_fibroblast_DD_vs_SF_allgenes.csv")
}

# ---- Enrichment + Figures 4 and 5 (read the fibroblast DE table) ----
library(enrichR); library(ggplot2)
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel", type = "binary")
library(ggrepel)
theme_set(theme_bw(base_size = 12))

de <- read.csv("GSE173252_fibroblast_DD_vs_SF_allgenes.csv", row.names = 1)

up  <- rownames(de)[de$p_val_adj < 0.05 & de$avg_log2FC > 0.5]
enr <- enrichr(up, "GO_Biological_Process_2023")[["GO_Biological_Process_2023"]]
write.csv(enr, "enrichment_UP_in_DD.csv", row.names = FALSE)

## Figure 4 — DD vs fascia fibroblast volcano
de$gene <- rownames(de); de$padj <- de$p_val_adj; de$padj[de$padj == 0] <- 1e-300
de$lab  <- ifelse(de$gene %in% c("TIMP3","MMP2","MMP14","POSTN","ADAM12","COL5A1","TNC"), de$gene, NA)
de$dir  <- ifelse(de$padj < 0.05 & de$avg_log2FC >  0.5, "Up in DD",
                  ifelse(de$padj < 0.05 & de$avg_log2FC < -0.5, "Down in DD", "ns"))
ggplot(de, aes(avg_log2FC, -log10(padj), color = dir)) +
  geom_point(alpha = .5, size = 1) +
  scale_color_manual(values = c("Up in DD"="#C0392B","Down in DD"="#2980B9","ns"="grey80")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = 2, color = "grey60") +
  geom_text_repel(aes(label = lab), color = "black", size = 3.5, max.overlaps = Inf) +
  labs(x = "log2 fold-change (DD vs non-pathogenic fascia)", y = "-log10 adjusted p",
       color = NULL, title = "Dupuytren fibroblasts (single-cell)")
ggsave("Fig4_volcano.png", width = 7, height = 5.5, dpi = 300)

## Figure 5 — GO enrichment
top <- enr[order(enr$Adjusted.P.value), ][1:10, ]; top$Term <- gsub("\\(GO:.*\\)", "", top$Term)
ggplot(top, aes(reorder(Term, -Adjusted.P.value), -log10(Adjusted.P.value))) +
  geom_col(fill = "#C0392B") + coord_flip() +
  labs(x = NULL, y = "-log10 adjusted p", title = "Enriched processes, up in DD fibroblasts")
ggsave("Fig5_enrichment.png", width = 8, height = 4.5, dpi = 300)