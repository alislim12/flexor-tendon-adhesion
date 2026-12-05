# analysis.R — bulk MMP/TIMP analysis in flexor tendon adhesion
#   Mouse flexor tendon (GSE125026, RNA-seq)      -> DESeq2
#   Human Dupuytren's disease (GSE75152, array)   -> limma
# Produces the DE_*.csv tables, GSE125026_coldata.csv, and Figures 2 and 3.

library(DESeq2); library(GEOquery); library(limma); library(ggplot2)
theme_set(theme_bw(base_size = 12))
options(timeout = 600, download.file.method.GEOquery = "libcurl")

## ============ 1. Mouse flexor tendon (GSE125026) ============

# Count-matrix columns are opaque sample codes in a different order from GEO,
# so match each column to its GEO sample by the code embedded in the title
# (the token before "_R1"). This is the step that fixes the earlier label scramble.
counts  <- read.delim("GSE125026/GSE125026_deSeq2_counts.txt.gz",
                      row.names = 1, check.names = FALSE)
pheno   <- pData(getGEO("GSE125026", GSEMatrix = TRUE, getGPL = FALSE)[[1]])
titles  <- pheno$title

code <- sub("_R1$", "", sub("^.*\\s", "", titles))
grp  <- ifelse(grepl("^WT", titles), "WT", "PAI1")
con  <- ifelse(grepl("UNINJ", titles), "uninjured",
               ifelse(grepl("2wPL",  titles), "inj_2wk",
                      ifelse(grepl("4wPL",  titles), "inj_4wk", NA)))

keyn <- function(x) gsub("O", "0", toupper(x))          # letter-O vs zero, case-proof
idx  <- match(keyn(colnames(counts)), keyn(code))
stopifnot(!any(is.na(idx)))                             # every column must find its sample

coldata <- data.frame(row.names = colnames(counts),
                      genotype = grp[idx], condition = con[idx])
counts  <- round(as.matrix(counts))
write.csv(data.frame(sample = rownames(coldata), coldata),
          "GSE125026_coldata.csv", row.names = FALSE)

run_contrast <- function(keep, factor_col, ref, test) {
  cd <- coldata[keep, , drop = FALSE]
  cd[[factor_col]] <- relevel(factor(cd[[factor_col]]), ref = ref)
  d  <- DESeqDataSetFromMatrix(counts[, keep], cd, as.formula(paste0("~", factor_col)))
  d  <- DESeq(d[rowSums(counts(d)) >= 10, ])
  as.data.frame(results(d, contrast = c(factor_col, test, ref)))
}
res2 <- run_contrast(coldata$genotype=="WT" & coldata$condition %in% c("uninjured","inj_2wk"),
                     "condition", "uninjured", "inj_2wk")
res4 <- run_contrast(coldata$genotype=="WT" & coldata$condition %in% c("uninjured","inj_4wk"),
                     "condition", "uninjured", "inj_4wk")
resk <- run_contrast(coldata$condition=="inj_2wk", "genotype", "WT", "PAI1")
write.csv(res2, "DE_WT_2wk_vs_uninjured.csv")
write.csv(res4, "DE_WT_4wk_vs_uninjured.csv")
write.csv(resk, "DE_PAI1_vs_WT_2wk.csv")

## Figure 2 — MMP/TIMP family, 2 wk vs 4 wk
mmps <- grep("^(Mmp|Timp)", rownames(counts), value = TRUE)
fam  <- function(df, label) { g <- intersect(mmps, rownames(df))
data.frame(gene = g, log2FC = df[g,"log2FoldChange"], week = label) }
f2 <- rbind(fam(res2,"2 weeks"), fam(res4,"4 weeks"))
allg <- union(fam(res2,"")$gene, fam(res4,"")$gene)
f2$gene <- factor(f2$gene, levels = allg[order(res4[allg,"log2FoldChange"])])
f2 <- f2[!is.na(f2$log2FC), ]
ggplot(f2, aes(gene, log2FC, fill = week)) +
  geom_col(position = "dodge") + coord_flip() + geom_hline(yintercept = 0, color = "grey50") +
  scale_fill_manual(values = c("2 weeks"="#E69F00","4 weeks"="#C0392B")) +
  labs(x = NULL, y = "log2 fold-change vs uninjured", fill = NULL,
       title = "MMP/TIMP family in healing mouse tendon")
ggsave("Fig2_mmp_family_2v4wk.png", width = 7, height = 7, dpi = 300)

## Figure 3 — WT time-course
wt  <- coldata$genotype == "WT"
cdw <- coldata[wt, ]; cdw$condition <- factor(cdw$condition, levels = c("uninjured","inj_2wk","inj_4wk"))
normc <- counts(DESeq(DESeqDataSetFromMatrix(counts[,wt], cdw, ~condition)), normalized = TRUE)
genes3 <- c("Timp3","Timp4","Mmp2","Mmp9")
f3 <- do.call(rbind, lapply(genes3, function(g)
  data.frame(gene = g, condition = cdw$condition, expr = log2(normc[g,] + 1))))
f3$condition <- factor(f3$condition, levels = c("uninjured","inj_2wk","inj_4wk"),
                       labels = c("Uninjured","2 wk","4 wk"))
f3$gene <- factor(f3$gene, levels = genes3)
ggplot(f3, aes(condition, expr, group = gene)) +
  geom_jitter(width = .06, alpha = .5, color = "grey40") +
  stat_summary(fun = mean, geom = "line",  color = "#C0392B", linewidth = 1) +
  stat_summary(fun = mean, geom = "point", color = "#C0392B", size = 2.5) +
  facet_wrap(~gene, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = "log2 normalized counts",
       title = "Sustained TIMP3/TIMP4 suppression vs rising MMPs")
ggsave("Fig3_timecourse.png", width = 11, height = 3.2, dpi = 300)

## ============ 2. Human Dupuytren's disease, bulk (GSE75152) ============
gse75 <- getGEO("GSE75152", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
expr  <- exprs(gse75); ph <- pData(gse75); fd <- fData(gse75)
src   <- names(which(sapply(ph, function(x) any(grepl("Dupuytren", x, ignore.case = TRUE)))))[1]
group <- factor(ifelse(grepl("Dupuytren", ph[[src]], ignore.case = TRUE), "DD", "control"),
                levels = c("control","DD"))
stopifnot(all(table(group) == 12))
if (max(expr, na.rm = TRUE) > 50) expr <- log2(expr + 1)
tt    <- topTable(eBayes(lmFit(expr, model.matrix(~ group))), coef = 2, number = Inf)
probe <- rownames(fd)[which(fd$Symbol == "TIMP3")]
print(tt[probe, c("logFC","P.Value","adj.P.Val")])      # TIMP3: logFC ~ -1.09, p ~ 0.0096
