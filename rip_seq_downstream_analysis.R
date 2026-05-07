#RIP-seq analysis
# Load required libraries
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(openxlsx)
  library(topGO)
  library(stringr)
})

#sample metadata
sample_names <- c("Input_WT_rep1",    "Input_WT_rep2",
                  "Input_MutA_rep1",  "Input_MutA_rep2",
                  "Input_MutB_rep1",  "Input_MutB_rep2",
                  "Input_MutC_rep1",  "Input_MutC_rep2",
                  "IP_WT_rep1",       "IP_WT_rep2",
                  "IP_MutA_rep1",     "IP_MutA_rep2",
                  "IP_MutB_rep1",     "IP_MutB_rep2",
                  "IP_MutC_rep1",     "IP_MutC_rep2")
samples <- data.frame(
  sample    = sample_names,
  genotype  = factor(c(rep("WT", 2), rep("MutA", 2), rep("MutB", 2), rep("MutC", 2),
                       rep("WT", 2), rep("MutA", 2), rep("MutB", 2), rep("MutC", 2)),
                     levels = c("WT", "MutA", "MutB", "MutC")),
  condition = factor(c(rep("Input", 8), rep("IP", 8)),
                     levels = c("Input", "IP")),
  replicate = factor(rep(c("rep1", "rep2"), 8)),
  row.names = sample_names,
  stringsAsFactors = FALSE
)


fc <- read.csv("all_samples_counts.csv", check.names = FALSE, stringsAsFactors = FALSE)
count_cols <- sample_names
counts <- fc[,count_cols]
rownames(counts) <- fc$Geneid

cat("Dimensions:", nrow(counts), "genes x", ncol(counts), "samples\n")
cat("Any NA rownames:", any(is.na(rownames(counts))), "\n")
cat("Duplicated rownames:", any(duplicated(rownames(counts))), "\n")

#DGEList object
y <- DGEList(counts=counts,
             samples=samples,
             group=samples$condition)

cat("Before filtering:", nrow(y), "genes\n")

# Filter genes with CPM > 1 in at least 2 samples per condition
ip_idx <- which(samples$condition=="IP")
input_idx <- which(samples$condition=="Input")
keep_ip <- rowSums(cpm(y)[,ip_idx] > 1) >=2
keep_input <- rowSums(cpm(y)[,input_idx] > 1) >=2
keep <- keep_ip | keep_input
y <- y[keep,,keep.lib.sizes= FALSE]

cat("After filtering:", nrow(y), "genes retained\n")

#TMM normalisation
y <- calcNormfactors(y, method="TMM")
print(y$samples[, c("norm.factors", "lib.size")])

#building design matrix
GC <- paste(y$samples$genotype,y$samples$condition,sep=".")
GC <- factor(GC, levels=c("WT.Input", "WT.IP",
                          "MutA.Input", "MutA.IP",
                          "MutB.Input", "MutB.IP",
                          "MutC.Input", "MutC.IP"))
y$samples$GC <- GC
design <- model.matrix(~0 + GC)
colnames(design)   # verify column names before makeContrasts

v <- voom(y,design,plot=TRUE)

#PCA plot (based on CPM normalised values)

pca <- prcomp(t(v$E), scale. = TRUE)
pct_var <- round(summary(pca)$importance[2, 1:2] * 100, 1)
pca_df <- data.frame(
  PC1       = pca$x[, 1], #pca$x stores values for each PCA
  PC2       = pca$x[, 2],
  condition = samples$condition,
  genotype  = samples$genotype,
  label     = rownames(samples)
)

ggplot(pca_df, aes(PC1, PC2, color = condition, shape = genotype, label = label)) +
  geom_point(size = 4) +
  geom_text_repel(size = 3, show.legend = FALSE) +
  scale_color_manual(values = c("Input" = "blue", "IP" = "red")) +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(title = "PCA: All Samples",
       x     = paste0("PC1 (", pct_var[1], "%)"),
       y     = paste0("PC2 (", pct_var[2], "%)"),
       color = "Condition", shape = "Genotype")

ggsave("figures/PCA_all_samples.tiff", width = 7, height = 5, dpi = 300)

#fitting the linear model and contrasts
fit <- lmfit(v,design)

cont.matrix <- makeContrasts(
  # Enrichment within each genotype (IP vs Input)
  WT_enriched     = GCWT.IP     - GCWT.Input,
  MutA_enriched   = GCMutA.IP   - GCMutA.Input,
  MutB_enriched   = GCMutB.IP   - GCMutB.Input,
  MutC_enriched   = GCMutC.IP   - GCMutC.Input,
  # Differential binding vs WT
  MutA_vs_WT      = (GCMutA.IP - GCMutA.Input) - (GCWT.IP - GCWT.Input),
  MutB_vs_WT      = (GCMutB.IP - GCMutB.Input) - (GCWT.IP - GCWT.Input),
  MutC_vs_WT      = (GCMutC.IP - GCMutC.Input) - (GCWT.IP - GCWT.Input),
  # Differential binding between mutants
  MutC_vs_MutA    = (GCMutC.IP - GCMutC.Input) - (GCMutA.IP - GCMutA.Input),
  MutC_vs_MutB    = (GCMutC.IP - GCMutC.Input) - (GCMutB.IP - GCMutB.Input),
  levels = design
)

fit2 <- contrasts.fit(fit,cont.matrix)
fit2 <- eBayes(fit2)

#extract results

extract_results <- function(fit2, coef_name) {
  res    <- topTable(fit2, coef = coef_name, number = Inf, sort.by = "P")
  gained <- subset(res, adj.P.Val < 0.05 & logFC >  1)
  lost   <- subset(res, adj.P.Val < 0.05 & logFC < -1)
  list(all = res, gained = gained, lost = lost)
}

res_WT_enriched  <- extract_results(fit2, "WT_enriched")
res_MutA_enr     <- extract_results(fit2, "MutA_enriched")
res_MutB_enr     <- extract_results(fit2, "MutB_enriched")
res_MutC_enr     <- extract_results(fit2, "MutC_enriched")
res_MutA_vs_WT   <- extract_results(fit2, "MutA_vs_WT")
res_MutB_vs_WT   <- extract_results(fit2, "MutB_vs_WT")
res_MutC_vs_WT   <- extract_results(fit2, "MutC_vs_WT")
res_MutC_vs_MutA <- extract_results(fit2, "MutC_vs_MutA")
res_MutC_vs_MutB <- extract_results(fit2, "MutC_vs_MutB")


res_WT_enriched$all     # full results table
res_WT_enriched$gained  # gained genes dataframe
res_WT_enriched$lost    # lost genes dataframe


cat("WT enriched:       gained =", nrow(res_WT_enriched$gained),  "lost =", nrow(res_WT_enriched$lost),  "\n")
cat("MutA enriched:     gained =", nrow(res_MutA_enr$gained),     "lost =", nrow(res_MutA_enr$lost),     "\n")
cat("MutB enriched:     gained =", nrow(res_MutB_enr$gained),     "lost =", nrow(res_MutB_enr$lost),     "\n")
cat("MutC enriched:     gained =", nrow(res_MutC_enr$gained),     "lost =", nrow(res_MutC_enr$lost),     "\n")
cat("MutA vs WT:        gained =", nrow(res_MutA_vs_WT$gained),   "lost =", nrow(res_MutA_vs_WT$lost),   "\n")
cat("MutB vs WT:        gained =", nrow(res_MutB_vs_WT$gained),   "lost =", nrow(res_MutB_vs_WT$lost),   "\n")
cat("MutC vs WT:        gained =", nrow(res_MutC_vs_WT$gained),   "lost =", nrow(res_MutC_vs_WT$lost),   "\n")
cat("MutC vs MutA:      gained =", nrow(res_MutC_vs_MutA$gained), "lost =", nrow(res_MutC_vs_MutA$lost), "\n")
cat("MutC vs MutB:      gained =", nrow(res_MutC_vs_MutB$gained), "lost =", nrow(res_MutC_vs_MutB$lost), "\n")






