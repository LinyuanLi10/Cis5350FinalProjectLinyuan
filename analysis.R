options(timeout = 3600)

bioc <- c("DESeq2", "rtracklayer", "GenomicRanges", "rhdf5")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in bioc) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)
cran <- c("data.table", "ggplot2")
for (p in cran) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

suppressPackageStartupMessages({
  library(DESeq2); library(rtracklayer); library(GenomicRanges)
  library(rhdf5); library(data.table); library(ggplot2)
})

dir.create("data", showWarnings = FALSE)
dir.create("refs", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

samples <- data.frame(
  sample = c("HepG2_CTRL_Rep1","HepG2_CTRL_Rep2","HepG2_NUT_Rep1","HepG2_NUT_Rep2"),
  condition = c("CTRL","CTRL","NUT","NUT")
)
samples$file <- file.path("data", paste0(samples$sample, ".h5"))

ftp <- "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8559nnn"
downloads <- c(
  "HepG2_CTRL_Rep1.h5" = paste0(ftp, "/GSM8559215/suppl/GSM8559215_01_abundance.h5"),
  "HepG2_CTRL_Rep2.h5" = paste0(ftp, "/GSM8559235/suppl/GSM8559235_21_abundance.h5"),
  "HepG2_NUT_Rep1.h5"  = paste0(ftp, "/GSM8559216/suppl/GSM8559216_02_abundance.h5"),
  "HepG2_NUT_Rep2.h5"  = paste0(ftp, "/GSM8559236/suppl/GSM8559236_22_abundance.h5")
)
for (f in names(downloads)) {
  dest <- file.path("data", f)
  if (!file.exists(dest) || file.size(dest) < 1e5) download.file(downloads[f], dest, mode = "wb", quiet = TRUE)
}
peaks_file <- "data/HepG2_p53_peaks.bed.gz"
if (!file.exists(peaks_file) || file.size(peaks_file) < 1e3)
  download.file(paste0(ftp, "/GSM8559141/suppl/GSM8559141_HepG2_peaks.bed.gz"), peaks_file, mode = "wb", quiet = TRUE)
gtf_file <- "refs/gencode.v46.annotation.gtf.gz"
if (!file.exists(gtf_file) || file.size(gtf_file) < 1e6)
  download.file("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz", gtf_file, mode = "wb", quiet = TRUE)

gtf <- import(gtf_file)
tx <- gtf[gtf$type == "transcript"]
tx2gene <- data.frame(TXNAME = sub("\\..*$","",tx$transcript_id), GENEID = sub("\\..*$","",tx$gene_id))
gene_symbol <- setNames(tx$gene_name, tx2gene$GENEID)

read_h5 <- function(f) list(
  counts = as.numeric(h5read(f, "est_counts")),
  eff    = as.numeric(h5read(f, "aux/eff_lengths")),
  ids    = sub("\\..*$","", as.character(h5read(f, "aux/ids")))
)
h5 <- lapply(samples$file, read_h5)
tx_ids <- h5[[1]]$ids
counts_mat <- sapply(h5, function(x) x$counts)
eff_mat    <- sapply(h5, function(x) x$eff)
colnames(counts_mat) <- samples$sample

rate <- counts_mat / eff_mat
rate[!is.finite(rate)] <- 0
tpm <- sweep(rate, 2, colSums(rate), "/") * 1e6
scaledTPM <- sweep(tpm, 2, colSums(counts_mat) / 1e6, "*")

gene <- tx2gene$GENEID[match(tx_ids, tx2gene$TXNAME)]
keep <- !is.na(gene)
gene_counts <- rowsum(scaledTPM[keep, ], group = gene[keep])

coldata <- data.frame(condition = factor(samples$condition, levels = c("CTRL","NUT")), row.names = samples$sample)
dds <- DESeqDataSetFromMatrix(round(gene_counts), coldata, design = ~ condition)
dds <- dds[rowSums(counts(dds)) > 0, ]
dds <- DESeq(dds)
res <- as.data.frame(results(dds, contrast = c("condition","NUT","CTRL")))
res$gene <- rownames(res)
res$symbol <- gene_symbol[res$gene]

tss <- promoters(tx, upstream = 2000, downstream = 2000)
tss$GENEID <- sub("\\..*$","",tx$gene_id)
peaks <- fread(peaks_file, header = FALSE, select = 1:3, col.names = c("chrom","start","end"))
peaks_gr <- GRanges(peaks$chrom, IRanges(peaks$start + 1, peaks$end))
hits <- findOverlaps(tss, peaks_gr)
res$promoter_p53_peak <- res$gene %in% unique(tss$GENEID[queryHits(hits)])

expr <- res[!is.na(res$log2FoldChange) & res$baseMean >= 10, ]
wp <- expr$log2FoldChange[expr$promoter_p53_peak]
np <- expr$log2FoldChange[!expr$promoter_p53_peak]
wt <- wilcox.test(wp, np, alternative = "greater")
summary_tbl <- data.frame(expressed_genes = nrow(expr), with_peak_n = length(wp), no_peak_n = length(np),
  with_peak_median = median(wp), no_peak_median = median(np),
  with_peak_mean = mean(wp), no_peak_mean = mean(np), wilcoxon_p = wt$p.value)
print(summary_tbl)
write.csv(summary_tbl, "results/summary_stats.csv", row.names = FALSE)
write.csv(res[order(res$padj), ], "results/deseq2_gene_results.csv", row.names = FALSE)

plot_data <- data.frame(log2FC = c(np, wp),
  group = factor(c(rep(sprintf("No promoter peak (n=%d)", length(np)), length(np)),
                   rep(sprintf("Promoter p53 peak (n=%d)", length(wp)), length(wp)))))
p <- ggplot(plot_data, aes(group, log2FC, fill = group)) +
  geom_violin(alpha = 0.35, colour = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("#9aa7b1","#d1495b")) +
  coord_cartesian(ylim = quantile(plot_data$log2FC, c(0.005, 0.997))) +
  labs(x = NULL, y = "log2 fold-change (Nutlin / control)",
       title = "HepG2: p53 promoter binding vs Nutlin-3a response",
       subtitle = sprintf("Wilcoxon one-sided P = %.1e", wt$p.value)) +
  theme_classic(base_size = 12) + theme(legend.position = "none")
ggsave("results/figure_main.pdf", p, width = 6, height = 5)
ggsave("results/figure_main.png", p, width = 6, height = 5, dpi = 200)
message("Done. Results saved in the results folder.")
