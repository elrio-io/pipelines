# Adapted from nf-core/differentialabundance 2.0.0 (modules/nf-core/custom/matrixfilter,
# modules/nf-core/deseq2/differential and modules/nf-core/custom/tabulartogsea*). Its
# license:
#
# MIT License
#
# Copyright (c) The nf-core/differentialabundance team
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

# Leaves out the genes with hardly any reads, and makes the counts of different samples
# comparable: for charts and for GSEA. DESeq2 itself starts from the filtered counts.
#
#   Rscript normalize.R checked=<folder of check.R> min_count=1 min_samples=1 \
#     normalized=… stabilized=… size_factors=… details=<folder>
#
# The folder gets the filtered counts, and what GSEA needs.

suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
opt <- as.list(setNames(sub("^[^=]*=", "", args), sub("=.*", "", args)))

read_matrix <- function(name) {
  as.matrix(read.delim(file.path(opt$checked, name), row.names = 1, check.names = FALSE, quote = "", comment.char = ""))
}
write_matrix <- function(matrix, path) {
  table <- data.frame(gene_id = rownames(matrix), matrix, check.names = FALSE)
  write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

counts <- read_matrix("counts.tsv")
keep <- rowSums(counts >= as.numeric(opt$min_count)) >= as.numeric(opt$min_samples)
message("Kept ", sum(keep), " of ", length(keep), " genes")
counts <- counts[keep, , drop = FALSE]
if (!any(keep)) {
  stop("No gene has at least ", opt$min_count, " reads in at least ", opt$min_samples, " samples. Lower min_count or min_samples", call. = FALSE)
}
if (!any(rowSums(round(counts) == 0) == 0)) {
  stop("No gene that was kept has reads in every sample, so the samples can't be compared. Look for a sample with very few reads", call. = FALSE)
}
dir.create(opt$details)
write_matrix(counts, file.path(opt$details, "filtered_counts.tsv"))

dds <- DESeqDataSetFromMatrix(round(counts), data.frame(row.names = colnames(counts)), ~ 1)
has_lengths <- file.exists(file.path(opt$checked, "lengths.tsv"))
if (has_lengths) {
  gene_lengths <- read_matrix("lengths.tsv")[rownames(counts), , drop = FALSE]
  dimnames(gene_lengths) <- dimnames(dds)
  assays(dds)[["avgTxLength"]] <- gene_lengths
}
dds <- estimateSizeFactors(dds)
normalized <- counts(dds, normalized = TRUE)
write_matrix(normalized, opt$normalized)

# See https://support.bioconductor.org/p/97676/
size_factors <- if (has_lengths) estimateSizeFactorsForMatrix(counts(dds) / gene_lengths) else sizeFactors(dds)
write.table(
  data.frame(sample = colnames(dds), reads = round(colSums(counts)), size_factor = size_factors),
  opt$size_factors, sep = "\t", quote = FALSE, row.names = FALSE
)

# vst estimates from 1,000 genes with enough reads. With fewer, DESeq2 says to use them all.
stabilize <- if (sum(rowMeans(normalized) > 5) >= 1000) vst else varianceStabilizingTransformation
write_matrix(assay(stabilize(dds, blind = TRUE)), opt$stabilized)

# GSEA's own formats: the values, and which name each gene ID has.
gct <- file.path(opt$details, "normalized.gct")
writeLines(c(
  "#1.2", paste(dim(normalized), collapse = "\t"), paste(c("NAME", "DESCRIPTION", colnames(normalized)), collapse = "\t")
), gct)
write.table(
  data.frame(rownames(normalized), "NA", normalized), gct,
  append = TRUE, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)
genes <- read.delim(file.path(opt$checked, "genes.tsv"), colClasses = "character", quote = "", comment.char = "", na.strings = character())
write.table(
  data.frame("Probe Set ID" = genes$gene_id, "Gene Symbol" = genes$gene_name, "Gene Title" = "NA", check.names = FALSE),
  file.path(opt$details, "names.chip"), sep = "\t", quote = FALSE, row.names = FALSE
)
