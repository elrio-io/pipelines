# Adapted from nf-core/differentialabundance 2.0.0 (modules/nf-core/deseq2/differential,
# modules/nf-core/custom/filterdifferentialtable and modules/nf-core/custom/tabulartogseacls).
# Its license:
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

# Compares two groups of samples with DESeq2.
#
#   Rscript compare.R id=<comparison> checked=<folder of check.R> counts=<filtered counts> \
#     shrink=true min_fold_change=2 max_padj=0.05 permutation=auto \
#     results=… changed=… details=<folder>
#
# The folder gets what the report and GSEA need.

suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
opt <- as.list(setNames(sub("^[^=]*=", "", args), sub("=.*", "", args)))

threshold <- function(name, from, to) {
  value <- suppressWarnings(as.numeric(opt[[name]]))
  if (is.na(value) || value < from || value > to) {
    stop(name, " must be a number from ", from, if (is.finite(to)) paste(" to", to) else " up", ", not \"", opt[[name]], "\"", call. = FALSE)
  }
  value
}
min_fold_change <- threshold("min_fold_change", 1, Inf)
max_padj <- threshold("max_padj", 0, 1)

read_text <- function(name) {
  read.delim(
    file.path(opt$checked, name), colClasses = "character", check.names = FALSE, quote = "", comment.char = "",
    na.strings = character()
  )
}
read_matrix <- function(path) {
  as.matrix(read.delim(path, row.names = 1, check.names = FALSE, quote = "", comment.char = ""))
}

samples <- read_text("samples.tsv")
comparison <- read_text("comparisons.tsv")
comparison <- comparison[comparison$id == opt$id, ]
genes <- read_text("genes.tsv")
counts <- read_matrix(opt$counts)[, samples$sample, drop = FALSE]

# DESeq2 takes only some characters in the names of columns and groups, so the model has
# its own: group and block1, block2, …, with levels g1, g2, ….
number_levels <- function(x) factor(paste0("g", match(x, unique(x))))
blocking <- trimws(strsplit(comparison$blocking, ";")[[1]])
about <- data.frame(row.names = samples$sample)
for (i in seq_along(blocking)) about[[paste0("block", i)]] <- number_levels(samples[[blocking[i]]])
groups <- samples[[comparison$variable]]
about$group <- number_levels(groups)
level_of <- function(name) paste0("g", match(name, unique(groups)))
size_of <- function(name) sum(groups == name)

dds <- DESeqDataSetFromMatrix(round(counts), about, reformulate(names(about), intercept = FALSE))
lengths_file <- file.path(opt$checked, "lengths.tsv")
if (file.exists(lengths_file)) {
  gene_lengths <- read_matrix(lengths_file)[rownames(counts), colnames(counts), drop = FALSE]
  dimnames(gene_lengths) <- dimnames(dds)
  assays(dds)[["avgTxLength"]] <- gene_lengths
}
dds <- DESeq(dds)
contrast <- c("group", level_of(comparison$target), level_of(comparison$reference))
result <- if (opt$shrink == "true") lfcShrink(dds, contrast = contrast, type = "ashr") else results(dds, contrast = contrast)

table <- data.frame(
  gene_id = rownames(result), gene_name = genes$gene_name[match(rownames(result), genes$gene_id)],
  as.data.frame(result), check.names = FALSE
)
table <- table[order(table$padj, table$pvalue, table$gene_id), ]
write_table <- function(table, path) write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE)
write_table(table, opt$results)
changed <- !is.na(table$padj) & table$padj <= max_padj & abs(table$log2FoldChange) >= log2(min_fold_change)
write_table(table[changed, ], opt$changed)

dir.create(opt$details)
png(file.path(opt$details, "dispersion.png"), width = 1200, height = 1000, res = 180, type = "cairo")
par(mar = c(4.2, 4.2, 0.5, 0.5))
plotDispEsts(dds)
invisible(dev.off())

# The rest is for GSEA. It knows nothing of blocking, so the normalized counts that it gets
# are without the differences between blocks. Those are estimated together with the groups by
# a linear fit to the logarithms, as removeBatchEffect of limma does.
values <- counts(dds, normalized = TRUE)
if (length(blocking) > 0) {
  logs <- log2(values + 0.5)
  model <- model.matrix(design(dds), as.data.frame(colData(dds)))
  in_blocks <- grepl("^block", colnames(model))
  effects <- t(lm.fit(model, t(logs))$coefficients)
  of_blocks <- effects[, in_blocks, drop = FALSE] %*% t(model[, in_blocks, drop = FALSE])
  values <- pmax(2^(logs - of_blocks + rowMeans(of_blocks)) - 0.5, 0)
}
gct <- file.path(opt$details, "values.gct")
writeLines(c("#1.2", paste(dim(values), collapse = "\t"), paste(c("NAME", "DESCRIPTION", colnames(values)), collapse = "\t")), gct)
write.table(
  data.frame(rownames(values), "NA", values), gct,
  append = TRUE, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

# The group of each sample, the two to compare, and what to shuffle. GSEA can't measure a
# difference with fewer than 3 samples in a group. Its own guide says to shuffle genes when a
# group has fewer than 7, because so few samples can be shuffled in only a few ways. A name
# becomes part of file names there.
words <- make.unique(gsub("^_+|_+$", "", gsub("[^A-Za-z0-9.]+", "_", unique(groups))), sep = "_")
words[words == ""] <- paste0("group", which(words == ""))
word_of <- function(name) words[match(name, unique(groups))]
writeLines(
  c(paste(length(groups), length(words), 1), paste(c("#", words), collapse = " "), paste(word_of(groups), collapse = " ")),
  file.path(opt$details, "groups.cls")
)
smallest <- min(size_of(comparison$target), size_of(comparison$reference))
permutation <- if (smallest < 3) "nothing" else if (opt$permutation != "auto") opt$permutation else if (smallest >= 7) "samples" else "genes"
writeLines(
  c(word_of(comparison$target), word_of(comparison$reference), permutation, comparison$target, comparison$reference),
  file.path(opt$details, "gsea.txt")
)
