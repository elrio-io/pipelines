# Writes the report: one HTML file with its charts inside, which needs no internet.
#
#   Rscript report.R checked=<folder> size_factors=… stabilized=… report=… \
#     shrink=true min_fold_change=2 max_padj=0.05 min_count=1 min_samples=1 \
#     permutations=1000 seed=10
#
# in/results, in/details and in/gene_sets have a file or folder for
# each comparison. in/gene_sets is missing if no gene sets were given.

suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
opt <- as.list(setNames(sub("^[^=]*=", "", args), sub("=.*", "", args)))
colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#999999")
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank()))

read_text <- function(path, ...) {
  read.delim(path, check.names = FALSE, quote = "", comment.char = "", ...)
}
samples <- read_text(file.path(opt$checked, "samples.tsv"), colClasses = "character", na.strings = character())
comparisons <- read_text(file.path(opt$checked, "comparisons.tsv"), colClasses = "character", na.strings = character())
notes <- readLines(file.path(opt$checked, "notes.txt"))
size_factors <- read_text(opt$size_factors, colClasses = c("character", "numeric", "numeric"))
all_genes <- length(readLines(file.path(opt$checked, "genes.tsv"))) - 1
stabilized <- as.matrix(read_text(opt$stabilized, row.names = 1))
min_fold_change <- as.numeric(opt$min_fold_change)
max_padj <- as.numeric(opt$max_padj)

# HTML.
escape <- function(x) gsub("\"", "&quot;", gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x))))
image <- function(path, alt) {
  data <- system2("base64", c("-w0", shQuote(path)), stdout = TRUE)
  paste0("<img alt=\"", escape(alt), "\" src=\"data:image/png;base64,", data, "\">")
}
chart <- function(plot, alt, width = 7, height = 5) {
  path <- tempfile(fileext = ".png")
  ggsave(path, plot, width = width, height = height, dpi = 150, device = png, type = "cairo")
  image(path, alt)
}
html_table <- function(table) {
  number <- vapply(table, is.numeric, TRUE)
  cell <- function(tag, x, right) paste0("<", tag, ifelse(right, " class=\"n\"", ""), ">", x, "</", tag, ">")
  shown <- lapply(table, function(x) if (is.numeric(x)) ifelse(is.na(x), "–", trimws(formatC(x, digits = 3, format = "g", flag = "#", drop0trailing = TRUE))) else escape(x))
  rows <- do.call(paste0, Map(function(x, right) cell("td", x, right), shown, number))
  paste0(
    "<div class=\"wide\"><table><tr>", paste(cell("th", escape(names(table)), number), collapse = ""), "</tr>",
    paste0("<tr>", rows, "</tr>", collapse = ""), "</table></div>"
  )
}
whole <- function(x) format(round(x), big.mark = ",")
count <- function(n, one, many) paste(format(n, big.mark = ","), if (n == 1) one else many)
body <- character()
add <- function(...) body <<- c(body, paste0(...))

# The samples.
add("<h1>Comparison of groups</h1>")
if (length(notes) > 0) add("<div class=\"note\">", paste0("<p>", escape(notes), "</p>", collapse = ""), "</div>")

results <- lapply(setNames(nm = comparisons$id), function(id) {
  read_text(file.path("in/results", paste0(id, ".tsv")), colClasses = c(gene_id = "character", gene_name = "character"))
})
is_changed <- function(r) !is.na(r$padj) & r$padj <= max_padj & abs(r$log2FoldChange) >= log2(min_fold_change)
summary <- do.call(rbind, lapply(seq_len(nrow(comparisons)), function(i) {
  r <- results[[i]]
  changed <- is_changed(r)
  data.frame(
    Comparison = comparisons$id[i], Column = comparisons$variable[i], Group = comparisons$target[i],
    "Compared with" = comparisons$reference[i], "Allowing for" = gsub(";", ", ", comparisons$blocking[i]),
    Higher = format(sum(changed & r$log2FoldChange > 0), big.mark = ","),
    Lower = format(sum(changed & r$log2FoldChange < 0), big.mark = ","), check.names = FALSE
  )
}))
if (all(summary[["Allowing for"]] == "")) summary[["Allowing for"]] <- NULL
add("<p>Higher and Lower are the numbers of genes that differ at least ", format(min_fold_change), " times, with an adjusted p-value of ", format(max_padj), " or less.</p>")
add(html_table(summary))

add("<h2>Samples</h2>")
about <- merge(samples, size_factors, by = "sample", sort = FALSE)
about$reads <- whole(about$reads)
names(about)[names(about) == "size_factor"] <- "size factor"
add("<p>", count(nrow(stabilized), "gene", "genes"), " of ", format(all_genes, big.mark = ","), " had at least ", opt$min_count,
  " reads in at least ", count(as.numeric(opt$min_samples), "sample", "samples"), ", and were used. The counts of each sample were divided by its size factor, which makes up for how deeply it was sequenced.</p>")
add(html_table(about))

# How alike the samples are, from the 500 genes that vary most.
variance <- apply(stabilized, 1, var)
top <- stabilized[order(-variance, rownames(stabilized))[seq_len(min(500, nrow(stabilized)))], , drop = FALSE]
parts <- prcomp(t(top))
share <- round(100 * parts$sdev^2 / sum(parts$sdev^2))
used <- setdiff(names(samples), "sample")
add("<h2>How alike the samples are</h2>")
add("<p>Each dot is a sample, and samples with similar genes are close together. Samples of one group should be near each other. One far from its group may have been mixed up or gone wrong. The charts show the same dots, colored by each column that a comparison uses.</p><div class=\"charts\">")
for (column in used) {
  values <- samples[[column]][match(rownames(parts$x), samples$sample)]
  points <- data.frame(x = parts$x[, 1], y = parts$x[, 2], sample = rownames(parts$x), value = factor(values, unique(values)))
  plot <- ggplot(points, aes(x, y, color = value)) +
    geom_point(size = 3) +
    geom_text(aes(label = sample), vjust = -0.9, size = 3, show.legend = FALSE) +
    scale_x_continuous(expand = expansion(0.15)) + scale_y_continuous(expand = expansion(0.12)) +
    scale_color_manual(values = if (nlevels(points$value) <= 8) colors else hcl.colors(nlevels(points$value), "Dark 3")) +
    labs(x = paste0("PC1 (", share[1], "% of the variation)"), y = paste0("PC2 (", share[2], "%)"), color = column)
  add(chart(plot, paste("Principal components, colored by", column)))
}
correlation <- cor(stabilized, method = "spearman")
order_of <- if (ncol(stabilized) > 2) hclust(as.dist(1 - correlation), "ward.D2")$order else seq_len(ncol(stabilized))
tiles <- expand.grid(a = colnames(stabilized), b = colnames(stabilized), stringsAsFactors = FALSE)
tiles$value <- as.vector(correlation)
for (side in c("a", "b")) tiles[[side]] <- factor(tiles[[side]], colnames(stabilized)[order_of])
add(chart(
  ggplot(tiles, aes(a, b, fill = value)) + geom_tile() + coord_equal() +
    scale_fill_viridis_c() + labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank()),
  "How strongly each pair of samples is correlated", 7, 6
), "</div>")

# Each comparison.
for (i in seq_len(nrow(comparisons))) {
  this <- comparisons[i, ]
  r <- results[[i]]
  changed <- is_changed(r)
  details <- file.path("in/details", this$id)
  add("<h2>", escape(this$id), "</h2>")
  add(
    "<p>", escape(this$target), " compared with ", escape(this$reference),
    if (this$blocking != "") paste0(", allowing for differences between each ", escape(gsub(";", " and ", this$blocking))),
    ". A log2 fold change above 0 means more in ", escape(this$target), ": 1 is twice as much, and -1 half.</p>"
  )
  add("<div class=\"charts\">")
  shown <- r[!is.na(r$padj), ]
  if (nrow(shown) > 0) {
    shown$kind <- factor(
      ifelse(!is_changed(shown), "no change shown", ifelse(shown$log2FoldChange > 0, "higher", "lower")),
      c("higher", "lower", "no change shown")
    )
    # A p-value can be too small for a computer to hold.
    smallest <- min(c(shown$padj[shown$padj > 0], 1))
    shown$height <- -log10(pmax(shown$padj, smallest))
    named <- head(shown[shown$kind != "no change shown", ], 12)
    plot <- ggplot(shown, aes(log2FoldChange, height, color = kind)) +
      geom_point(size = 1, alpha = 0.6) +
      geom_hline(yintercept = -log10(max_padj), linetype = 2, color = "#777777") +
      geom_text(data = named, aes(label = gene_name), size = 2.8, vjust = -0.7, check_overlap = TRUE, show.legend = FALSE) +
      scale_color_manual(values = c(higher = "#D55E00", lower = "#0072B2", "no change shown" = "#999999")) +
      scale_y_continuous(expand = expansion(c(0.02, 0.1))) +
      labs(x = "log2 fold change", y = "-log10 adjusted p-value", color = NULL)
    if (min_fold_change > 1) plot <- plot + geom_vline(xintercept = c(-1, 1) * log2(min_fold_change), linetype = 2, color = "#777777")
    add(chart(plot, paste("Fold change and p-value of each gene in", this$id)))
  }
  add("<figure>", image(file.path(details, "dispersion.png"), paste("Dispersion of each gene in", this$id)),
    "<figcaption>How much each gene varies between samples of one group. The blue dots, which DESeq2 uses, should lie around the red line.</figcaption></figure></div>")
  add("<h3>The genes with the smallest p-values</h3>")
  if (any(changed)) {
    best <- head(r[changed, ], 20)
    add(html_table(data.frame(
      Gene = best$gene_name, ID = best$gene_id, "Mean count" = whole(best$baseMean), "log2 fold change" = best$log2FoldChange,
      "Adjusted p-value" = best$padj, check.names = FALSE
    )))
    if (sum(changed) > 20) add("<p>", this$id, ".changed.tsv has all ", format(sum(changed), big.mark = ","), ".</p>")
  } else {
    add("<p>No gene differs by this much.</p>")
  }

  sets_file <- file.path("in/gene_sets", paste0(this$id, ".tsv"))
  if (file.exists(sets_file)) {
    sets <- read_text(sets_file, na.strings = c("NA", "---", ""), colClasses = c(gene_set = "character", higher_in = "character"))
    shuffled <- readLines(file.path(details, "gsea.txt"))[3]
    add("<h3>Gene sets</h3>")
    if (shuffled == "nothing") {
      sizes <- table(samples[[this$variable]])[c(this$reference, this$target)]
      add("<p>Gene sets weren't tested, because ", escape(paste(names(sizes)[sizes < 3], "has only", vapply(sizes[sizes < 3], count, "", "sample", "samples"), collapse = " and ")),
        ". GSEA needs at least 3 in each group.</p>")
      next
    }
    # With shuffled genes, sets of genes that rise and fall together look better than they are.
    limit <- if (shuffled == "genes") 0.05 else 0.25
    found <- sets[!is.na(sets$fdr) & sets$fdr <= limit, ]
    found <- found[order(found$fdr, -abs(found$nes), found$gene_set), ]
    add("<p>GSEA tested ", count(nrow(sets), "gene set", "gene sets"), ", and ", if (nrow(found) == 0) "none" else nrow(found),
      if (nrow(found) == 1) " has" else " have", " a false discovery rate (FDR) of ", 100 * limit, "% or less. To see what happens by chance, it shuffled the ",
      shuffled, " ", format(as.numeric(opt$permutations), big.mark = ","), " times.",
      if (this$blocking != "") paste0(" It got the counts without the differences between each ", escape(gsub(";", " and ", this$blocking)), "."), "</p>")
    if (shuffled == "genes" && nrow(found) > 0) {
      add("<div class=\"note\"><p>Take these gene sets as leads to check. The genes of a set often rise and fall together, and shuffling genes doesn't allow for that, so several of the sets found here can still be there by chance, even those with a very low FDR. With at least 7 samples in each group, GSEA can shuffle the samples, which is more reliable.</p></div>")
    }
    if (nrow(found) > 0) {
      best <- head(found, 20)
      add(html_table(data.frame(
        "Gene set" = best$gene_set, "Higher in" = best$higher_in, Genes = as.character(best$genes),
        "Normalized score" = best$nes, FDR = ifelse(best$fdr == 0, "< 0.001", format(round(best$fdr, 3))), check.names = FALSE
      )))
    }
  }
}

version <- function(package) as.character(packageVersion(package))
add("<h2>How it was made</h2><p>DESeq2 ", version("DESeq2"), " fitted one model to all samples for each comparison, and tested the difference with a Wald test. ",
  "P-values are adjusted for the number of genes with the method of Benjamini and Hochberg. ",
  if (opt$shrink == "true") paste0("Fold changes are shrunk with ashr ", version("ashr"), ", so that genes with few reads don't show large changes by chance. ") else "Fold changes are not shrunk. ",
  if (dir.exists("in/gene_sets")) paste0("Gene sets were tested with GSEA 4.3.2, with seed ", escape(opt$seed), ". ") else "",
  "R was version ", as.character(getRversion()), ". The steps follow nf-core/differentialabundance 2.0.0.</p>")

style <- "body{font:15px/1.5 system-ui,sans-serif;color:#222;background:#fff;max-width:1100px;margin:2em auto;padding:0 1em}h2{margin-top:2em;border-bottom:1px solid #ddd}table{border-collapse:collapse;font-size:14px}th,td{text-align:left;padding:4px 12px;border-bottom:1px solid #e5e5e5;white-space:nowrap}.n{text-align:right}.wide{overflow-x:auto}.charts{display:flex;flex-wrap:wrap;gap:16px;align-items:flex-start}.charts>*{flex:1 1 420px;max-width:540px;min-width:0;margin:0}img{max-width:100%;height:auto}figure img{width:100%}figcaption{font-size:13px;color:#555}.note{background:#fff6dc;border-left:4px solid #e69f00;padding:2px 14px}"
writeLines(c(
  "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>Comparison of groups</title>",
  paste0("<style>", style, "</style></head><body>"), body, "</body></html>"
), opt$report)
