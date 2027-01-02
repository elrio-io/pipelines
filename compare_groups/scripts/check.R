# Checks the files before anything is calculated, and writes them in one form for the
# other steps. It reports every problem at once.
#
#   Rscript check.R counts=… samples=… comparisons=… gene_sets=… lengths=… \
#     smallest_set=15 largest_set=500 out=<folder>
#
# gene_sets and lengths may be empty. The folder gets counts.tsv, genes.tsv, samples.tsv,
# comparisons.tsv, notes.txt, and gene_sets.gmt and lengths.tsv if those were given.

args <- commandArgs(trailingOnly = TRUE)
opt <- as.list(setNames(sub("^[^=]*=", "", args), sub("=.*", "", args)))

problems <- character()
problem <- function(...) problems <<- c(problems, paste0(...))
notes <- character()
note <- function(...) notes <<- c(notes, paste0(...))
stop_if_problems <- function() {
  if (length(problems) > 0) {
    # elrio shows the first line of this on the run's page.
    if (length(problems) == 1) {
      message("ERROR: ", problems)
    } else {
      message("ERROR: ", length(problems), " problems in the files:\n", paste0("  - ", problems, collapse = "\n"))
    }
    quit(status = 1)
  }
}
some <- function(x) {
  shown <- paste(head(x, 5), collapse = ", ")
  if (length(x) > 5) paste0(shown, " and ", length(x) - 5, " more") else shown
}

# Everything is read as text, so that a group called T or NA stays what it is.
read_table <- function(path) {
  first <- readLines(path, n = 1, warn = FALSE)
  table <- read.table(
    path, sep = if (any(grepl("\t", first))) "\t" else ",", header = TRUE, colClasses = "character",
    check.names = FALSE, quote = "\"", comment.char = "", na.strings = character(), fill = FALSE,
    strip.white = TRUE, fileEncoding = "UTF-8-BOM"
  )
  names(table) <- trimws(names(table))
  table
}
write_table <- function(table, name) {
  write.table(table, file.path(opt$out, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
read_numbers <- function(table, columns, what) {
  numbers <- suppressWarnings(vapply(table[columns], as.numeric, numeric(nrow(table))))
  numbers <- matrix(numbers, nrow = nrow(table), dimnames = list(table[[1]], columns))
  wrong <- which(!is.finite(numbers), arr.ind = TRUE)
  if (nrow(wrong) > 0) {
    problem(
      what, " has ", nrow(wrong), if (nrow(wrong) == 1) " value that isn't a number" else " values that aren't numbers",
      ", such as \"", table[wrong[1, 1], columns[wrong[1, 2]]], "\" for ", table[wrong[1, 1], 1], " in ", columns[wrong[1, 2]]
    )
  }
  numbers
}

dir.create(opt$out)
samples <- read_table(opt$samples)
comparisons <- read_table(opt$comparisons)
counts <- read_table(opt$counts)

# The comparisons.
for (column in setdiff(c("variable", "reference", "target"), names(comparisons))) {
  problem("the comparisons have no column called ", column)
}
stop_if_problems()
if (!"blocking" %in% names(comparisons)) comparisons$blocking <- ""
comparisons <- comparisons[c("id", "variable", "reference", "target", "blocking")]
for (id in unique(comparisons$id[duplicated(comparisons$id)])) {
  problem("two comparisons are called ", id)
}

# The samples. One that was sequenced in several lanes has a row for each.
used <- unique(c(comparisons$variable, trimws(unlist(strsplit(comparisons$blocking, ";")))))
used <- used[used != ""]
for (column in intersect(used, names(samples))) {
  values <- split(samples[[column]], samples$sample)
  for (sample in names(values)[lengths(lapply(values, unique)) > 1]) {
    problem("sample ", sample, " has more than one ", column, ": ", some(unique(values[[sample]])))
  }
  empty <- unique(samples$sample[samples[[column]] == ""])
  if (length(empty) > 0) {
    problem("no ", column, " is given for ", some(empty), ". Fill it in, or take the sample out of the samplesheet")
  }
}
samples <- samples[!duplicated(samples$sample), , drop = FALSE]

# Each comparison, against the samples.
for (i in seq_len(nrow(comparisons))) {
  this <- comparisons[i, ]
  name <- paste0("comparison ", this$id, ": ")
  if (!this$variable %in% names(samples)) {
    problem(name, "the samplesheet has no column called \"", this$variable, "\". It has ", some(names(samples)))
    next
  }
  groups <- samples[[this$variable]]
  wrong <- FALSE
  for (role in c("reference", "target")) {
    if (!this[[role]] %in% groups) {
      problem(name, "no sample has the ", this$variable, " \"", this[[role]], "\". They have ", some(setdiff(unique(groups), "")))
      wrong <- TRUE
    }
  }
  if (this$reference == this$target) {
    problem(name, "it compares ", this$reference, " with itself")
    wrong <- TRUE
  }
  blocking <- trimws(strsplit(this$blocking, ";")[[1]])
  for (column in setdiff(blocking, names(samples))) {
    problem(name, "the samplesheet has no column called \"", column, "\" to block by")
    wrong <- TRUE
  }
  if (this$variable %in% blocking) {
    problem(name, "it can't block by ", this$variable, ", the column that it compares")
    wrong <- TRUE
  }
  if (wrong || any(samples[c(this$variable, blocking)] == "")) next

  # The model that DESeq2 will fit: can it tell these columns apart, with samples to spare?
  columns <- c(blocking, this$variable)
  for (column in blocking[vapply(samples[blocking], function(x) length(unique(x)) == 1, TRUE)]) {
    problem(name, "every sample has the same ", column, ", so there is nothing to block by")
    wrong <- TRUE
  }
  if (wrong) next
  model <- as.data.frame(lapply(samples[columns], factor))
  names(model) <- paste0("v", seq_along(columns))
  design <- model.matrix(reformulate(names(model), intercept = FALSE), model)
  size <- c(sum(groups == this$reference), sum(groups == this$target))
  if (qr(design)$rank < ncol(design)) {
    # Would it work with only the samples of these two groups?
    pair <- droplevels(model[groups %in% c(this$reference, this$target), , drop = FALSE])
    pair <- pair[vapply(pair, nlevels, 1L) > 1]
    pair <- model.matrix(reformulate(names(pair), intercept = FALSE), pair)
    others <- qr(pair)$rank == ncol(pair) && nrow(pair) > ncol(pair)
    problem(
      name, "the samples can't tell the effect of ", this$variable, " from that of ", paste(blocking, collapse = " and "),
      if (others) {
        paste0(
          ", because of samples that this comparison doesn't compare. Run it by itself, with a samplesheet that has only ",
          this$reference, " and ", this$target
        )
      } else {
        ", because the two change together"
      }
    )
  } else if (nrow(design) <= ncol(design)) {
    problem(name, "there are too few samples. Each group needs at least two, to see how much samples of one group differ")
  } else if (min(size) == 1) {
    note(
      "In ", this$id, ", ", if (size[1] == 1) this$reference else this$target,
      " has only one sample. How much samples differ comes from the other groups alone, so be careful with the result."
    )
  }
}

# The counts. The first column is the gene's ID, whatever it is called.
ids <- counts[[1]]
missing <- setdiff(samples$sample, names(counts)[-1])
if (length(missing) > 0) {
  problem(
    "the counts have no column for ", some(missing), ". Their columns are ",
    some(setdiff(names(counts)[-1], "gene_name"))
  )
}
twice <- intersect(samples$sample, names(counts)[duplicated(names(counts))])
if (length(twice) > 0) problem("the counts have two columns called ", some(twice))
if (anyDuplicated(ids)) problem("the counts have more than one row for ", some(unique(ids[duplicated(ids)])))
stop_if_problems()

extra <- setdiff(names(counts)[-1], c(samples$sample, "gene_name"))
if (length(extra) > 0) {
  note("These columns of the counts aren't in the samplesheet, so they were left out: ", some(extra), ".")
}
numbers <- read_numbers(counts, samples$sample, "the table of counts")
stop_if_problems()
total <- colSums(numbers)
decimals <- any(numbers != round(numbers))
if (any(numbers < 0)) {
  problem("the counts have negative numbers. DESeq2 needs the numbers of reads themselves, before any normalizing")
} else if (decimals && all(abs(total / 1e6 - 1) < 0.001)) {
  problem("the counts add up to a million in every sample, so they are TPM. DESeq2 needs the numbers of reads, such as gene_counts.tsv")
} else if (decimals && max(numbers) < 30) {
  problem("the highest count is ", round(max(numbers), 1), ", so these look like logarithms. DESeq2 needs the numbers of reads themselves")
}
if (any(total == 0)) problem("no gene has any reads in ", some(names(total)[total == 0]))

genes <- data.frame(gene_id = ids, gene_name = if ("gene_name" %in% names(counts)) counts$gene_name else ids)
genes$gene_name <- ifelse(genes$gene_name %in% c("", "NA"), genes$gene_id, genes$gene_name)

# Files that may be left out.
if (nzchar(opt$lengths)) {
  lengths_table <- read_table(opt$lengths)
  absent <- setdiff(samples$sample, names(lengths_table))
  genes_absent <- setdiff(ids, lengths_table[[1]])
  if (length(absent) > 0) {
    problem("the gene lengths have no column for ", some(absent))
  } else if (length(genes_absent) > 0) {
    problem("the gene lengths have no row for ", some(genes_absent))
  } else {
    lengths_table <- lengths_table[match(ids, lengths_table[[1]]), , drop = FALSE]
    gene_lengths <- read_numbers(lengths_table, samples$sample, "the table of gene lengths")
    if (any(gene_lengths <= 0, na.rm = TRUE)) problem("the gene lengths have values that aren't above 0")
    write_table(data.frame(gene_id = ids, gene_lengths, check.names = FALSE), "lengths.tsv")
  }
}
if (nzchar(opt$gene_sets)) {
  lines <- trimws(readLines(opt$gene_sets, warn = FALSE), "right")
  sets <- strsplit(lines[lines != ""], "\t")
  sizes <- vapply(sets, function(s) sum(unique(s[-(1:2)]) %in% genes$gene_name), 1L)
  fitting <- sum(sizes >= as.numeric(opt$smallest_set) & sizes <= as.numeric(opt$largest_set))
  if (fitting == 0) {
    example <- unlist(lapply(sets, `[`, 3))
    problem(
      "none of the ", length(sets), " gene sets has ", opt$smallest_set, " to ", opt$largest_set,
      " of the genes in the counts. The sets name genes like ", some(head(example[!is.na(example)], 2)),
      ", and the counts like ", some(head(genes$gene_name, 2)), ". They have to be from the same species, and use the same kind of name"
    )
  }
  writeLines(lines[lines != ""], file.path(opt$out, "gene_sets.gmt"))
}
stop_if_problems()

write_table(data.frame(gene_id = ids, numbers, check.names = FALSE), "counts.tsv")
write_table(genes, "genes.tsv")
write_table(samples[unique(c("sample", used))], "samples.tsv")
write_table(comparisons, "comparisons.tsv")
writeLines(notes, file.path(opt$out, "notes.txt"))
