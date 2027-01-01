# Count genes in RNA-seq samples

This pipeline takes the FASTQ files of your samples and gives you
a table of how many reads each gene has, and a report on the quality of the reads. This page
also shows how to compare two groups of samples in R.

This page starts with a small test that takes about ten minutes, most of it a download.
Then it shows how to use your own samples.

## What you need

- [elrio](https://elrio.io/first-pipeline.html), newer than 0.3.0
- Git
- Docker, running
- About 5 GB of free disk space for the test

The test uses little memory. [Your own human samples](#memory-and-disk-space) need a computer with
32 GB.

## 1. Add the pipeline

```sh
git clone https://github.com/elrio-io/pipelines
cd pipelines
elrio pipelines add rnaseq ./rnaseq --version 1.0
```

If you don't want the test samples, you need no clone. `elrio pipelines add rnaseq
github.com/elrio-io/pipelines//rnaseq@rnaseq-v1.0 --version 1.0` fetches the pipeline by itself.

The first time, this downloads the tools and builds two containers. That takes a few minutes.

## 2. Run it on the test samples

The folder `test-data/rnaseq` has two control and two treated samples. We made their reads
from the genes of human chromosome 22, so we know how many each gene should get.

```sh
elrio run rnaseq \
  --samplesheet test-data/rnaseq/samples.csv \
  --genome test-data/rnaseq/genome.fa.gz \
  --gtf test-data/rnaseq/genes.gtf.gz
```

elrio warns that `salmon` and `salmon_index` ask for more memory than Docker has. You can
ignore that here: the numbers are for a whole human genome, and one chromosome needs less
than 1 GB.

After a minute or two you should see this:

```
run RNASEQ-1  plan 107a2ad7…
  fastqc[control_1]    committed  executed
  fastqc[control_2]    committed  executed
  …
  trim[treated_2]      committed  executed
Succeeded
```

## 3. Look at the results

Run `elrio serve`, open http://127.0.0.1:8080 and click the run. **End results** has four
files:

| File | What is in it |
|---|---|
| `gene_counts.tsv` | How many reads each gene has in each sample |
| `gene_tpm.tsv` | The same, adjusted for the length of the gene and the number of reads in the sample (TPM) |
| `samples.tsv` | For each sample, how many reads it had, how many were counted, and its strandedness. That is the one you wrote, or what salmon found if you wrote `auto` |
| `multiqc_report.html` | Charts of the quality of the reads, made by MultiQC |

Open `gene_counts.tsv` and find MAPK8IP2, the first gene. It has 9, 14, 12 and 10 reads.
Those are the numbers in `test-data/rnaseq/truth.tsv`, which says how many we made.

Most genes are as close as that. Of those with at least 50 reads, about 97 in 100 are within
5% of the true number. The rest are mostly genes that share their sequence with another
gene, such as RIMBP3 and RIMBP3B, so nobody can tell for certain which one a read came from.

## 4. Compare the two groups

The pipeline itself doesn't compare samples. You can do that in R, with
[DESeq2](https://bioconductor.org/packages/DESeq2). Download `gene_counts.tsv` from the run's
page, and in R, in the folder where it is:

```r
library(DESeq2)
table <- read.delim("gene_counts.tsv", row.names = "gene_id", check.names = FALSE)
counts <- round(table[, -1])   # without the gene names, and as whole numbers
samples <- data.frame(group = factor(c("control", "control", "treated", "treated")))
result <- results(DESeq(DESeqDataSetFromMatrix(counts, samples, ~ group)))
result$gene_name <- table[rownames(result), "gene_name"]
changed <- result[which(result$padj < 0.05), ]
changed[order(changed$padj), c("gene_name", "log2FoldChange", "padj")]
```

For your own samples, write the group of each column, in the order of the columns. The
counts have to be rounded because salmon shares a read between the genes that it fits, and
DESeq2 takes only whole numbers.

You should see 20 genes, with SYN3, NUP50 and POTEH at the top. Those are the 20 that we
changed, listed in `test-data/rnaseq/changed_genes.tsv`.

## Use your own samples

### The samplesheet

Make a CSV file with these four columns:

```
sample,fastq_1,fastq_2,strandedness
liver_1,liver_1_R1.fastq.gz,liver_1_R2.fastq.gz,auto
liver_2,liver_2_L001_R1.fastq.gz,liver_2_L001_R2.fastq.gz,auto
liver_2,liver_2_L002_R1.fastq.gz,liver_2_L002_R2.fastq.gz,auto
```

- The files must be compressed, `.fastq.gz`. Their paths start from the samplesheet's folder.
- The two files of a pair must have the same reads in the same order, as they come from the
  sequencer. The pipeline compares their names and [stops the
  sample](#the-two-read-files-dont-belong-together) if they differ.
- For single-end reads, leave `fastq_2` empty.
- A sample from several lanes gets a row for each, with the same name.
- `strandedness` says which strand of the RNA the first read comes from. Write `auto`, and
  salmon works it out for each sample. If you know it, you can write `reverse`, `forward` or
  `unstranded`. **A wrong one loses most of the reads without an error.** When we wrote
  `forward` for a `reverse` sample, 3% of its reads were counted.
  If the web form builds the samplesheet from a folder, it writes `auto` in every row.

### The genome and its genes

You need the genome as FASTA and its genes as GTF, both from the same source, because
sources name the chromosomes differently. For human samples, Ensembl has them:

```sh
curl -O https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
curl -O https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz
```

You don't have to unpack them. Then run the pipeline as in step 2, with your three files.

### Memory and disk space

salmon used about 18 GB for the human genome when we ran it on AWS, so use a computer with
32 GB, or [elrio on AWS](https://elrio.io/aws.html). On a Mac, also give Docker 24 GB in
Docker Desktop's settings, under **Resources**. A smaller genome, such as that of yeast,
needs much less.

Have at least four times as much free disk space as your FASTQ files take, because elrio
keeps a copy of them and of the trimmed reads, and some steps make another copy while they
run. The genome and its index come on top. We haven't measured how much they take for a
human genome.

### Check the result

Open `samples.tsv` before you use the counts.

| You see | What it can mean |
|---|---|
| A sample with a low `counted_percent` | The wrong `strandedness` or the wrong species, or a sample with much RNA that isn't from genes |
| One sample `forward` where the others are `reverse` | Its two read files have changed places. With `auto`, its counts are still right |
| `unstranded` where the others are not | With `auto`, a sample that was prepared in another way, or whose reads are mixed up. Don't use its counts before you know why |
| Two samples with exactly the same number of reads | The same files under two names |

## What the pipeline does

| Step | Runs | What it does |
|---|---|---|
| `filter_gtf` | Once | Keeps the genes that are on the genome's chromosomes |
| `transcripts` | Once | Writes the sequence of each transcript, with gffread |
| `salmon_index` | Once | Prepares those sequences for salmon |
| `fastqc` | Once per sample | Checks the quality of the reads, with FastQC |
| `trim` | Once per sample | Checks that the two files of a pair belong together, and cuts off adapters and bad ends, with Trim Galore |
| `salmon` | Once per sample | Finds which gene each read comes from |
| `merge_counts` | Once | Puts the samples in one table |
| `multiqc` | Once | Writes the report |

It follows the salmon route of [nf-core/rnaseq](https://nf-co.re/rnaseq) 3.26.0, with the
same versions of salmon and Trim Galore. An earlier version of it [gave the same counts as
nf-core](https://elrio.io/rnaseq-nfcore.html) on 8 human samples, to within one read
for 99.9% of the genes. It has no alignment with STAR.

If several genes have exactly the same sequence, salmon keeps one of them, and the others
aren't in the tables. On chromosome 22 that leaves out 3 of 1,747 genes.

You can [change it](https://elrio.io/change-a-pipeline.html) like any other pipeline.

## The two read files don't belong together

The `trim` step stops with this message when the names of the reads differ between the two
files of a sample:

```
ERROR: The two read files don't belong together: read 1 is called @control_1:1/1 in the first and @control_2:1/2 in the second. …
```

Look for these in your samplesheet: a file of another sample, or two lanes whose second files
have changed places. If the samplesheet is right, a file may have been changed after the
sequencing, for example by a program that removed reads from only one of the two. Go back to
the original files.

Without this check, the run would succeed with wrong counts. When we mixed the files of two
samples, only 1 gene in 5 was within 5% of the truth.

An ending of `1` and `2` after a dot, slash, colon, dash or underscore is allowed to differ.
If your files are right and only name their reads in another way, take `check_pairs.py` out of
the command of `trim` in a [copy of the pipeline](https://elrio.io/change-a-pipeline.html).
