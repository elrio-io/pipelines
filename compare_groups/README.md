# Compare groups of RNA-seq samples

This pipeline takes a table of how many reads each gene has in each sample. It gives you the
genes that differ between your groups, such as treated and control, with charts and a report.
It can also test gene sets, which shows what those genes have in common.

This page starts with a small test that takes about ten minutes, most of it a download.
Then it shows how to use your own samples.

## What you need

- [elrio](https://elrio.io/first-pipeline.html) 0.5.0 or newer
- Git
- Docker, running
- About 5 GB of free disk space

It needs little memory. The largest data that we tried, 24 samples with 47,000 genes, took a
minute and a half and about 1 GB.

## 1. Add the pipeline

```sh
git clone https://github.com/elrio-io/pipelines
cd pipelines
elrio pipelines add compare_groups ./compare_groups --version 1.0
```

If you don't want the test samples, you need no clone. `elrio pipelines add compare_groups
github.com/elrio-io/pipelines//compare_groups@compare_groups-v1.0 --version 1.0` fetches the
pipeline by itself.

The first time, this downloads the tools and builds two containers. That takes a few minutes.

## 2. Run it on the test samples

The folder `test-data/compare_groups` has the counts of nine made-up samples: three controls,
three given drug A and three given drug B. We know which genes the drugs change, because we
made them change.

```sh
elrio run compare_groups \
  --counts test-data/compare_groups/gene_counts.tsv \
  --samples test-data/compare_groups/samples.csv \
  --comparisons test-data/compare_groups/comparisons.csv \
  --gene-sets test-data/compare_groups/gene_sets.gmt
```

After about half a minute you should see this:

```
run COMPAREGRO-1  plan …
  check                committed  executed
  compare[drug_a_vs_control] committed  executed
  compare[drug_b_vs_control] committed  executed
  gene_sets[drug_a_vs_control] committed  executed
  gene_sets[drug_b_vs_control] committed  executed
  normalize            committed  executed
  report               committed  executed
Succeeded
```

## 3. Look at the results

Run `elrio serve`, open http://127.0.0.1:8080 and click the run. **End results** has these
files:

| File | What is in it |
|---|---|
| `report.html` | The report. Start here |
| `drug_a_vs_control.tsv` | Every gene, with how much it differs and how sure that is. There is one for each comparison |
| `drug_a_vs_control.changed.tsv` | Only the genes that changed |
| `drug_a_vs_control.gene_sets.tsv` | Every gene set, with its score |
| `drug_a_vs_control.gsea` | GSEA's own report, as a folder. Open `index.html` in it |
| `normalized_counts.tsv` | The counts, made comparable between samples |
| `stabilized_counts.tsv` | The same as logarithms, in a form for charts such as heatmaps |
| `size_factors.tsv` | How deeply each sample was sequenced, compared with the others |

At the top of the report, `drug_a_vs_control` has 61 genes that are higher and 60 that are
lower. We made 60 of each change, and all of them are found. The extra one, GENE0840, is there
by chance. With an adjusted p-value of 0.05, expect that of up to 5 in 100 of the genes found.

Under **Gene sets**, `RAISED_BY_DRUG_A` and `LOWERED_BY_DRUG_A` are found, and the seven sets
called `UNCHANGED` aren't.

## Use your own samples

You need a table of counts and two small CSV files. This example goes on from the test samples
of the [RNA-seq pipeline](../rnaseq/README.md).

### The counts

The `gene_counts.tsv` that the RNA-seq pipeline makes works as it is. To save it, with the
pipeline's other results, in a folder called `counted`:

```sh
elrio export RNASEQ-1 counted
```

A table from another program works too, with tabs or commas. It needs the gene's ID in the
first column, and a column for each sample. A column called `gene_name` is used for names.

**Use counts of reads, as they are.** TPM, FPKM and logarithms give wrong p-values. The
pipeline stops if it recognizes TPM or logarithms, but it can't recognize every kind.

### The samples

```
sample,group
control_1,control
control_2,control
treated_1,treated
treated_2,treated
```

- `sample` is the name of the sample's column in the counts.
- The other columns say what each sample is. You can have as many as you like, with any names
  that have only letters, digits and `_`.
- Your samplesheet for the RNA-seq pipeline works too. Add a column such as `group` to it.
- Each group should have at least two samples, and three or more are much better. With one, nobody
  can tell a real difference from the usual difference between samples.
- To leave out a bad sample, take out its row. The counts can stay as they are.

### The comparisons

```
id,variable,reference,target,blocking
treated_vs_control,group,control,treated,
```

| Column | What to write |
|---|---|
| `id` | A name for the comparison. It can have letters, digits, `_`, `.` and `-` |
| `variable` | The column of the samplesheet that says which group a sample is in |
| `reference` | The group to compare with, usually the control |
| `target` | The other group. A gene that is higher in it has a fold change above 0 |
| `blocking` | Columns whose effect to allow for, such as `batch`, with `;` between them. Leave it empty if there are none |

Use `blocking` if the samples of each group were prepared on different days, or come from the same
patients. It counts for the genes and for the gene sets. Each group needs samples from more than
one day or patient. If all controls are from Monday and all treated samples from Tuesday, nobody
can tell the two effects apart, and the pipeline says so.

### Run it

With the two files saved as `groups.csv` and `comparisons.csv`:

```sh
elrio run compare_groups \
  --counts counted/merge_counts/gene_counts.tsv \
  --samples groups.csv \
  --comparisons comparisons.csv
```

For the RNA-seq test samples you should find 20 genes in `treated_vs_control.changed.tsv`, with
SYN3, NUP50 and POTEH at the top. They are the 20 that we changed.

### Gene sets

`--gene-sets` takes a GMT file. [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb) has them for
human and mouse, and its hallmark sets are a good start. Choose the file with **gene symbols**
for your species, because the sets have to name genes as `gene_name` in your counts does. If you
leave the option out, no gene sets are tested.

GSEA needs at least three samples in each group. A comparison with fewer still gets its genes,
and the report says that its gene sets weren't tested.

## Read the report

- **How alike the samples are.** Samples of one group should be near each other. One that is
  among another group may have been mixed up.
- **A log2 fold change** of 1 is twice as much, 2 is four times, and -1 is half.
- **The adjusted p-value** allows for testing thousands of genes. Use it, and not `pvalue`.
- **`NA` as the adjusted p-value** means that DESeq2 didn't test the gene, because it has too few
  reads, or because one sample is far from the others.
- **Gene sets** are leads to check, above all with fewer than 7 samples in a group. To see what
  happens by chance, GSEA then shuffles genes, as its guide advises. But the genes of a set often
  rise and fall together, and shuffling genes doesn't allow for that. In four made-up
  data sets with three samples in each group and no difference between them, 10 to 18 of 40 sets
  had a false discovery rate under 5%. With 7 or more samples in each group, GSEA shuffles samples, which is more reliable.
- **The limit for gene sets** in the report is a false discovery rate of 5% if genes were shuffled,
  and 25% if samples were. The table of gene sets has all of them.
- **No gene found** doesn't show that nothing changed. With few samples, only large changes
  can be found.

## Settings

Add these to the command, or change them in the form in the web UI.

| Setting | Usual value | What it does |
|---|---|---|
| `--min-fold-change` | 2 | How many times higher or lower a gene must be to count as changed |
| `--max-padj` | 0.05 | The highest adjusted p-value of a gene that counts as changed |
| `--min-count`, `--min-samples` | 1, 1 | Use only genes with at least this many reads, in at least this many samples |
| `--shrink` | yes | Makes the fold changes of genes with few reads smaller, because they are often large by chance |
| `--gene-set-shuffle` | auto | What GSEA shuffles to see what happens by chance: `samples` or `genes`. `auto` takes samples if both groups have at least 7, as GSEA's guide advises, and genes otherwise |
| `--gene-set-permutations` | 1000 | How many times it shuffles |
| `--smallest-gene-set`, `--largest-gene-set` | 15, 500 | Leaves out gene sets with fewer or more of your genes |
| `--seed` | 10 | Where GSEA's random numbers start. The same number gives the same result |

`--lengths` takes a table of the average length of each gene in each sample, such as
`salmon.merged.gene_lengths.tsv` from nf-core/rnaseq. It matters only if a gene uses longer
transcripts in some samples than in others. Our RNA-seq pipeline doesn't make this table.

## What the pipeline does

| Step | Runs | What it does |
|---|---|---|
| `check` | Once | Checks the files, and lists everything that is wrong with them |
| `normalize` | Once | Leaves out genes without reads, and makes the counts comparable, with DESeq2 |
| `compare` | Once per comparison | Compares the two groups, with DESeq2 |
| `gene_sets` | Once per comparison | Tests the gene sets, with GSEA |
| `report` | Once | Draws the charts and writes the report |

It follows the DESeq2 and GSEA route of
[nf-core/differentialabundance](https://nf-co.re/differentialabundance) 2.0.0. We ran both on
nf-core's two sets of RNA-seq test data, one with 6 samples and one with 24, and compared the
results:

- **Genes.** Both found the same changed genes in all four comparisons: 5, 6, 520 and none. No fold
  change differed by more than 0.001, and no adjusted p-value by more than 0.001.
- **Gene sets.** With samples shuffled, as nf-core does, every score and every false discovery rate
  of the 24 samples was the same in the comparison without `blocking`. In the one with it, 50 sets
  had nearly the same scores (correlation 0.99), because nf-core's GSEA ignores `blocking`. For
  this we gave nf-core the gene names from the counts. Its own test takes them from an older list,
  which lacks about 3,600 of the genes, and the scores then differ a little.

It differs from nf-core in these ways:

- It uses DESeq2 1.50.2, where nf-core uses 1.34.0.
- `--gene-set-shuffle` is `auto`, where nf-core always shuffles samples. For nf-core's way, add
  `--gene-set-shuffle samples`.
- GSEA gets the counts without the differences between the columns in `blocking`. In nf-core it gets
  them as they are, so that a difference between two batches can look like one between the groups.
- It has no g:Profiler, because that is a website, and elrio's steps have no internet access. It has
  no limma, no proteins or microarrays, and no Shiny app.
- Its report is its own, and shorter.

You can [change it](https://elrio.io/change-a-pipeline.html) like any other pipeline.

## When `check` stops the run

Its log lists every problem, such as this one:

```
ERROR: comparison treated_vs_control: no sample has the group "Control". They have control, treated
```

Correct the files and run it again. Capital letters count.
