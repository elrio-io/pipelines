# Made-up counts with known answers

Counts of 1,200 made-up genes in nine samples. We use them to check the [pipeline that compares
groups](../../compare_groups/README.md), and you can use them to check any other.

| File | What it is |
|---|---|
| `gene_counts.tsv` | How many reads each gene has in each sample |
| `samples.csv` | The group of each sample (control, drug A or drug B), and the day it was prepared |
| `comparisons.csv` | Each drug compared with the control, allowing for the day |
| `changed_genes.tsv` | The 180 genes that a drug changes. Drug A makes 60 four times higher and 60 four times lower. Drug B does that to 30 and 30 others |
| `gene_sets.gmt` | Ten gene sets: three of genes that a drug changes, and seven of other genes |

The samples have different depths: `control_2` has almost three times as many reads as
`control_3`. A third of the genes also depend on the day.

They are cleaner than real data. Every gene varies equally between samples of one group, and a
changed gene always changes four times.

## How it was made

[make_data.py](make_data.py) gives the same files each time, in less than a second:

```sh
python3 test-data/compare_groups/make_data.py new-folder
```
