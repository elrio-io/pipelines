# Pipelines for elrio

Ready-made pipelines for [elrio](https://elrio.io), an open-source workflow engine for
bioinformatics.

| Pipeline | What it does |
|---|---|
| [rnaseq](rnaseq/README.md) | Counts the reads of each gene in RNA-seq samples, and checks the quality of the reads |
| [compare_groups](compare_groups/README.md) | Finds the genes that differ between groups of RNA-seq samples, and tests gene sets |

## Use one

You need elrio 0.5.0 or newer, and Docker.

```sh
elrio pipelines add rnaseq github.com/elrio-io/pipelines//rnaseq@rnaseq-v1.0 --version 1.0
elrio run rnaseq --help
```

The first command fetches the pipeline and builds its containers, which takes a few minutes.
The second lists the files it needs. Each pipeline's own page explains the rest, with a small
test whose right answer is known.

An admin can add one to a team's server with the same address, on the server's **Pipelines**
page.

## Change one

Fork this repository, or copy a pipeline's folder into a repository of your own. This one is
laid out the way yours could be:

- A folder for each pipeline, with its `pipeline.json`, its scripts and its lists of packages.
- A tag for each version, such as `rnaseq-v1.0`.
- `test-data/`, made-up samples with known answers. They are outside the pipelines' folders,
  because elrio keeps a copy of a pipeline's whole folder.
- `tests/`, which run the pipelines on those samples.

[Change a pipeline and test it](https://elrio.io/change-a-pipeline.html) explains how to work
on one.

## Run the tests

```sh
python3 -m unittest discover -v tests
```

They use the `elrio` on your `PATH`, or the one that `ELRIO` names, and a database and storage
of their own. They need Docker and Python 3.9 or newer, and take about 10 minutes the
first time. For one pipeline, add `-p`, as in `-p test_compare_groups.py`.

The pipelines are free and open source, under the [Apache 2.0 license](LICENSE). Some
scripts come from nf-core and keep its MIT license, which is in each file.
