"""Puts every sample's gene counts in one table, and does the same for TPM.

    python merge_counts.py <annotation.gtf> <counts.tsv> <tpm.tsv> <samples.tsv> <salmon folder>...

Each folder is what salmon wrote for the sample it is named after. The first two
tables have a row per gene, with its ID and name, and a column per sample. Counts
are estimated numbers of reads, so they can have decimals: salmon shares a read
between the genes that it fits.

The third table has a row per sample: how many reads (or pairs) it had after
trimming, how many of them were counted, and its strandedness, which salmon works
out itself when the samplesheet says auto.
"""

import json
import pathlib
import re
import sys

STRANDEDNESS = {"SR": "reverse", "SF": "forward", "U": "unstranded"}

gtf, counts_out, tpm_out, samples_out, *folders = sys.argv[1:]

names = {}
with open(gtf) as f:
    for line in f:
        gene = re.search(r'gene_id "([^"]+)"', line)
        name = re.search(r'gene_name "([^"]+)"', line)
        if gene:
            names[gene.group(1)] = name.group(1) if name else gene.group(1)

samples = {}
with open(samples_out, "w") as out:
    out.write("sample\treads\tcounted\tcounted_percent\tstrandedness\n")
    for folder in map(pathlib.Path, folders):
        with open(folder / "quant.genes.sf") as f:
            assert f.readline().split() == ["Name", "Length", "EffectiveLength", "TPM", "NumReads"]
            rows = (line.rstrip("\n").split("\t") for line in f)
            samples[folder.name] = {r[0]: (r[4], r[3]) for r in rows}
        about = json.loads((folder / "aux_info" / "meta_info.json").read_text())
        # ISR, ISF and IU are the paired forms of SR, SF and U.
        kind = about["library_types"][0]
        out.write(
            f"{folder.name}\t{about['num_processed']}\t{about['num_mapped']}\t"
            f"{about['percent_mapped']:.1f}\t{STRANDEDNESS.get(kind.removeprefix('I'), kind)}\n"
        )

genes = sorted(set().union(*samples.values()))
# When salmon can't tell which gene a transcript belongs to, it only warns, and
# lists the transcript as if it were a gene.
if strangers := [g for g in genes if g not in names]:
    sys.exit(f"ERROR: {len(strangers)} of {len(genes)} rows aren't genes of the annotation, such as {strangers[0]}")

for column, out in enumerate((counts_out, tpm_out)):
    with open(out, "w") as f:
        f.write("\t".join(["gene_id", "gene_name", *samples]) + "\n")
        for g in genes:
            # Every sample has every gene: they share one index.
            f.write("\t".join([g, names[g], *(s[g][column] for s in samples.values())]) + "\n")
