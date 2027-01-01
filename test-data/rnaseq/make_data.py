"""Makes this folder's data: reads from known amounts of each transcript of
human chromosome 22, and the right answers beside them.

    python make_data.py <chromosome 22 .fa.gz> <annotation .gtf.gz> <out folder>

The two inputs are Ensembl release 115's
Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz and Homo_sapiens.GRCh38.115.gtf.gz.
It uses only Python's standard library and a fixed seed, so it makes the same
files every time.

Four samples, two controls and two treated, each with 75,000 pairs of
100-base reads from a reverse-stranded library. The reads come from
protein-coding genes only. In the treated samples, 10 genes are four times
higher and 10 are four times lower. The reads have sequencing errors, and the
shortest fragments end in Illumina adapters, as real ones do.

truth.tsv says how many read pairs were made from each gene in each sample,
and changed_genes.tsv lists the 20 genes.
"""

import bisect
import collections
import gzip
import itertools
import pathlib
import random
import re
import shutil
import sys

SEED = 22
PAIRS = 75_000
LENGTH = 100
ERROR_RATE = 0.003
SAMPLES = {
    "control_1": "control",
    "control_2": "control",
    "treated_1": "treated",
    "treated_2": "treated",
}
ADAPTERS = (
    "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
)
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

genome_gz, gtf_gz, out = map(pathlib.Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=True)


def field(name, attributes):
    found = re.search(rf'{name} "([^"]+)"', attributes)
    return found.group(1) if found else None


def write_gz(path, text):
    """The same bytes every time: gzip otherwise stores the time and name."""
    with open(path, "wb") as f, gzip.GzipFile("", "wb", 9, f, mtime=0) as g:
        g.write(text.encode())


with gzip.open(genome_gz, "rt") as f:
    assert f.readline().startswith(">22 ")
    genome = "".join(line.strip() for line in f).upper()

# Chromosome 22, without the transcripts that GENCODE leaves out of its basic set.
kept = []
exons = collections.defaultdict(list)
about = {}
with gzip.open(gtf_gz, "rt") as f:
    for line in f:
        if line.startswith("#"):
            kept.append(line)
            continue
        c = line.split("\t")
        if c[0] != "22" or (c[2] != "gene" and 'tag "gencode_basic"' not in line):
            continue
        kept.append(line)
        if c[2] == "exon" and 'transcript_biotype "protein_coding"' in line:
            t = field("transcript_id", line)
            exons[t].append((int(c[3]) - 1, int(c[4])))
            gene = field("gene_id", line)
            about[t] = (gene, field("gene_name", line) or gene, c[6])
write_gz(out / "genes.gtf.gz", "".join(kept))
if genome_gz.resolve() != (out / "genome.fa.gz").resolve():
    shutil.copyfile(genome_gz, out / "genome.fa.gz")

transcripts = {}
for t, parts in sorted(exons.items()):
    seq = "".join(genome[a:b] for a, b in sorted(parts))
    if about[t][2] == "-":
        seq = seq.translate(COMPLEMENT)[::-1]
    if len(seq) >= 400 and "N" not in seq:
        transcripts[t] = seq

rng = random.Random(SEED)
by_gene = collections.defaultdict(list)
for t in transcripts:
    by_gene[about[t][0]].append(t)

# How many copies of each transcript a cell has. A gene uses up to three of its
# transcripts, one more than the others.
copies = {}
for gene in sorted(by_gene):
    if rng.random() < 0.2:
        continue  # not active in these cells
    level = rng.lognormvariate(3, 1.3)
    used = rng.sample(by_gene[gene], min(3, len(by_gene[gene])))
    for t, share in zip(used, (0.7, 0.2, 0.1)):
        copies[t] = level * share

# The genes that change are ones with enough reads to see it.
levels = collections.Counter()
for t, n in copies.items():
    levels[about[t][0]] += n * len(transcripts[t])
middle = sorted(g for g, _ in levels.most_common(200)[20:])
changed = dict(zip(rng.sample(middle, 20), [4.0] * 10 + [0.25] * 10))

truth = collections.defaultdict(collections.Counter)
for sample, group in SAMPLES.items():
    noise = {g: rng.lognormvariate(0, 0.1) for g in sorted(levels)}
    names = sorted(copies)
    weights = []
    for t in names:
        gene = about[t][0]
        fold = changed.get(gene, 1.0) if group == "treated" else 1.0
        weights.append(copies[t] * noise[gene] * fold * (len(transcripts[t]) - 200))
    total = list(itertools.accumulate(weights))
    reads = ([], [])
    for n in range(PAIRS):
        t = names[bisect.bisect(total, rng.random() * total[-1])]
        seq = transcripts[t]
        size = min(len(seq), max(50, round(rng.gauss(220, 60))))
        start = rng.randrange(len(seq) - size + 1)
        fragment = seq[start:start + size]
        truth[about[t][0]][sample] += 1
        # Reverse-stranded: the first read is the transcript's other strand.
        ends = (fragment.translate(COMPLEMENT)[::-1], fragment)
        for mate, (end, adapter) in enumerate(zip(ends, ADAPTERS)):
            read = list((end + adapter + "G" * LENGTH)[:LENGTH])
            quality = ["F"] * LENGTH
            at = -1
            while True:
                at += 1 + int(rng.expovariate(ERROR_RATE))
                if at >= LENGTH:
                    break
                read[at] = rng.choice("ACGT".replace(read[at], ""))
                quality[at] = ","
            reads[mate].append(f"@{n + 1}\n{''.join(read)}\n+\n{''.join(quality)}\n")
    for mate, text in enumerate(reads, 1):
        write_gz(out / f"{sample}_{mate}.fastq.gz", "".join(text))

with open(out / "samples.csv", "w") as f:
    f.write("sample,fastq_1,fastq_2,strandedness\n")
    for s in SAMPLES:
        f.write(f"{s},{s}_1.fastq.gz,{s}_2.fastq.gz,auto\n")

names = {about[t][0]: about[t][1] for t in transcripts}
with open(out / "truth.tsv", "w") as f:
    f.write("gene_id\tgene_name\t" + "\t".join(SAMPLES) + "\n")
    for gene in sorted(names):
        f.write(f"{gene}\t{names[gene]}\t" + "\t".join(str(truth[gene][s]) for s in SAMPLES) + "\n")
with open(out / "changed_genes.tsv", "w") as f:
    f.write("gene_id\tgene_name\ttreated_over_control\n")
    for gene, fold in sorted(changed.items(), key=lambda c: names[c[0]]):
        f.write(f"{gene}\t{names[gene]}\t{fold}\n")
