"""Makes the count table in this folder, whose right answer is known.

    python3 make_data.py <new folder>

Nine samples of 1,200 made-up genes: three controls, three given drug A and three given
drug B. Each group has one sample from each of three batches. The counts are random, with
the spread between samples that real RNA-seq has (a negative binomial distribution), and
the same each time that this runs.
"""

import math
import pathlib
import random
import sys

GENES = 1200
# The sequencing depth of each sample, compared with the first.
SAMPLES = {
    "control_1": ("control", "day1", 1.0),
    "control_2": ("control", "day2", 2.0),
    "control_3": ("control", "day3", 0.7),
    "drug_a_1": ("drug_a", "day1", 1.3),
    "drug_a_2": ("drug_a", "day2", 0.8),
    "drug_a_3": ("drug_a", "day3", 1.6),
    "drug_b_1": ("drug_b", "day1", 0.9),
    "drug_b_2": ("drug_b", "day2", 1.2),
    "drug_b_3": ("drug_b", "day3", 1.1),
}
DISPERSION = 0.03
rng = random.Random(20270102)


def poisson(mean):
    """How many random arrivals fit in a time of `mean`."""
    n, left = -1, mean
    while left >= 0:
        left -= rng.expovariate(1)
        n += 1
    return n


def main(folder):
    folder.mkdir(parents=True)
    order = list(range(GENES))
    rng.shuffle(order)
    # Times 4 or divided by 4 with a drug.
    effect = {"control": {}, "drug_a": {}, "drug_b": {}}
    groups = {"a_up": order[:60], "a_down": order[60:120], "b_up": order[120:150], "b_down": order[150:180]}
    effect["drug_a"] = {**dict.fromkeys(groups["a_up"], 4), **dict.fromkeys(groups["a_down"], 0.25)}
    effect["drug_b"] = {**dict.fromkeys(groups["b_up"], 4), **dict.fromkeys(groups["b_down"], 0.25)}
    # A third of the genes depend on the day, by up to three times.
    day = {
        g: {d: math.exp(rng.uniform(-0.55, 0.55)) for d in ("day1", "day2", "day3")}
        for g in rng.sample(range(GENES), GENES // 3)
    }
    names = [f"GENE{g + 1:04}" for g in range(GENES)]

    with open(folder / "gene_counts.tsv", "w") as out:
        out.write("\t".join(["gene_id", "gene_name", *SAMPLES]) + "\n")
        for g in range(GENES):
            # Genes that change have enough reads for the change to be seen.
            usual = math.exp(rng.uniform(math.log(60), math.log(2000)) if g in order[:180] else rng.uniform(0, 7))
            row = [f"MADEUP{g + 1:05}", names[g]]
            for group, batch, depth in SAMPLES.values():
                mean = usual * depth * effect[group].get(g, 1) * day.get(g, {}).get(batch, 1)
                row.append(str(poisson(mean * rng.gammavariate(1 / DISPERSION, DISPERSION))))
            out.write("\t".join(row) + "\n")

    with open(folder / "samples.csv", "w") as out:
        out.write("sample,group,batch\n")
        out.writelines(f"{s},{group},{batch}\n" for s, (group, batch, _) in SAMPLES.items())

    with open(folder / "comparisons.csv", "w") as out:
        out.write("id,variable,reference,target,blocking\n")
        out.write("drug_a_vs_control,group,control,drug_a,batch\n")
        out.write("drug_b_vs_control,group,control,drug_b,batch\n")

    with open(folder / "changed_genes.tsv", "w") as out:
        out.write("gene_id\tgene_name\tdrug_a_over_control\tdrug_b_over_control\n")
        for g in sorted(order[:180]):
            a, b = (effect[d].get(g, 1) for d in ("drug_a", "drug_b"))
            out.write(f"MADEUP{g + 1:05}\t{names[g]}\t{a}\t{b}\n")

    unchanged = order[180:]
    sets = {
        "RAISED_BY_DRUG_A": groups["a_up"][:30],
        "LOWERED_BY_DRUG_A": groups["a_down"][:30],
        "RAISED_BY_DRUG_B": groups["b_up"][:25],
        **{f"UNCHANGED_{i + 1}": unchanged[i * 40 : i * 40 + 40] for i in range(7)},
    }
    with open(folder / "gene_sets.gmt", "w") as out:
        for name, genes in sets.items():
            out.write("\t".join([name, "made up", *(names[g] for g in sorted(genes))]) + "\n")


main(pathlib.Path(sys.argv[1]))
