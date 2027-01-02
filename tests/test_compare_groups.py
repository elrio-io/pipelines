"""The pipeline that compares groups, run with the real tools on counts whose changes are
known (test-data/compare_groups)."""

import concurrent.futures
import csv
import math
import random
import statistics
import unittest

from harness import ROOT, Sandbox, table

DATA = ROOT / "test-data" / "compare_groups"
RNASEQ = ROOT / "test-data" / "rnaseq"


def number(text):
    return math.nan if text == "NA" else float(text)


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.reader(f))


class CompareGroups(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.box = Sandbox()
        cls.addClassCleanup(cls.box.close)
        cls.box.elrio("pipelines", "add", "compare_groups", ROOT / "compare_groups", "--version", "1.0")
        cls.good = cls.compare(gene_sets=DATA / "gene_sets.gmt")
        cls.changed = table((DATA / "changed_genes.tsv").read_text())
        cls.counts = [line.split("\t") for line in (DATA / "gene_counts.tsv").read_text().splitlines()]

    @classmethod
    def compare(cls, *options, check=True, **files):
        files = {
            "counts": DATA / "gene_counts.tsv",
            "samples": DATA / "samples.csv",
            "comparisons": DATA / "comparisons.csv",
            **files,
        }
        given = [x for name, path in files.items() for x in (f"--{name.replace('_', '-')}", path)]
        return cls.box.run("compare_groups", *given, *options, check=check)

    def write(self, name, rows, separator=","):
        path = self.box.dir / name
        path.write_text("".join(separator.join(map(str, row)) + "\n" for row in rows))
        return path

    def results(self, run, comparison, output="results"):
        return table(self.box.output(run, f"compare[{comparison}]", output))

    def expected(self, drug):
        """The genes that were made to change, with their log2 fold changes."""
        found = {g: math.log2(float(row[f"{drug}_over_control"])) for g, row in self.changed.items()}
        return {g: change for g, change in found.items() if change != 0}

    def test_it_finds_the_genes_that_were_made_to_change(self):
        for drug, how_many in (("drug_a", 120), ("drug_b", 60)):
            with self.subTest(drug):
                made = self.expected(drug)
                self.assertEqual(len(made), how_many)
                found = self.results(self.good, f"{drug}_vs_control", "changed")
                self.assertEqual(set(made) - set(found), set())
                # One in 20 may be there by chance.
                self.assertLessEqual(len(set(found) - set(made)), how_many * 0.05)
                errors = [float(found[g]["log2FoldChange"]) - change for g, change in made.items()]
                self.assertLess(abs(statistics.mean(errors)), 0.1)
                self.assertLess(max(map(abs, errors)), 1)

    def test_the_results_have_every_gene_with_the_smallest_p_value_first(self):
        found = self.results(self.good, "drug_a_vs_control")
        self.assertEqual(len(found), 1200)
        self.assertEqual(found["MADEUP00553"]["gene_name"], "GENE0553")
        p = [number(row["padj"]) for row in found.values()]
        known = [x for x in p if not math.isnan(x)]
        self.assertEqual(p[: len(known)], sorted(known))

    def test_a_sample_that_was_sequenced_more_deeply_is_scaled_down(self):
        sizes = table(self.box.output(self.good, "normalize", "size_factors"))
        found = float(sizes["control_2"]["size_factor"]) / float(sizes["control_3"]["size_factor"])
        self.assertAlmostEqual(found / (2.0 / 0.7), 1, delta=0.05)
        normalized = table(self.box.output(self.good, "normalize", "normalized"))
        n = {s: sum(float(row[s]) for g, row in normalized.items() if g not in self.changed) for s in sizes}
        self.assertLess(max(n.values()) / min(n.values()), 1.1)

    def test_gene_sets_that_were_made_to_change_are_found_and_the_others_arent(self):
        for comparison, expected in (
            ("drug_a_vs_control", {"RAISED_BY_DRUG_A": "drug_a", "LOWERED_BY_DRUG_A": "control"}),
            ("drug_b_vs_control", {"RAISED_BY_DRUG_B": "drug_b"}),
        ):
            with self.subTest(comparison):
                sets = table(self.box.output(self.good, f"gene_sets[{comparison}]", "table"))
                self.assertEqual(len(sets), 10)
                found = {name: row["higher_in"] for name, row in sets.items() if float(row["fdr"]) <= 0.05}
                self.assertEqual(found, expected)

    def test_running_gsea_again_gives_the_same_files(self):
        again = self.compare("--reuse-from", self.good["number"], "--rerun", "gene_sets", gene_sets=DATA / "gene_sets.gmt")
        step = "gene_sets[drug_a_vs_control]"
        self.assertTrue(again["steps"][step]["executed"])
        self.assertEqual(again["steps"][step]["outputs"], self.good["steps"][step]["outputs"])
        # GSEA writes the date to the minute, so two runs in the same minute agree by luck.
        folder = self.box.dir / "gsea_again"
        self.box.elrio("export", again["number"], folder)
        pages = list(folder.rglob("*.gsea/*.html"))
        self.assertTrue(pages)
        for page in pages:
            self.assertNotRegex(page.read_text(), r"\b[AP]M \d", page.name)

    def files(self, run):
        folder = self.box.dir / run["number"]
        self.box.elrio("export", run["number"], folder)
        found = {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}
        return {p for p in found if ".gsea/" not in p}, {p for p in found if p.endswith(".gsea/index.html")}

    def test_the_results_are_the_files_that_the_guide_lists(self):
        always = {"report/report.html", *(f"normalize/{n}.tsv" for n in ("normalized_counts", "stabilized_counts", "size_factors"))}
        drugs = [f"{d}_vs_control" for d in ("drug_a", "drug_b")]
        each = {f"compare/{d}/{d}{end}.tsv" for d in drugs for end in ("", ".changed")}
        self.assertEqual(self.files(self.compare()), (always | each, set()))
        self.assertEqual(self.files(self.good), (
            always | each | {f"gene_sets/{d}/{d}.gene_sets.tsv" for d in drugs},
            {f"gene_sets/{d}/{d}.gsea/index.html" for d in drugs},
        ))

    def test_the_report_shows_each_comparison(self):
        report = self.box.output(self.good, "report", "report")
        for text in ("drug_a_vs_control", "drug_b_vs_control", "GENE0553", "RAISED_BY_DRUG_A", "shuffled the genes", "can still be there by chance"):
            self.assertIn(text, report)
        # With shuffled genes, only sets under 5% count as found.
        self.assertIn("(FDR) of 5% or less", report)
        self.assertNotIn("25%", report)
        # Three charts of the samples and two for each comparison, all inside the file.
        self.assertEqual(report.count("data:image/png;base64,"), 7)
        self.assertNotIn("http", report)

    def test_names_that_r_or_gsea_would_trip_over_dont_change_the_numbers(self):
        """The same samples, called 1 to 9, in groups with spaces, signs and R's word for a missing
        value, one of them sequenced in two lanes, and with a sample that isn't used."""
        group = {"control": "NA", "drug_a": "+dox (24 h)", "drug_b": "-dox (24 h)"}
        rows = [["sample", "lane", "treatment", "day", "person"]]
        for i, (_, usual_group, batch) in enumerate(read_csv(DATA / "samples.csv")[1:], 1):
            for lane in ("L1", "L2") if i == 1 else ("L1",):
                rows.append([i, lane, group[usual_group], batch, "μ"])
        head, *counts = self.counts
        counts = [["Geneid", "gene_name", *range(1, 10), "unused"], *([*row, 7] for row in counts)]
        counts[1][1] = ""
        run = self.compare(
            counts=self.write("awkward.tsv", counts, "\t"),
            samples=self.write("awkward.csv", rows),
            comparisons=self.write("awkward_comparisons.csv", [
                ["id", "variable", "reference", "target", "blocking"],
                ["a", "treatment", "NA", "+dox (24 h)", "day"],
                ["b", "treatment", "+dox (24 h)", "-dox (24 h)", ""],
            ]),
            gene_sets=DATA / "gene_sets.gmt",
        )
        found, usual = self.results(run, "a"), self.results(self.good, "drug_a_vs_control")
        self.assertEqual(set(found), set(usual))
        for gene, row in usual.items():
            for column in ("log2FoldChange", "pvalue", "padj"):
                x, y = number(found[gene][column]), number(row[column])
                self.assertTrue(math.isnan(x) and math.isnan(y) or abs(x - y) < 1e-6, (gene, column, x, y))
        self.assertEqual(found["MADEUP00001"]["gene_name"], "MADEUP00001")
        sets = table(self.box.output(run, "gene_sets[a]", "table"))
        self.assertEqual(sets["RAISED_BY_DRUG_A"]["higher_in"], "+dox (24 h)")
        self.assertEqual(sets["LOWERED_BY_DRUG_A"]["higher_in"], "NA")
        other = table(self.box.output(run, "gene_sets[b]", "table"))
        self.assertEqual(other["RAISED_BY_DRUG_B"]["higher_in"], "-dox (24 h)")
        self.assertIn("left out: unused", self.box.output(run, "report", "report"))

    def test_blocking_takes_out_the_difference_between_batches(self):
        run = self.compare(comparisons=self.write("unblocked.csv", [
            ["id", "variable", "reference", "target"], ["drug_a_vs_control", "group", "control", "drug_a"],
        ]))
        self.assertNotIn("gene_sets[drug_a_vs_control]", run["steps"])
        errors = [
            statistics.median(float(row["lfcSE"]) for g, row in found.items() if g in self.expected("drug_a"))
            for found in (self.results(self.good, "drug_a_vs_control"), self.results(run, "drug_a_vs_control"))
        ]
        self.assertLess(errors[0], 0.95 * errors[1])

    def test_a_gene_set_that_differs_only_between_batches_isnt_found_when_the_batch_is_blocked(self):
        """One of four controls and three of four treated samples are from the second batch, so a
        difference between the batches looks like one between the groups."""
        batch = [1, 1, 1, 2, 1, 2, 2, 2]
        names = [f"{g}_{i}" for g in ("control", "treated") for i in range(1, 5)]
        sets = {"CHANGED": (0, 50), "BATCH": (50, 100), "ONLY_IN_ONE_BATCH": (100, 130)}
        sets.update({f"OTHER_{i}": (i, i + 50) for i in range(150, 1000, 50)})
        made = random.Random(1)
        counts = [["gene_id", *names]]
        for gene in range(1000):
            usual = math.exp(made.uniform(4, 7))
            row = [f"G{gene}"]
            for i, b in enumerate(batch):
                mean = usual * (2 if gene < 50 and i >= 4 else 1)
                if b == 2 and 50 <= gene < 100:
                    mean *= 2.5
                if b == 1 and 100 <= gene < 130:
                    mean = 0
                row.append(max(0, round(mean * math.exp(made.gauss(0, 0.17)))))
            counts.append(row)
        run = self.compare(
            counts=self.write("batches.tsv", counts, "\t"),
            samples=self.write("batches.csv", [["sample", "group", "batch"], *(
                [name, name.split("_")[0], f"b{b}"] for name, b in zip(names, batch)
            )]),
            comparisons=self.write("batches_comparisons.csv", [
                ["id", "variable", "reference", "target", "blocking"],
                ["blocked", "group", "control", "treated", "batch"], ["plain", "group", "control", "treated", ""],
            ]),
            gene_sets=self.write("batches.gmt", [
                [name, "made up", *(f"G{i}" for i in range(*genes))] for name, genes in sets.items()
            ], "\t"),
        )
        found = {
            comparison: {
                name for name, row in table(self.box.output(run, f"gene_sets[{comparison}]", "table")).items()
                if float(row["fdr"]) <= 0.05
            } for comparison in ("blocked", "plain")
        }
        self.assertLessEqual({"BATCH", "ONLY_IN_ONE_BATCH"}, found["plain"])
        self.assertEqual(found["blocked"], {"CHANGED"})

    def test_gene_sets_are_left_out_for_a_group_of_two_and_the_report_says_so(self):
        samples = [row for row in read_csv(DATA / "samples.csv") if row[0] != "drug_a_3"]
        run = self.compare(samples=self.write("two.csv", samples), gene_sets=DATA / "gene_sets.gmt")
        self.assertEqual(run["status"], "succeeded")
        self.assertEqual(table(self.box.output(run, "gene_sets[drug_a_vs_control]", "table")), {})
        self.assertEqual(len(table(self.box.output(run, "gene_sets[drug_b_vs_control]", "table"))), 10)
        report = self.box.output(run, "report", "report")
        self.assertEqual(report.count("weren't tested, because drug_a has only 2 samples"), 1)
        self.assertIn("RAISED_BY_DRUG_B", report)
        self.assertIn("gene_sets/drug_a_vs_control/drug_a_vs_control.gsea/index.html", self.files(run)[1])

    def test_settings_change_which_genes_are_used_and_which_count_as_changed(self):
        run = self.compare(
            "--min-count", "100", "--min-samples", "9", "--max-padj", "1e-10", "--min-fold-change", "4", "--shrink", "no"
        )
        used = {row[0] for row in self.counts[1:] if min(map(int, row[2:])) >= 100}
        found = self.results(run, "drug_a_vs_control")
        self.assertEqual(set(found), used)
        self.assertIn("stat", found[next(iter(found))])
        changed = {
            g for g, row in found.items()
            if number(row["padj"]) <= 1e-10 and abs(float(row["log2FoldChange"])) >= 2
        }
        self.assertTrue(5 < len(changed) < 115, len(changed))
        self.assertEqual(set(self.results(run, "drug_a_vs_control", "changed")), changed)

    def test_with_seven_samples_in_each_group_gsea_shuffles_samples(self):
        # Each sample three times over, which is fine for seeing what is shuffled.
        names = [f"{s}_{i}" for i in range(3) for s in self.counts[0][2:]]
        samples = read_csv(DATA / "samples.csv")
        run = self.compare(
            counts=self.write("many.tsv", [["gene_id", "gene_name", *names], *(r[:2] + r[2:] * 3 for r in self.counts[1:])], "\t"),
            samples=self.write("many.csv", [samples[0], *([f"{s}_{i}", g, b] for i in range(3) for s, g, b in samples[1:])]),
            gene_sets=DATA / "gene_sets.gmt",
        )
        report = self.box.output(run, "report", "report")
        self.assertIn("shuffled the samples", report)
        self.assertIn("(FDR) of 25% or less", report)

    def test_longer_transcripts_lower_the_normalized_counts_and_the_fold_change(self):
        # Gene lengths that are the same in every sample change nothing. In one gene they aren't.
        lengths = [self.counts[0], *([*r[:2], *[1000] * 9] for r in self.counts[1:])]
        lengths[2][2] = 4000
        # In another, they are in all three samples of drug A.
        self.assertNotIn(lengths[18][0], self.changed)
        lengths[18][5:8] = [4000] * 3
        run = self.compare(lengths=self.write("lengths.tsv", lengths, "\t"))
        with_lengths = table(self.box.output(run, "normalize", "normalized"))
        without = table(self.box.output(self.good, "normalize", "normalized"))
        for gene, control_1, control_2 in (("MADEUP00002", 4 ** (1 / 9 - 1), 4 ** (1 / 9)), ("MADEUP00005", 1, 1)):
            for sample, expected in (("control_1", control_1), ("control_2", control_2)):
                found = float(with_lengths[gene][sample]) / float(without[gene][sample])
                self.assertAlmostEqual(found, expected, delta=0.02)
        before, after = (self.results(r, "drug_a_vs_control")["MADEUP00018"] for r in (self.good, run))
        self.assertAlmostEqual(float(after["log2FoldChange"]) - float(before["log2FoldChange"]), -2, delta=0.4)
        self.assertLess(float(after["padj"]), 1e-6)

    def test_it_takes_the_counts_and_samplesheet_of_the_rnaseq_pipeline(self):
        rows = read_csv(RNASEQ / "samples.csv")
        samples = [[*rows[0], "group"], *([*row, row[0].split("_")[0]] for row in rows[1:])]
        run = self.compare(
            counts=RNASEQ / "truth.tsv",
            samples=self.write("rnaseq.csv", samples),
            comparisons=self.write("rnaseq_comparisons.csv", [
                ["id", "variable", "reference", "target", "blocking"], ["treated_vs_control", "group", "control", "treated", ""],
            ]),
        )
        made = table((RNASEQ / "changed_genes.tsv").read_text())
        self.assertEqual(set(self.results(run, "treated_vs_control", "changed")), set(made))

    def test_files_that_would_give_a_wrong_result_or_none_are_refused_with_the_reason(self):
        head, *rows = self.counts
        samples = read_csv(DATA / "samples.csv")
        per_million = [sum(int(r[i]) for r in rows) / 1e6 for i in range(2, 11)]
        columns = ["id", "variable", "reference", "target", "blocking"]

        def counts(change):
            return {"counts": [head, *([*r[:2], *(change(float(x), i) for i, x in enumerate(r[2:]))] for r in rows)]}

        def comparison(*row):
            return {"comparisons": [columns, row]}

        cases = {
            "tpm": (counts(lambda x, i: x / per_million[i]), "they are TPM"),
            "logarithms": (counts(lambda x, i: math.log2(x + 1)), "look like logarithms"),
            "negative": (counts(lambda x, i: x - 5), "negative numbers"),
            "empty_sample": (counts(lambda x, i: 0 if i == 3 else int(x)), "no gene has any reads in drug_a_1"),
            "not_a_number": ({"counts": [head, [*rows[0][:-1], "#REF!"], *rows[1:]]}, 'such as "#REF!" for MADEUP00001 in drug_b_3'),
            "gene_twice": ({"counts": [head, *rows, rows[4]]}, "more than one row for MADEUP00005"),
            "missing_sample": ({"samples": [*samples, ["drug_c_1", "drug_c", "day1"]]}, "no column for drug_c_1"),
            "no_group": ({"samples": [*samples[:-1], ["drug_b_3", "", "day3"]]}, "no group is given for drug_b_3"),
            "two_groups": ({"samples": [*samples, ["drug_b_3", "control", "day3"]]}, "drug_b_3 has more than one group: drug_b, control"),
            "misspelled_group": (comparison("x", "group", "Control", "drug_a", ""), 'no sample has the group "Control". They have control, drug_a, drug_b'),
            "misspelled_column": (comparison("x", "grp", "control", "drug_a", ""), 'no column called "grp"'),
            "with_itself": (comparison("x", "group", "control", "control", ""), "compares control with itself"),
            "same_id": ({"comparisons": [columns, ["x", "group", "control", "drug_a", ""], ["x", "group", "control", "drug_b", ""]]}, "two comparisons are called x"),
            "batch_is_group": ({
                "samples": [samples[0], *([s, g, g] for s, g, _ in samples[1:])],
            }, "can't tell the effect of group from that of batch"),
            "other_group_alone_in_its_batch": ({
                "samples": [samples[0], *([s, g, "day9" if g == "drug_b" else b] for s, g, b in samples[1:])],
                **comparison("x", "group", "control", "drug_a", "batch"),
            }, "because of samples that this comparison doesn't compare"),
            "one_each": ({
                "samples": [samples[0], samples[1], samples[4]], **comparison("x", "group", "control", "drug_a", ""),
            }, "too few samples"),
            "other_species": ({"gene_sets": [["SET", "made up", *(f"Gene{i}" for i in range(50))]]}, "none of the 1 gene sets has 15 to 500"),
        }

        def refused(name):
            files, why = cases[name]
            tabs = {"counts", "gene_sets"}
            paths = {k: self.write(f"{name}_{k}", rows, "\t" if k in tabs else ",") for k, rows in files.items()}
            return name, why, self.compare(check=False, **paths)

        with concurrent.futures.ThreadPoolExecutor(4) as pool:
            for name, why, run in pool.map(refused, cases):
                with self.subTest(name):
                    self.assertEqual(run["status"], "failed")
                    self.assertIn(why, run["steps"]["check"]["failure"]["stderr_tail"])

    def test_a_filter_that_leaves_no_genes_is_refused(self):
        run = self.compare("--min-samples", "10", check=False)
        self.assertIn("Lower min_count or min_samples", run["steps"]["normalize"]["failure"]["stderr_tail"])

    def test_a_threshold_that_isnt_a_number_is_refused(self):
        run = self.compare("--max-padj", "5%", check=False)
        failure = run["steps"]["compare[drug_a_vs_control]"]["failure"]
        self.assertIn('max_padj must be a number from 0 to 1, not "5%"', failure["stderr_tail"])


if __name__ == "__main__":
    unittest.main()
