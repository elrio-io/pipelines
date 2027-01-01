"""The RNA-seq pipeline, run with the real tools on reads made from known amounts of each
gene (test-data/rnaseq)."""

import shutil
import unittest

from harness import ROOT, Sandbox, read_gz, table, write_gz

DATA = ROOT / "test-data" / "rnaseq"
PAIRS = 75_000


def named(source, mate):
    """A sample's reads, with names that say which sample they are from, as a sequencer's do,
    and which read of the pair they are, as some programs write."""
    lines = read_gz(DATA / f"{source}_{mate}.fastq.gz")
    lines[::4] = [f"@{source}:{name[1:]}/{mate}" for name in lines[::4]]
    return lines


class Rnaseq(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.box = Sandbox()
        cls.addClassCleanup(cls.box.close)
        cls.box.elrio("pipelines", "add", "rnaseq", ROOT / "rnaseq", "--version", "1.0")
        cls.good = cls.box.run(*cls.options(cls.samplesheet()))

    @classmethod
    def options(cls, sheet):
        return ["rnaseq", "--samplesheet", sheet, "--genome", DATA / "genome.fa.gz", "--gtf", DATA / "genes.gtf.gz"]

    @classmethod
    def samplesheet(cls):
        """The reads in every way that the pipeline takes them. Files are copied, because a
        samplesheet may not name one twice. The reads are reverse-stranded, so the other way
        round they are forward, and half of each is unstranded."""
        rows = ["sample,fastq_1,fastq_2,strandedness"]
        for sample, source, mates, strandedness in [
            ("control_1", "control_1", (1, 2), "auto"),
            ("control_2", "control_2", (1, 2), "reverse"),
            ("treated_1", "treated_1", (1, 2), "auto"),
            ("treated_2", "treated_2", (1, 2), "auto"),
            ("two_lanes", "control_1", (1, 2), "auto"),
            ("two_lanes", "control_2", (1, 2), "auto"),
            ("swapped", "treated_2", (2, 1), "auto"),
            ("forward", "treated_1", (2, 1), "forward"),
            ("unstranded", "control_1", (1, 2), "unstranded"),
            ("unstranded", "control_2", (2, 1), "unstranded"),
            ("single_auto", "treated_1", (1,), "auto"),
            ("single_reverse", "treated_1", (1,), "reverse"),
            ("single_forward", "treated_1", (2,), "forward"),
            ("single_unstranded", "control_1", (1,), "unstranded"),
            ("single_unstranded", "control_2", (2,), "unstranded"),
        ]:
            files = ["", ""]
            for i, mate in enumerate(mates):
                files[i] = f"{sample}_{source}_{mate}.fastq.gz"
                if sample == "control_1":
                    write_gz(cls.box.dir / files[i], named(source, mate))
                else:
                    shutil.copyfile(DATA / f"{source}_{mate}.fastq.gz", cls.box.dir / files[i])
            rows.append(",".join([sample, *files, strandedness]))
        sheet = cls.box.dir / "samples.csv"
        sheet.write_text("\n".join(rows) + "\n")
        return sheet

    def counts(self):
        return table(self.box.output(self.good, "merge_counts", "counts"))

    def test_each_gene_gets_the_reads_that_were_made_from_it(self):
        counts = self.counts()
        truth = table((DATA / "truth.tsv").read_text())
        # Of the genes with at least 50 pairs, how many in 100 must be within 5% of the number
        # that was made. A few can't be told apart: one's sequence lies inside another's.
        for sample, made_from, at_least in [
            ("control_1", ["control_1"], 95),
            ("control_2", ["control_2"], 95),
            ("treated_1", ["treated_1"], 95),
            ("treated_2", ["treated_2"], 95),
            ("two_lanes", ["control_1", "control_2"], 95),
            ("swapped", ["treated_2"], 95),
            ("forward", ["treated_1"], 95),
            ("unstranded", ["control_1", "control_2"], 90),
            # One read of each pair says less about where it came from.
            ("single_auto", ["treated_1"], 90),
            ("single_reverse", ["treated_1"], 90),
            ("single_forward", ["treated_1"], 90),
            ("single_unstranded", ["control_1", "control_2"], 85),
        ]:
            with self.subTest(sample):
                made = {g: sum(int(row[s]) for s in made_from) for g, row in truth.items()}
                total = sum(float(row[sample]) for row in counts.values())
                self.assertAlmostEqual(total / (PAIRS * len(made_from)), 1, delta=0.001)
                genes = [g for g, n in made.items() if n >= 50]
                self.assertGreater(len(genes), 200)
                close = sum(abs(float(counts[g][sample]) / made[g] - 1) <= 0.05 for g in genes)
                self.assertGreaterEqual(100 * close / len(genes), at_least)

    def test_the_genes_that_were_made_to_change_do(self):
        counts = self.counts()
        changed = table((DATA / "changed_genes.tsv").read_text())
        self.assertEqual(len(changed), 20)
        for gene, row in changed.items():
            n = {s: float(counts[gene][s]) for s in ("control_1", "control_2", "treated_1", "treated_2")}
            found = (n["treated_1"] + n["treated_2"]) / (n["control_1"] + n["control_2"])
            with self.subTest(row["gene_name"]):
                self.assertTrue(0.5 < found / float(row["treated_over_control"]) < 2, found)

    def test_genes_have_their_names(self):
        self.assertEqual(self.counts()["ENSG00000015475"]["gene_name"], "BID")

    def test_the_table_of_samples_has_their_strandedness_and_how_many_reads_were_counted(self):
        samples = table(self.box.output(self.good, "merge_counts", "samples"))
        self.assertEqual(len(samples), 12)
        for sample, row in samples.items():
            expected = {
                "swapped": "forward",
                "forward": "forward",
                "single_forward": "forward",
                "unstranded": "unstranded",
                "single_unstranded": "unstranded",
            }.get(sample, "reverse")
            with self.subTest(sample):
                self.assertEqual(row["strandedness"], expected)
                self.assertTrue(99.5 <= float(row["counted_percent"]) <= 100, row)

    def test_tpm_adds_up_to_a_million(self):
        tpm = list(table(self.box.output(self.good, "merge_counts", "tpm")).values())
        for sample in list(tpm[0])[2:]:
            with self.subTest(sample):
                self.assertAlmostEqual(sum(float(row[sample]) for row in tpm), 1e6, delta=100)

    def test_the_report_has_every_tools_checks(self):
        report = self.box.output(self.good, "multiqc", "report")
        for tool in ("FastQC", "Trim Galore", "Salmon"):
            self.assertIn(tool, report)

    def test_the_web_form_pairs_a_folders_files_and_starts_with_auto(self):
        built = self.box.rows_from_folder("rnaseq", DATA)
        self.assertEqual([r["key"] for r in built["rows"]], ["control_1", "control_2", "treated_1", "treated_2"])
        self.assertEqual(built["unpaired"], [])
        strandedness = next(c for c in built["columns"] if c["name"] == "strandedness")
        self.assertEqual(strandedness.get("prefill"), "auto")

    def test_two_read_files_that_dont_belong_together_stop_their_sample(self):
        """They would be counted as pairs, and nothing else would show that the counts are wrong."""
        first, second = named("control_1", 1), named("control_1", 2)
        bad = {
            "other_sample": (first, named("control_2", 2)),
            "read_lost": (first[:-4], second[4:]),
            "shorter": (first, second[:-4]),
        }
        rows = ["sample,fastq_1,fastq_2,strandedness"]
        for sample, files in bad.items():
            for mate, lines in enumerate(files, 1):
                write_gz(self.box.dir / f"{sample}_{mate}.fastq.gz", lines)
            rows.append(f"{sample},{sample}_1.fastq.gz,{sample}_2.fastq.gz,auto")
        sheet = self.box.dir / "bad.csv"
        sheet.write_text("\n".join(rows) + "\n")
        run = self.box.run(*self.options(sheet), "--reuse-from", self.good["number"], check=False)
        self.assertEqual(run["status"], "failed")
        for sample in bad:
            with self.subTest(sample):
                failure = run["steps"][f"trim[{sample}]"]["failure"]
                self.assertIn("don't belong together", failure["reason"]["last_error"])


if __name__ == "__main__":
    unittest.main()
