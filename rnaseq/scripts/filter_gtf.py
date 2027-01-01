# Adapted from nf-core/rnaseq. The original was written by Olga Botvinnik, with
# subsequent reworking by Jonathan Manning and Nico Trummer. Its license:
#
# MIT License
#
# Copyright (c) The nf-core/rnaseq team
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

"""nf-core/rnaseq 3.26.0's GTF filter (modules/nf-core/custom/gtffilter), with
the Nextflow template placeholders turned into arguments, and compressed files allowed:

  python filter_gtf.py <genome.fa> <genes.gtf> <genes.filtered.gtf>

Keeps GTF lines on sequences present in the FASTA that carry a
transcript_id, exactly as the original does.
"""

import gzip
import re
import sys


def open_text(path):
    """Opens a text file, compressed with gzip or not."""
    with open(path, "rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if compressed else open(path)


def extract_fasta_seq_names(fasta_name):
    with open_text(fasta_name) as fasta:
        return {line[1:].split(None, 1)[0] for line in fasta if line.startswith(">")}


def tab_delimited(file):
    import statistics

    with open_text(file) as f:
        data = f.read(102400)
        return statistics.median(line.count("\t") for line in data.split("\n"))


def filter_gtf(fasta, gtf_in, filtered_gtf_out):
    if tab_delimited(gtf_in) != 8:
        raise ValueError("Invalid GTF file: Expected 9 tab-separated columns.")
    seq_names_in_genome = extract_fasta_seq_names(fasta)
    line_count = 0
    with open_text(gtf_in) as gtf, open(filtered_gtf_out, "w") as out:
        for line in gtf:
            seq_name = line.split("\t")[0]
            if seq_name in seq_names_in_genome and re.search(r'transcript_id "([^"]+)"', line):
                out.write(line)
                line_count += 1
    if line_count == 0:
        raise ValueError(
            "No line of the annotation is on a sequence of the genome, so they don't belong "
            "together. Check that both name chromosomes the same way: Ensembl writes 1 where "
            "GENCODE and UCSC write chr1."
        )
    print(f"kept {line_count} lines", file=sys.stderr)


filter_gtf(sys.argv[1], sys.argv[2], sys.argv[3])
