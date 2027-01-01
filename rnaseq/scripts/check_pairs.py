"""Stops if two files of paired reads don't belong together.

    python check_pairs.py <first reads .fastq.gz> <second reads .fastq.gz>

The reads of a pair are at the same place in both files and have the same name.
If they don't, such as when a samplesheet names another sample's file or a read
was lost from one file, the pairs are wrong, and the counts would be wrong too.

Some programs end the names with the number of the read, such as /1 and /2.
Those endings may differ.
"""

import itertools
import re
import subprocess
import sys

NUMBER = re.compile(rb"(?<=[/._:-])[12]$")


def names(path):
    """The first line of each read. gzip itself unpacks faster than Python's."""
    with subprocess.Popen(["gzip", "-cd", path], stdout=subprocess.PIPE) as p:
        yield from itertools.islice(p.stdout, 0, None, 4)
    if p.returncode:
        sys.exit(f"ERROR: {path} can't be unpacked. It may be cut off.")


def belong_together(a, b):
    a, b = ((line.split(None, 1) or [b""])[0] for line in (a, b))
    if a == b:
        return True
    first, second = NUMBER.search(a), NUMBER.search(b)
    return bool(first and second) and a[:-1] == b[:-1]


for n, (a, b) in enumerate(itertools.zip_longest(names(sys.argv[1]), names(sys.argv[2])), 1):
    if a is None or b is None:
        sys.exit(f"ERROR: The two read files don't belong together: one ends after {n - 1:,} reads, and the other has more.")
    if a != b and not belong_together(a, b):
        sys.exit(
            f"ERROR: The two read files don't belong together: read {n:,} is called "
            f"{a.decode(errors='replace').strip()} in the first and "
            f"{b.decode(errors='replace').strip()} in the second. Check that the samplesheet "
            "names the right files, and that none was changed since it was sequenced."
        )
