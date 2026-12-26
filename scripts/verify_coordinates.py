#!/usr/bin/env python3
"""Verify strand-aware coordinates in a gRNA candidate TSV file.

For every row, the 23-nt region starting at `start` on the forward strand
must equal protospacer + PAM (forward hits) or its reverse complement
(reverse hits).
"""

import argparse
import csv
import sys

from Bio import SeqIO

REGION_LEN = 23  # 20-nt protospacer + 3-nt PAM


def parse_args():
    parser = argparse.ArgumentParser(
        description="Check gRNA candidate coordinates against the source FASTA."
    )
    parser.add_argument("fasta", help="FASTA file with a single sequence")
    parser.add_argument("tsv", help="candidate TSV written by find_grna_candidates.py")
    return parser.parse_args()


def main():
    args = parse_args()
    record = SeqIO.read(args.fasta, "fasta")
    total = 0
    failures = 0

    with open(args.tsv) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            total += 1
            start = int(row["start"])

            # `start` is 1-based, Python slicing is 0-based
            region = record.seq[start - 1 : start - 1 + REGION_LEN]
            if row["strand"] == "-":
                region = region.reverse_complement()

            observed = str(region).upper()
            expected = row["protospacer"] + row["pam"]

            if observed != expected:
                failures += 1
                print(f"MISMATCH strand={row['strand']} start={start}")
                print(f"  expected: {expected}")
                print(f"  observed: {observed}")

    print(f"Checked {total} rows, {failures} mismatches")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
