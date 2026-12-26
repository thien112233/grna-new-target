#!/usr/bin/env python3
"""Find the longest ATG-initiated ORF in a single-sequence FASTA (both strands).

Reports ORF coordinates in forward-strand, 1-based coordinates, the protein
translation and the sequence around the stop codon (read in gene direction).
"""

import argparse

from Bio import SeqIO
from Bio.Seq import Seq

STOP_CODONS = {"TAA", "TAG", "TGA"}
CONTEXT = 30


def longest_orf(seq):
    """Return (start, end), 0-based and half-open, of the longest ORF.

    The ORF runs from ATG to the first in-frame stop codon, stop included.
    Returns None if no complete ORF exists.
    """
    best = None
    for frame in range(3):
        i = frame
        while i + 3 <= len(seq):
            if seq[i : i + 3] == "ATG":
                j = i
                while j + 3 <= len(seq) and seq[j : j + 3] not in STOP_CODONS:
                    j += 3
                if j + 3 <= len(seq):
                    if best is None or (j + 3 - i) > (best[1] - best[0]):
                        best = (i, j + 3)
                    i = j + 3
                    continue
            i += 3
    return best


def parse_args():
    parser = argparse.ArgumentParser(description="Find the longest ORF in a FASTA file.")
    parser.add_argument("fasta", help="FASTA file with a single sequence")
    return parser.parse_args()


def main():
    args = parse_args()
    record = SeqIO.read(args.fasta, "fasta")
    forward = str(record.seq).upper()
    reverse = str(record.seq.reverse_complement()).upper()
    n = len(forward)

    found = []
    for strand, seq in (("+", forward), ("-", reverse)):
        orf = longest_orf(seq)
        if orf is not None:
            found.append((orf[1] - orf[0], strand, seq, orf))

    if not found:
        print("No complete ORF found.")
        return

    length, strand, seq, (start0, end0) = max(found)
    if strand == "+":
        fwd_start, fwd_end, stop_start = start0 + 1, end0, end0 - 2
    else:
        fwd_start, fwd_end, stop_start = n - end0 + 1, n - start0, n - end0 + 1

    protein = str(Seq(seq[start0:end0]).translate())
    print(f"Sequence length: {n} bp")
    print(f"ORF strand: {strand}")
    print(f"ORF length: {length} nt, protein: {length // 3 - 1} aa")
    print(f"ORF forward coordinates (1-based): {fwd_start}-{fwd_end}")
    print(f"Stop codon: {seq[end0 - 3:end0]}, forward coordinates {stop_start}-{stop_start + 2}")
    print(f"Protein: {protein}")
    upstream = seq[max(0, end0 - 3 - CONTEXT) : end0 - 3]
    downstream = seq[end0 : end0 + CONTEXT]
    print(f"Context (gene direction): {upstream}[{seq[end0 - 3:end0]}]{downstream}")


if __name__ == "__main__":
    main()
