#!/usr/bin/env python3
"""Globally align two single-sequence FASTA files and summarise differences."""

import argparse

from Bio import Align, SeqIO


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare two single-sequence FASTA files."
    )
    parser.add_argument("fasta_a", help="first FASTA file (e.g. broiler)")
    parser.add_argument("fasta_b", help="second FASTA file (e.g. White Leghorn)")
    return parser.parse_args()


def main():
    args = parse_args()
    seq_a = SeqIO.read(args.fasta_a, "fasta").seq.upper()
    seq_b = SeqIO.read(args.fasta_b, "fasta").seq.upper()

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1
    aligner.mismatch_score = -2
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1

    alignment = aligner.align(seq_a, seq_b)[0]
    counts = alignment.counts()

    print(f"Length A: {len(seq_a)} bp, length B: {len(seq_b)} bp")
    print(f"Identities: {counts.identities}, mismatches: {counts.mismatches}, gaps: {counts.gaps}")
    print(alignment)


if __name__ == "__main__":
    main()
