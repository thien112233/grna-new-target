#!/usr/bin/env python3
"""Select gRNA candidates flanking a stop codon.

Reads the candidate TSV written by find_grna_candidates.py, computes the
SpCas9 cut position of every candidate (3 bp upstream of the PAM) and lists
the candidates closest to the stop codon on each side.
"""

import argparse
import csv

REGION_LEN = 23  # 20-nt protospacer + 3-nt PAM


def cut_after(strand, start):
    """Return the forward coordinate (1-based) of the base just left of the cut."""
    if strand == "+":
        return start + 16
    return start + 5


def overlaps(start, protect_start, protect_end):
    """Return True if the 23-nt region overlaps the protected interval."""
    if protect_start is None or protect_end is None:
        return False
    region_end = start + REGION_LEN - 1
    return start <= protect_end and region_end >= protect_start


def parse_args():
    parser = argparse.ArgumentParser(
        description="List gRNA candidates on each side of a stop codon."
    )
    parser.add_argument("tsv", help="candidate TSV from find_grna_candidates.py")
    parser.add_argument("--stop-start", type=int, required=True,
                        help="first base of the stop codon (1-based, forward strand)")
    parser.add_argument("--window", type=int, default=40,
                        help="max distance from cut to stop codon in nt (default: 40)")
    parser.add_argument("--protect-start", type=int, default=None,
                        help="start of a region that must not be cut (1-based)")
    parser.add_argument("--protect-end", type=int, default=None,
                        help="end of a region that must not be cut (1-based)")
    parser.add_argument("--top", type=int, default=10,
                        help="candidates to print per side (default: 10)")
    return parser.parse_args()


def main():
    args = parse_args()
    stop_start = args.stop_start
    stop_end = stop_start + 2

    rows = []
    with open(args.tsv) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            start = int(row["start"])
            cut = cut_after(row["strand"], start)
            if cut < stop_start:
                side, distance = "upstream", stop_start - cut - 1
            elif cut >= stop_end:
                side, distance = "downstream", cut - stop_end
            else:
                continue  # cut inside the stop codon
            if distance > args.window:
                continue
            rows.append({
                "side": side,
                "strand": row["strand"],
                "start": start,
                "cut": cut,
                "distance": distance,
                "protospacer": row["protospacer"],
                "pam": row["pam"],
                "gc": row["gc_percent"],
                "protected": overlaps(start, args.protect_start, args.protect_end),
            })

    header = "strand\tstart\tcut_after\tdistance\tprotospacer\tpam\tgc\tprotected_overlap"
    for side in ("upstream", "downstream"):
        subset = sorted((r for r in rows if r["side"] == side),
                        key=lambda r: r["distance"])
        print(f"\n{side}: {len(subset)} candidates within {args.window} nt of the stop codon")
        print(header)
        for r in subset[: args.top]:
            flag = "YES" if r["protected"] else "no"
            print(f"{r['strand']}\t{r['start']}\t{r['cut']}\t{r['distance']}\t"
                  f"{r['protospacer']}\t{r['pam']}\t{r['gc']}\t{flag}")


if __name__ == "__main__":
    main()
