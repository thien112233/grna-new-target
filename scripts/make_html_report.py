#!/usr/bin/env python3
"""Build a self-contained HTML map of gRNA candidates around a stop codon.

Inputs: a single-sequence FASTA (gene on the forward strand) and the candidate
TSV written by find_grna_candidates.py. The page shows a gene map (UTRs, CDS,
stop codon, optional protected region), the SpCas9 cut sites of the closest
candidates on each side of the stop codon, a zoomed sequence strip and a table.
Candidates are not yet checked for off-targets.
"""

import argparse
import csv
import html
from pathlib import Path
from string import Template

from Bio import SeqIO

from find_orf import longest_orf
from select_flanking_guides import REGION_LEN, cut_after, overlaps

SVG_WIDTH = 1000
MARGIN = 20
ROW_HEIGHT = 20
ZOOM_FLANK = 50
PAM_LEN = 3
PROTECT_LABEL = "stem-loop structure"
UPSTREAM_INFO = "Cut site before the stop codon, inside the coding sequence (CDS)."
DOWNSTREAM_INFO = "Cut site after the stop codon, in the 3' UTR."
UPSTREAM_TERM = (
    "A guide whose cut site lies before the stop codon, inside the coding sequence (CDS). "
    "Distance is the number of bases between the cut site and the stop codon."
)
DOWNSTREAM_TERM = (
    "A guide whose cut site lies after the stop codon, in the 3' UTR. One upstream and one "
    "downstream cut together remove the stop codon, so the reporter can be inserted in frame."
)
PROTECT_TERM = (
    "A region that should not be cut or altered. Here it is the histone 3' stem-loop, a short "
    "hairpin made of a 6-bp stem closing a 4-nt loop. Replication-dependent histone mRNAs have "
    "no poly(A) tail; this stem-loop, bound by the stem-loop binding protein (SLBP), defines "
    "the 3' end of the mRNA and supports its processing, export, translation and regulated "
    "degradation. A Cas9 cut here, or the small insertions and deletions made when the break is "
    "repaired, can break the hairpin and lower expression of the H2B fusion, so the donor must "
    "keep it intact. 'Overlaps' means the 23-nt guide region touches the protected interval; "
    "the cut itself may still lie outside it. The region was identified from the sequence "
    "pattern and is not confirmed in the NCBI annotation."
)

PAGE = Template("""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>${title}</title>
<style>
:root{--bg:#ffffff;--fg:#1d2430;--muted:#5b6575;--card:#f5f7fa;--line:#d5dbe3;
--utr:#b8c2d0;--cds:#4f8fd6;--stop:#d64545;--plus:#2f9e6f;--minus:#9b59d0;--warn:#e08a00}
@media (prefers-color-scheme: dark){:root{--bg:#14181f;--fg:#e6e9ee;--muted:#9aa4b2;
--card:#1d232d;--line:#2f3846;--utr:#4a5568;--cds:#4f8fd6;--stop:#ff6b6b;
--plus:#4cc38a;--minus:#c28bf0;--warn:#ffb347}}
body{margin:0 auto;max-width:1040px;padding:24px 16px 48px;background:var(--bg);color:var(--fg);
font:15px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif}
h1{font-size:22px;margin:0 0 4px}
h2{font-size:17px;margin:28px 0 8px}
.sub{color:var(--muted);margin:0}
.scroll{overflow-x:auto;background:var(--card);border:1px solid var(--line);border-radius:8px;padding:8px}
svg{display:block;min-width:760px}
svg text{fill:var(--fg);font-size:11px}
svg .group{font-size:12px;font-weight:600}
svg .axis{stroke:var(--muted);stroke-width:1}
svg .utr{fill:var(--utr)}
svg .cds{fill:var(--cds)}
svg .stop{fill:var(--stop)}
svg .onbar{fill:#fff;font-weight:600}
svg .prot{fill:var(--warn);fill-opacity:.35;stroke:var(--warn);stroke-dasharray:4 2}
svg .guide.plus{fill:var(--plus);fill-opacity:.55}
svg .guide.minus{fill:var(--minus);fill-opacity:.55}
svg .guide.flag{stroke:var(--warn);stroke-width:2}
svg .pam{fill:var(--fg);fill-opacity:.8}
svg .cut{stroke:var(--stop);stroke-width:2}
svg .stopline{stroke:var(--stop);stroke-dasharray:3 3;opacity:.6}
.legend{display:flex;flex-wrap:wrap;gap:6px 16px;margin:10px 2px 0;color:var(--muted);font-size:13px}
.legend i{display:inline-block;width:12px;height:12px;border-radius:2px;margin-right:5px;vertical-align:-1px}
.strip{font:13px/2.6 ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;padding:14px 8px 0;white-space:normal;word-break:break-all}
.b{position:relative;display:inline-block;padding:0 1px}
.b[data-n]::before{content:attr(data-n);position:absolute;top:-1.5em;left:0;font-size:10px;color:var(--muted);white-space:nowrap}
.b.utr{color:var(--muted)}
.b.cds{color:var(--cds)}
.b.stop{color:#fff;background:var(--stop);border-radius:2px}
.b.prot{background:rgba(224,138,0,.3);border-radius:2px}
.cutmark{display:inline-block;width:3px;height:1.4em;margin:0 1px;vertical-align:middle;background:var(--stop)}
.cutmark.upstream{background:var(--cds)}
table{border-collapse:collapse;width:100%;font-size:13px}
th,td{padding:6px 10px;text-align:left;border-bottom:1px solid var(--line);white-space:nowrap}
th{color:var(--muted);font-weight:600}
td.seq{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}
td.seq .pam{font-weight:700;color:var(--warn)}
.bad{color:var(--warn);font-weight:600}
dl{margin:0;display:grid;gap:10px}
dt{font-weight:600}
dd{margin:2px 0 0;color:var(--muted)}
svg .note{fill:var(--muted);font-size:11px}
ul{padding-left:20px;color:var(--muted)}
</style>
</head>
<body>
<h1>${title}</h1>
<p class="sub">${subtitle}</p>
<h2>Gene map</h2>
<div class="scroll">${map_svg}</div>
<div class="legend">
<span><i style="background:var(--utr)"></i>UTR</span>
<span><i style="background:var(--cds)"></i>coding sequence</span>
<span><i style="background:var(--stop)"></i>stop codon</span>
<span><i style="background:var(--plus)"></i>guide on + strand</span>
<span><i style="background:var(--minus)"></i>guide on - strand</span>
<span><i style="background:var(--fg)"></i>PAM</span>
<span><i style="background:var(--stop)"></i>Cas9 cut site</span>
${protect_legend}
</div>
<h2>Terms</h2>
${terms}
<h2>Sequence around the stop codon</h2>
<div class="scroll"><div class="strip">${zoom}</div></div>
<h2>Candidates</h2>
<div class="scroll">${table}</div>
<h2>Notes</h2>
<ul>${notes}</ul>
</body>
</html>
""")


def load_guides(tsv_path, stop_start, window, protect_start, protect_end):
    """Return candidates whose cut lies within `window` nt of the stop codon."""
    stop_end = stop_start + 2
    guides = []
    with open(tsv_path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            start = int(row["start"])
            cut = cut_after(row["strand"], start)
            if cut < stop_start:
                side, distance = "upstream", stop_start - cut - 1
            elif cut >= stop_end:
                side, distance = "downstream", cut - stop_end
            else:
                continue  # cut inside the stop codon
            if distance > window:
                continue
            guides.append({
                "side": side,
                "strand": row["strand"],
                "start": start,
                "cut": cut,
                "distance": distance,
                "protospacer": row["protospacer"],
                "pam": row["pam"],
                "gc": row["gc_percent"],
                "protected": overlaps(start, protect_start, protect_end),
            })
    guides.sort(key=lambda g: (g["distance"], g["start"]))
    return guides


def build_map(length, orf_start, stop_start, protein_len, groups, protect_start, protect_end):
    """Return an inline SVG with the gene model and one row per guide."""
    plot_w = SVG_WIDTH - 2 * MARGIN

    def x(pos):
        return MARGIN + (pos - 1) / length * plot_w

    def span(first, last):
        return max((last - first + 1) / length * plot_w, 2.0)

    def block(first, last, cls):
        return (f'<rect x="{x(first):.1f}" y="{bar_y}" width="{span(first, last):.1f}" '
                f'height="{bar_h}" class="{cls}"/>')

    parts = []
    bar_y, bar_h = 50, 22

    # Position axis
    parts.append(f'<line x1="{x(1):.1f}" y1="34" x2="{x(length + 1):.1f}" y2="34" class="axis"/>')
    parts.append(f'<text x="{x(1):.1f}" y="24">1</text>')
    for pos in range(100, length, 100):
        parts.append(f'<line x1="{x(pos):.1f}" y1="30" x2="{x(pos):.1f}" y2="38" class="axis"/>')
        if length - pos > 40:  # leave room for the end label
            parts.append(f'<text x="{x(pos):.1f}" y="24" text-anchor="middle">{pos}</text>')
    parts.append(f'<text x="{x(length + 1):.1f}" y="24" text-anchor="end">{length}</text>')

    # Gene model
    if orf_start > 1:
        parts.append(block(1, orf_start - 1, "utr"))
    parts.append(block(orf_start, stop_start - 1, "cds"))
    parts.append(block(stop_start, stop_start + 2, "stop"))
    if stop_start + 3 <= length:
        parts.append(block(stop_start + 3, length, "utr"))

    cds_mid = (x(orf_start) + x(stop_start)) / 2
    parts.append(f'<text x="{cds_mid:.1f}" y="{bar_y + 15}" text-anchor="middle" '
                 f'class="onbar">CDS ({protein_len} aa)</text>')
    if x(orf_start) - x(1) > 45:
        parts.append(f'<text x="{(x(1) + x(orf_start)) / 2:.1f}" y="{bar_y + 15}" '
                     f'text-anchor="middle" class="onbar">5\' UTR</text>')
    utr3_mid = (x(stop_start + 3) + x(length + 1)) / 2
    parts.append(f'<text x="{utr3_mid:.1f}" y="{bar_y + 15}" text-anchor="middle" '
                 f'class="onbar">3\' UTR</text>')
    parts.append(f'<text x="{x(stop_start):.1f}" y="{bar_y - 6}" text-anchor="middle">'
                 f'stop {stop_start}-{stop_start + 2}</text>')

    # Protected region
    if protect_start is not None:
        parts.append(f'<rect x="{x(protect_start):.1f}" y="{bar_y - 4}" '
                     f'width="{span(protect_start, protect_end):.1f}" height="{bar_h + 8}" class="prot"/>')
        parts.append(f'<text x="{x(protect_start):.1f}" y="{bar_y + bar_h + 16}">'
                     f'{PROTECT_LABEL} {protect_start}-{protect_end} (protected)</text>')

    # Guide rows
    y = bar_y + bar_h + 38
    titles = (("Upstream of the stop codon", UPSTREAM_INFO, groups[0]),
              ("Downstream of the stop codon", DOWNSTREAM_INFO, groups[1]))
    for title, info, group in titles:
        parts.append(f'<text x="{MARGIN}" y="{y}" class="group">{title} ({len(group)} shown)</text>')
        parts.append(f'<text x="{MARGIN}" y="{y + 14}" class="note">{info}</text>')
        y += 24
        for g in group:
            cls = "plus" if g["strand"] == "+" else "minus"
            if g["protected"]:
                cls += " flag"
            gx = x(g["start"])
            gw = REGION_LEN / length * plot_w
            pam_first = g["start"] + 20 if g["strand"] == "+" else g["start"]
            parts.append(f'<rect x="{gx:.1f}" y="{y}" width="{gw:.1f}" height="12" class="guide {cls}"/>')
            parts.append(f'<rect x="{x(pam_first):.1f}" y="{y}" width="{PAM_LEN / length * plot_w:.1f}" '
                         f'height="12" class="pam"/>')
            cx = x(g["cut"] + 1)
            parts.append(f'<line x1="{cx:.1f}" y1="{y - 3}" x2="{cx:.1f}" y2="{y + 15}" class="cut"/>')
            label = (f'{g["strand"]} {g["start"]}-{g["start"] + REGION_LEN - 1}, '
                     f'{g["distance"]} nt from stop')
            if gx + gw + 200 < SVG_WIDTH:
                parts.append(f'<text x="{gx + gw + 6:.1f}" y="{y + 10}">{label}</text>')
            else:
                parts.append(f'<text x="{gx - 6:.1f}" y="{y + 10}" text-anchor="end">{label}</text>')
            y += ROW_HEIGHT
        y += 22

    parts.append(f'<line x1="{x(stop_start + 1):.1f}" y1="{bar_y + bar_h}" '
                 f'x2="{x(stop_start + 1):.1f}" y2="{y - 10}" class="stopline"/>')
    return (f'<svg viewBox="0 0 {SVG_WIDTH} {y}" width="100%" role="img" '
            f'aria-label="Gene map with gRNA candidates">' + "".join(parts) + "</svg>")


def build_zoom(seq, orf_start, stop_start, shown, protect_start, protect_end):
    """Return the sequence strip around the stop codon with cut marks."""
    lo = max(1, stop_start - ZOOM_FLANK)
    hi = stop_start + 2 + ZOOM_FLANK
    if protect_end is not None:
        hi = max(hi, protect_end + 10)
    hi = min(len(seq), hi)
    cuts = {g["cut"]: g["side"] for g in shown}

    out = []
    for pos in range(lo, hi + 1):
        classes = ["b"]
        if stop_start <= pos <= stop_start + 2:
            classes.append("stop")
        elif orf_start <= pos < stop_start:
            classes.append("cds")
        else:
            classes.append("utr")
        if protect_start is not None and protect_start <= pos <= protect_end:
            classes.append("prot")
        number = f' data-n="{pos}"' if pos % 10 == 0 else ""
        out.append(f'<span class="{" ".join(classes)}"{number} title="{pos}">{seq[pos - 1]}</span>')
        if pos in cuts:
            out.append(f'<span class="cutmark {cuts[pos]}" title="cut after {pos}"></span>')
    return "".join(out)


def build_table(shown):
    """Return the candidate table as HTML."""
    head = ("<table><thead><tr><th>Side</th><th>Strand</th><th>Region</th><th>Cut after</th>"
            "<th>Distance (nt)</th><th>Protospacer + PAM (5'-3')</th><th>GC %</th>"
            "<th>Protected overlap</th></tr></thead><tbody>")
    rows = []
    for g in shown:
        end = g["start"] + REGION_LEN - 1
        flag = '<span class="bad">overlaps</span>' if g["protected"] else "no"
        rows.append(
            f'<tr><td>{g["side"]}</td><td>{g["strand"]}</td><td>{g["start"]}-{end}</td>'
            f'<td>{g["cut"]}</td><td>{g["distance"]}</td>'
            f'<td class="seq">{html.escape(g["protospacer"])}'
            f'<span class="pam">{html.escape(g["pam"])}</span></td>'
            f'<td>{html.escape(g["gc"])}</td><td>{flag}</td></tr>')
    return head + "".join(rows) + "</tbody></table>"


def build_terms(protect_start, protect_end):
    """Return a definition list explaining upstream, downstream and protected."""
    items = [("Upstream", UPSTREAM_TERM), ("Downstream", DOWNSTREAM_TERM)]
    if protect_start is not None:
        label = f"Protected region: {PROTECT_LABEL} ({protect_start}-{protect_end})"
        items.append((label, PROTECT_TERM))
    body = "".join(f"<dt>{html.escape(t)}</dt><dd>{html.escape(d)}</dd>" for t, d in items)
    return f"<dl>{body}</dl>"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Write an HTML map of gRNA candidates around a stop codon."
    )
    parser.add_argument("fasta", help="FASTA file with a single sequence (gene on the + strand)")
    parser.add_argument("tsv", help="candidate TSV from find_grna_candidates.py")
    parser.add_argument("-o", "--output", default="results/guide_map.html",
                        help="output HTML file (default: results/guide_map.html)")
    parser.add_argument("--title", default="gRNA candidates around the stop codon",
                        help="page title")
    parser.add_argument("--window", type=int, default=40,
                        help="max distance from cut to stop codon in nt (default: 40)")
    parser.add_argument("--top", type=int, default=5,
                        help="candidates shown per side (default: 5)")
    parser.add_argument("--protect-start", type=int, default=None,
                        help="start of a region that must not be cut (1-based)")
    parser.add_argument("--protect-end", type=int, default=None,
                        help="end of a region that must not be cut (1-based)")
    return parser.parse_args()


def main():
    args = parse_args()
    if (args.protect_start is None) != (args.protect_end is None):
        raise SystemExit("Give both --protect-start and --protect-end, or neither.")

    record = SeqIO.read(args.fasta, "fasta")
    seq = str(record.seq).upper()
    orf = longest_orf(seq)
    if orf is None:
        raise SystemExit("No complete ORF found on the forward strand.")

    orf_start, orf_end = orf[0] + 1, orf[1]
    stop_start = orf_end - 2
    protein_len = (orf[1] - orf[0]) // 3 - 1

    guides = load_guides(args.tsv, stop_start, args.window,
                         args.protect_start, args.protect_end)
    upstream = [g for g in guides if g["side"] == "upstream"][: args.top]
    downstream = [g for g in guides if g["side"] == "downstream"][: args.top]
    shown = upstream + downstream

    subtitle = (f"{record.id} | {len(seq)} bp | ORF {orf_start}-{orf_end} ({protein_len} aa), "
                f"stop codon {seq[stop_start - 1:stop_start + 2]} at {stop_start}-{stop_start + 2}")

    notes = [
        "Positions are 1-based coordinates in the input FASTA (forward strand).",
        "SpCas9 cuts 3 bp from the PAM; the red tick marks the cut site.",
        "Candidates are a first-pass list: no off-target check yet. Check every shortlisted "
        "guide against the genome, including paralogous histone genes.",
        "Sequence the locus from the cell line actually used before ordering guides.",
    ]
    if args.protect_start is not None:
        notes.insert(2, f"The protected region {args.protect_start}-{args.protect_end} was "
                        "supplied by the user and is not verified by this script.")

    protect_legend = ""
    if args.protect_start is not None:
        protect_legend = (f'<span><i style="background:var(--warn);opacity:.5"></i>'
                          f'protected region ({PROTECT_LABEL})</span>')

    page = PAGE.substitute(
        title=html.escape(args.title),
        subtitle=html.escape(subtitle),
        map_svg=build_map(len(seq), orf_start, stop_start, protein_len,
                          (upstream, downstream), args.protect_start, args.protect_end),
        zoom=build_zoom(seq, orf_start, stop_start, shown, args.protect_start, args.protect_end),
        table=build_table(shown),
        terms=build_terms(args.protect_start, args.protect_end),
        protect_legend=protect_legend,
        notes="".join(f"<li>{html.escape(n)}</li>" for n in notes),
    )

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(page, encoding="utf-8")

    print(f"ORF {orf_start}-{orf_end} ({protein_len} aa), stop codon at {stop_start}-{stop_start + 2}")
    print(f"Candidates within {args.window} nt: {len(upstream)} upstream, {len(downstream)} downstream shown")
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
