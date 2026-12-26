# H2BC36 C-terminal knock-in: gRNA design for chicken PGCs

Design of SpCas9 guide RNAs that flank the stop codon of the chicken histone
gene H2BC36 (NCBI Gene ID 417956), to replace the stop codon with a GFP
reporter fused in frame to H2B. Target cells: White Leghorn primordial germ
cells (PGCs).

## Target

| | White Leghorn (used for design) | Broiler (reference only) |
|---|---|---|
| Assembly | bGalGal1.pat.whiteleghornlayer.GRCg7w | bGalGal1.mat.broiler.GRCg7b |
| Region | NC_052573.1:48440121-48440923 | NC_052532.1:48143312-48144115 |
| Length | 803 bp | 804 bp |

The two sequences differ (7 mismatches and 1 gap in a global alignment).
Guides are designed on the White Leghorn sequence only.

Gene model on the White Leghorn sequence (single exon, forward strand):
5' UTR 1-40, CDS 41-421 (126 aa), stop codon TAG 419-421.
A sequence matching the histone 3' stem-loop (`GGCTCTTTTCAGAGCC` followed by
`ACCCA`) lies at 452-472. It was identified from the sequence pattern and is
not confirmed in the NCBI annotation.

## Reproduce

```bash
conda env create -f environment.yml
conda activate grna

curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_052573.1&rettype=fasta&retmode=text&seq_start=48440121&seq_stop=48440923" > data/sequence_leghorn.fasta
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_052532.1&rettype=fasta&retmode=text&seq_start=48143312&seq_stop=48144115" > data/sequence.fasta

python scripts/find_grna_candidates.py data/sequence_leghorn.fasta -o results/grna_candidates_leghorn.tsv
python scripts/verify_coordinates.py data/sequence_leghorn.fasta results/grna_candidates_leghorn.tsv
python scripts/find_orf.py data/sequence_leghorn.fasta
python scripts/make_html_report.py data/sequence_leghorn.fasta results/grna_candidates_leghorn.tsv \
    -o results/h2bc36_leghorn_guides.html --protect-start 452 --protect-end 472 \
    --title "H2BC36 gRNA map (White Leghorn)"
```

## Scripts

| Script | Purpose |
|---|---|
| `find_grna_candidates.py` | Find NGG PAM sites on both strands, filter protospacer GC (40-70%), write TSV |
| `verify_coordinates.py` | Re-cut every candidate from the FASTA and check it against the TSV |
| `find_orf.py` | Locate the longest ORF and the stop codon |
| `select_flanking_guides.py` | List candidates by cut-site distance to the stop codon |
| `compare_sequences.py` | Global alignment of two single-sequence FASTA files |
| `make_html_report.py` | Self-contained HTML map of guides around the stop codon |

## Results so far

- 84 candidates on both strands, 59 after the GC filter; all 59 pass coordinate verification.
- Cut sites between 5 and 31 nt from the stop codon were listed on each side
  (see `results/h2bc36_leghorn_guides.html`).
- Only one downstream candidate (region 428-450, cut after 433) avoids the
  stem-loop region. Upstream candidates 408-430 and 399-421 are close to the stop codon.

## Status and limitations

- Guide selection is not final: **no off-target check yet**. Histone genes have
  paralogs, so every shortlisted guide must be checked against the chicken genome.
- The White Leghorn reference is one individual; the target locus must be
  sequenced from the PGC line before ordering guides.
- The donor (homology arms, GFP, mutated PAMs) is not designed yet.
- The script assumes a single-sequence FASTA and a gene on the forward strand.
