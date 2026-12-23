# SECB3103 Course App — Lab 1, Lab 2 and Assignment 1

SEAH ZHANG JIAN · A24CS0297 · seed protein **RAD51** (last digit of the matric number is 7)

A Streamlit app for the SECB3103 labs and assignments. Assignment 1 answers one question: **in
RAD51's protein interaction network, are the proteins with more interaction partners also the
more conserved ones?** The app is one file, `app.py`, with four tabs, so every earlier tab keeps
working when a new one is added.

## How to run it

```bash
python -m venv .venv
.venv\Scripts\activate        # Windows
pip install -r requirements.txt
streamlit run app.py
```

Everything Assignment 1 needs is already saved in `data/`, so that analysis runs **offline**. The
Lab 1 tab queries NCBI through Biopython, and the Sequence matching tab downloads a genome from
NCBI with `requests`.

## What each tab shows

| Tab | Content |
|---|---|
| Lab 1 | protein retrieval (NCBI) + length, molecular weight, isoelectric point, amino-acid composition |
| Lab 2 | Needleman–Wunsch / Smith–Waterman alignment with the scoring matrix and backtrace path |
| Assignment 1 | PPI data, the five centralities, alignment + conservation, and the answer with Spearman ρ |
| Sequence matching | genome from NCBI, reads matched with naive and Boyer–Moore, and a report |

## Assignment 1 code, in order

| Function | Task | What it does |
|---|---|---|
| `retrieve_ppi_string()` | 1.1 | STRING partners of RAD51, species 9606, combined score ≥ 0.7, highest first |
| `fetch_family()` | 1.3 | reviewed UniProt sequences of one gene in the 8 species (one entry per species) |
| `select_partners()` | 1.2 | keeps the first 20 partners with ≥ 3 species and human ≤ 1000 aa → 21 proteins |
| `retrieve_network()` | 1.4 | all interactions among the 21 proteins at the same cut-off |
| `align_pair()` | 2.1 | my own Needleman–Wunsch global aligner (match +2, mismatch −1, gap −2) |
| `build_msa()` | 2.1 | UPGMA guide tree + progressive profile–profile alignment (sum-of-pairs) |
| `sp_score()` | 2.2 | sum-of-pairs score; lecture check returns 14 |
| `column_entropy()` | 2.3 | Shannon entropy of a column, gaps ignored; lecture check returns 1.5 |
| `conservation_score()` | 2.4 | mean of log2(20) − entropy over columns with at most 50% gaps |
| `generate_network()` | 3.1 | NetworkX graph from the interaction table |
| `get_centralities()` | 3.2 | degree, betweenness, closeness, eigenvector, PageRank |

All alignment and conservation code is my own; Biopython is used only to fetch a sequence in Lab 1,
and NetworkX for the graph as the brief allows.

## Lab · Sequence matching

The page has three sub-tabs: **1 · Genome**, **2 · Matching** and **3 · Report**. The functions are
in `matching.py`:

| Function | What it does |
|---|---|
| `fetch_genome(accession)` | NCBI `efetch` (`db=nuccore`, `rettype=fasta`): description + sequence |
| `revcomp(seq)` | reverse the sequence, then A↔T and C↔G with `str.maketrans` |
| `read_fastq(handle)` | yield `(name, seq, qual)` per record, checking the two lengths |
| `naive(p, t)` | offsets of `p` in `t`, comparing left to right at every alignment |
| `boyer_moore(p, t)` | offsets of `p` in `t`, comparing right to left with the bad character rule |
| `match_read(p, genome, find)` | the read first, then its reverse complement: strand and offsets |
| `match_reads(reads, genome, find)` | one row per read plus the time taken |

Checks from the lab sheet, all reproduced: `revcomp("CTGTCGA") = TCGACAG`; `GCGTA` in
`GTCTAAGCTAGGCGTA` → offset 11; `GAATTC` in lambda → 21225, 26103, 31746, 39167, 44971;
lambda first 100 reads → 43 forward, 45 reverse complement, 12 no match. On the same 100 reads
naive took 2.01 s and Boyer–Moore 1.25 s, with identical offsets. Matching the reads to phiX174
gives no hit at all, because the reads come from lambda.

## Data

`data/` holds the STRING and UniProt replies exactly as received. `data/manifest.json` records the
URL and the date each file was saved, so the numbers in the report come from one fixed snapshot.
The reads are not stored; they are uploaded in the Matching tab.

## Result of Assignment 1

21 proteins, 104 interactions, one connected component. Conservation correlates weakly and
negatively with all five centralities (Spearman ρ between −0.26 and −0.19, no p < 0.05, n = 21):
**no detectable relationship** — not evidence of the opposite.

## AI use

Declared in Appendix C of the submission, with the conversation attached.
