# SECB3103 Assignment 1 — Conservation vs connectivity

SEAH ZHANG JIAN · A24CS0297 · seed protein **RAD51** (last digit of the matric number is 7)

A Streamlit app that answers one question: **in RAD51's protein interaction network, are the
proteins with more interaction partners also the more conserved ones?**

The app is one file with three tabs: my Lab 1 and Lab 2 work, plus Assignment 1 as the third tab,
so the earlier tabs keep working.

## How to run it

```bash
python -m venv .venv
.venv\Scripts\activate        # Windows
pip install -r requirements.txt
streamlit run app.py
```

Everything the assignment needs is already saved in `data/`, so the analysis runs **offline**. Only
the Lab 1 tab queries NCBI, through Biopython.

## What each tab shows

| Tab | Content |
|---|---|
| Lab 1 | protein retrieval (NCBI) + length, molecular weight, isoelectric point, amino-acid composition |
| Lab 2 | Needleman–Wunsch / Smith–Waterman alignment with the scoring matrix and backtrace path |
| Assignment 1 | PPI data, the five centralities, alignment + conservation, and the answer with Spearman ρ |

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

## Data

`data/` holds the STRING and UniProt replies exactly as received. `data/manifest.json` records the
URL and the date each file was saved, so the numbers in the report come from one fixed snapshot.

## Result

21 proteins, 104 interactions, one connected component. Conservation correlates weakly and
negatively with all five centralities (Spearman ρ between −0.26 and −0.19, no p < 0.05, n = 21):
**no detectable relationship** — not evidence of the opposite.

## AI use

Declared in Appendix C of the submission, with the conversation attached.
