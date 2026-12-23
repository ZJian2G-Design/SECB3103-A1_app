# SECB3103 · Course App
# Seah Zhang Jian · A24CS0297
#
# Tab 1 = Lab 1 (protein retrieval and analysis)
# Tab 2 = Lab 2 (pairwise alignment)
# Tab 3 = Assignment 1 (are well-connected proteins well conserved?)
#
# Run with:  streamlit run app.py

import json
import math
import pathlib
import time
from collections import Counter
from datetime import datetime
from io import StringIO

import networkx as nx
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import plotly.express as px
import requests
import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.stats import spearmanr

import matching as mt

Entrez.email = "seahzhangjian@graduate.utm.my"

STRING = "https://string-db.org/api/json/"
UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
DATA = pathlib.Path("data")
MANIFEST = DATA / "manifest.json"

SPECIES = {
    "human": 9606, "mouse": 10090, "rat": 10116, "bovine": 9913,
    "chicken": 9031, "frog": 8355, "zebrafish": 7955, "fruit fly": 7227,
}
TAXID = {v: k for k, v in SPECIES.items()}

SEED = "RAD51"          # last digit of A24CS0297 is 7
SCORE_CUTOFF = 0.7
MAX_PARTNERS = 20
MIN_SPECIES = 3
MAX_LENGTH = 1000

MATCH, MISMATCH, GAP = 2, -1, -2
MAX_ENTROPY = math.log2(20)


# ===========================================================================
# LAB 1
# ===========================================================================
def retrieve_data(id):
    handle = Entrez.efetch(db='protein', id=id, rettype='fasta', retmode='text')
    raw = handle.read()
    handle.close()

    # 'fasta-pearson' tolerates a leading comment line (NCBI sends an error line
    # when the accession is wrong), and next() takes the first record only.
    record = next(SeqIO.parse(StringIO(raw), 'fasta-pearson'), None)
    if record is None:
        raise ValueError(f"NCBI returned no protein for '{id}'. Use an NCBI accession "
                         "(NP_000549.1) or a UniProt ID (P69905).")
    return record


def get_basic_analysis(sequence):
    length = len(sequence)
    seq_analysis = ProteinAnalysis(str(sequence))
    aa_comp = seq_analysis.count_amino_acids()
    mol_weight = seq_analysis.molecular_weight()
    ip = seq_analysis.isoelectric_point()
    return length, aa_comp, mol_weight, ip


# ===========================================================================
# LAB 2
# ===========================================================================
def nw_fill(a, b, match=2, mismatch=-1, gap=-2):
    n, m = len(a), len(b)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        F[i][0] = i * gap
    for j in range(1, m + 1):
        F[0][j] = j * gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if a[i - 1] == b[j - 1] else mismatch
            F[i][j] = max(F[i - 1][j - 1] + s, F[i - 1][j] + gap, F[i][j - 1] + gap)
    return F


def nw_traceback(a, b, F, match=2, mismatch=-1, gap=-2):
    i, j = len(a), len(b)
    ra, rb = [], []
    path = [(i, j)]
    while i > 0 or j > 0:
        diag = i > 0 and j > 0
        same = diag and a[i - 1] == b[j - 1]
        s = match if same else mismatch
        if diag and F[i][j] == F[i - 1][j - 1] + s:
            ra.append(a[i - 1]); rb.append(b[j - 1]); i, j = i - 1, j - 1
        elif i > 0 and F[i][j] == F[i - 1][j] + gap:
            ra.append(a[i - 1]); rb.append("-"); i -= 1
        else:
            ra.append("-"); rb.append(b[j - 1]); j -= 1
        path.append((i, j))
    return "".join(ra[::-1]), "".join(rb[::-1]), path


def sw_fill(a, b, match=2, mismatch=-1, gap=-2):
    n, m = len(a), len(b)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if a[i - 1] == b[j - 1] else mismatch
            F[i][j] = max(0, F[i - 1][j - 1] + s, F[i - 1][j] + gap, F[i][j - 1] + gap)
    return F


def sw_traceback(a, b, F, match=2, mismatch=-1, gap=-2):
    n, m = len(a), len(b)
    max_score, max_i, max_j = 0, 0, 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if F[i][j] > max_score:
                max_score, max_i, max_j = F[i][j], i, j
    i, j = max_i, max_j
    ra, rb = [], []
    path = [(i, j)] if max_score > 0 else []
    while i > 0 and j > 0 and F[i][j] > 0:
        same = a[i - 1] == b[j - 1]
        s = match if same else mismatch
        if F[i][j] == F[i - 1][j - 1] + s:
            ra.append(a[i - 1]); rb.append(b[j - 1]); i, j = i - 1, j - 1
        elif F[i][j] == F[i - 1][j] + gap:
            ra.append(a[i - 1]); rb.append("-"); i -= 1
        else:
            ra.append("-"); rb.append(b[j - 1]); j -= 1
        if F[i][j] > 0:
            path.append((i, j))
    return "".join(ra[::-1]), "".join(rb[::-1]), max_score, path


def highlight_matrix(a, b, F, path):
    row_labels = ["-"] + list(a)
    col_labels = ["-"] + list(b)
    df = pd.DataFrame(F)
    styles = pd.DataFrame("", index=df.index, columns=df.columns)
    for (i, j) in path:
        styles.iloc[i, j] = "background-color: #FFF59D; color: black; font-weight: bold;"
    df.index = row_labels
    df.columns = col_labels
    styles.index = row_labels
    styles.columns = col_labels
    return df.style.apply(lambda _: styles, axis=None)


# ===========================================================================
# ASSIGNMENT 1 · TASK 1 - get the data (cached on disk + manifest)
# ===========================================================================
def save_cache(name, payload, url, note=""):
    """Write a reply to data/ and record where it came from and when."""
    DATA.mkdir(exist_ok=True)
    path = DATA / name
    if isinstance(payload, pd.DataFrame):
        payload.to_json(path, orient="records", indent=1)
    else:
        path.write_text(json.dumps(payload, indent=1), encoding="utf-8")

    manifest = json.loads(MANIFEST.read_text(encoding="utf-8")) if MANIFEST.exists() else {}
    manifest[name] = {"url": url, "saved": datetime.now().isoformat(timespec="seconds"), "note": note}
    MANIFEST.write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    return path


def cached(name):
    path = DATA / name
    return path if path.exists() else None


@st.cache_data(show_spinner=False)
def load_table(name):
    """A cached reply that is a table (partners, network)."""
    path = cached(name)
    return pd.read_json(path) if path else None


@st.cache_data(show_spinner=False)
def load_json_file(name):
    """A cached reply that is nested JSON (families, alignments, manifest)."""
    path = cached(name)
    return json.loads(path.read_text(encoding="utf-8")) if path else None


def retrieve_ppi_string(target_protein):
    """Task 1.1 - partners of target_protein in human STRING, score >= 0.7,
    highest score first."""
    params = {
        "identifiers": target_protein,
        "species": 9606,
        "required_score": int(SCORE_CUTOFF * 1000),
        "limit": 200,                      # default would only give 10
        "caller_identity": "secb3103_seah",
    }
    r = requests.get(STRING + "interaction_partners", params=params, timeout=120)
    r.raise_for_status()
    rows = r.json()
    save_cache(f"partners_{target_protein}.json", pd.DataFrame(rows), r.url,
               f"interaction_partners of {target_protein}")

    df = pd.DataFrame(rows)
    df["score"] = df["score"].astype(float)
    # highest score first; ties keep the order STRING returned
    df = df.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)
    df["rank"] = df.index + 1
    df["partner"] = [b if a == target_protein else a
                     for a, b in zip(df["preferredName_A"], df["preferredName_B"])]
    return df


def fetch_family(gene):
    """Task 1.3 - reviewed UniProt sequences of one gene in the 8 species."""
    org = " OR ".join(f"organism_id:{t}" for t in SPECIES.values())
    params = {
        "query": f"(gene:{gene}) AND ({org}) AND (reviewed:true)",
        "format": "json", "size": 200,
        "fields": "accession,gene_names,organism_id,organism_name,length,sequence",
    }
    r = requests.get(UNIPROT, params=params, timeout=120)
    r.raise_for_status()

    rows = []
    for e in r.json().get("results", []):
        names = []
        for g in e.get("genes", []):
            if "geneName" in g:
                names.append(g["geneName"]["value"])
            names += [s["value"] for s in g.get("synonyms", [])]
        # gene: is a prefix search (RAD51 also finds RAD51B), so confirm the name
        if not any(n.lower() == gene.lower() for n in names):
            continue
        if e["organism"]["taxonId"] not in TAXID:
            continue
        rows.append({
            "gene": gene,
            "species": TAXID[e["organism"]["taxonId"]],
            "accession": e["primaryAccession"],
            "entry": e.get("uniProtkbId", ""),
            "length": e["sequence"]["length"],
            "sequence": e["sequence"]["value"],
        })

    best = {}
    for row in rows:      # one entry per species, prefer the exact gene name
        sp = row["species"]
        if sp not in best or row["entry"].lower().split("_")[0] == gene.lower():
            best[sp] = row
    family = sorted(best.values(), key=lambda r: list(SPECIES).index(r["species"]))
    save_cache(f"uniprot_{gene}.json", family, r.url, f"reviewed {gene} in 8 species")
    return family


def select_partners(partners, n=MAX_PARTNERS):
    """Task 1.2 - first n partners that pass both rules."""
    kept, skipped = [], []
    for _, row in partners.iterrows():
        gene = row["partner"]
        family = fetch_family(gene)
        species = {f["species"] for f in family}
        human = next((f for f in family if f["species"] == "human"), None)

        if len(species) < MIN_SPECIES:
            skipped.append({"gene": gene, "reason": f"only {len(species)} species"})
            continue
        if human is None or human["length"] > MAX_LENGTH:
            skipped.append({"gene": gene, "reason": f"human {human['length']} aa" if human else "no human entry"})
            continue

        kept.append({"gene": gene, "rank": int(row["rank"]), "score": float(row["score"]),
                     "species": sorted(species, key=lambda s: list(SPECIES).index(s))})
        if len(kept) == n:
            break
    return kept, skipped


def retrieve_network(genes):
    """Task 1.4 - all interactions among the 21 proteins, same cut-off."""
    params = {
        "identifiers": "%0d".join(genes),
        "species": 9606,
        "required_score": int(SCORE_CUTOFF * 1000),
        "caller_identity": "secb3103_seah",
    }
    r = requests.get(STRING + "network", params=params, timeout=120)
    r.raise_for_status()
    rows = r.json()
    save_cache(f"network_{SEED}.json", rows, r.url, f"network among {len(genes)} proteins")
    df = pd.DataFrame(rows)
    df["score"] = df["score"].astype(float)
    return df.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)


# ===========================================================================
# ASSIGNMENT 1 · TASK 2 - align and measure conservation (own code)
# ===========================================================================
def align_pair(s1, s2):
    """Needleman-Wunsch, global, linear gap penalty."""
    n, m = len(s1), len(s2)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        F[i][0] = i * GAP
    for j in range(1, m + 1):
        F[0][j] = j * GAP
    for i in range(1, n + 1):
        ai = s1[i - 1]
        for j in range(1, m + 1):
            s = MATCH if ai == s2[j - 1] else MISMATCH
            F[i][j] = max(F[i - 1][j - 1] + s, F[i - 1][j] + GAP, F[i][j - 1] + GAP)

    i, j = n, m
    out1, out2 = [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and F[i][j] == F[i - 1][j - 1] + (MATCH if s1[i - 1] == s2[j - 1] else MISMATCH):
            out1.append(s1[i - 1]); out2.append(s2[j - 1]); i, j = i - 1, j - 1
        elif i > 0 and F[i][j] == F[i - 1][j] + GAP:
            out1.append(s1[i - 1]); out2.append("-"); i -= 1
        else:
            out1.append("-"); out2.append(s2[j - 1]); j -= 1
    return "".join(reversed(out1)), "".join(reversed(out2))


def identity(a1, a2):
    same = total = 0
    for x, y in zip(a1, a2):
        if x != "-" and y != "-":
            total += 1
            same += x == y
    return same / total if total else 0.0


def column_score(ca, cb):
    """Sum-of-pairs score of putting column ca on column cb.

    With match +2 / mismatch -1 the score of one residue pair is 3*[a==b] - 1,
    so a whole column pair can be scored from the residue counts.
    """
    matches = 0
    for aa, n in ca["counts"].items():
        matches += n * cb["counts"].get(aa, 0)
    return (3 * matches
            - ca["res"] * cb["res"]
            - 2 * (ca["res"] * cb["gap"] + cb["res"] * ca["gap"]))


def columns_of(profile):
    n = len(profile)
    cols = []
    for j in range(len(profile[0])):
        counts = Counter(row[j] for row in profile)
        gap = counts.pop("-", 0)
        cols.append({"counts": dict(counts), "gap": gap, "res": n - gap, "size": n})
    return cols


def align_profiles(A, B):
    """Align two already-aligned groups, column by column (profile-profile)."""
    ca, cb = columns_of(A), columns_of(B)
    n, m = len(ca), len(cb)

    pair = [[column_score(ca[i], cb[j]) for j in range(m)] for i in range(n)]
    gapA = [c["res"] * GAP for c in ca]
    gapB = [c["res"] * GAP for c in cb]

    prev = [0] * (m + 1)
    for j in range(1, m + 1):
        prev[j] = prev[j - 1] + gapB[j - 1]
    trace = [bytearray(m + 1) for _ in range(n + 1)]
    for j in range(1, m + 1):
        trace[0][j] = 2
    for i in range(1, n + 1):
        cur = [0] * (m + 1)
        cur[0] = prev[0] + gapA[i - 1]
        trace[i][0] = 1
        for j in range(1, m + 1):
            diag = prev[j - 1] + pair[i - 1][j - 1]
            up = prev[j] + gapA[i - 1]
            left = cur[j - 1] + gapB[j - 1]
            if diag >= up and diag >= left:
                cur[j] = diag
            elif up >= left:
                cur[j] = up; trace[i][j] = 1
            else:
                cur[j] = left; trace[i][j] = 2
        prev = cur

    i, j = n, m
    order = []
    while i > 0 or j > 0:
        t = trace[i][j]
        if i > 0 and j > 0 and t == 0:
            order.append((i - 1, j - 1)); i -= 1; j -= 1
        elif i > 0 and (j == 0 or t == 1):
            order.append((i - 1, None)); i -= 1
        else:
            order.append((None, j - 1)); j -= 1
    order.reverse()

    outA, outB = [], []
    for ia, ib in order:
        for row in A:
            outA.append(row[ia] if ia is not None else "-")
        for row in B:
            outB.append(row[ib] if ib is not None else "-")
    wa, wb = len(A), len(B)
    resA = ["".join(outA[k * wa + r] for k in range(len(order))) for r in range(wa)]
    resB = ["".join(outB[k * wb + r] for k in range(len(order))) for r in range(wb)]
    return resA + resB


def build_msa(sequences):
    """Task 2.1 - UPGMA guide tree + progressive profile alignment."""
    seqs = [s.strip().upper() for s in sequences if s]
    if len(seqs) < 2:
        return seqs[:]

    # all pairwise distances from my own pairwise aligner
    dist = {}
    for i in range(len(seqs)):
        for j in range(i + 1, len(seqs)):
            a1, a2 = align_pair(seqs[i], seqs[j])
            dist[(i, j)] = 1.0 - identity(a1, a2)

    clusters = [{"members": [i], "profile": [seqs[i]], "size": 1} for i in range(len(seqs))]
    d = dict(dist)
    next_id = len(seqs)

    while len(clusters) > 1:
        best, best_pair = None, None
        for a in range(len(clusters)):
            for b in range(a + 1, len(clusters)):
                key = (min(clusters[a]["members"][0], clusters[b]["members"][0]),
                       max(clusters[a]["members"][0], clusters[b]["members"][0]))
                if best is None or d[key] < best:
                    best, best_pair = d[key], (key, a, b)
        (ka, kb), a, b = best_pair

        merged = {"members": clusters[a]["members"] + clusters[b]["members"],
                  "profile": align_profiles(clusters[a]["profile"], clusters[b]["profile"]),
                  "size": clusters[a]["size"] + clusters[b]["size"]}
        na, nb = clusters[a]["size"], clusters[b]["size"]
        for c in range(len(clusters)):
            if c in (a, b):
                continue
            kc = clusters[c]["members"][0]
            dac = d[(min(ka, kc), max(ka, kc))]
            dbc = d[(min(kb, kc), max(kb, kc))]
            d[(min(next_id, kc), max(next_id, kc))] = (na * dac + nb * dbc) / (na + nb)
        next_id += 1
        clusters = [c for k, c in enumerate(clusters) if k not in (a, b)] + [merged]

    final = clusters[0]
    # keep the rows in the order the sequences came in
    return [row for _, row in sorted(zip(final["members"], final["profile"]))]


def pair_score(r1, r2):
    s = 0
    for x, y in zip(r1, r2):
        if x == "-" and y == "-":
            continue
        if x == "-" or y == "-":
            s += GAP
        else:
            s += MATCH if x == y else MISMATCH
    return s


def sp_score(alignment):
    """Task 2.2 - sum of pairs score. Lecture check: GA-TT/GACTT/GA-TA = 14."""
    total = 0
    for i in range(len(alignment)):
        for j in range(i + 1, len(alignment)):
            total += pair_score(alignment[i], alignment[j])
    return total


def column_entropy(column):
    """Task 2.3 - entropy in bits, gaps ignored. Lecture check: K,K,V,E = 1.5."""
    residues = [c for c in column if c != "-"]
    if not residues:
        return 0.0
    n = len(residues)
    h = 0.0
    for _, count in Counter(residues).items():
        p = count / n
        h -= p * math.log2(p)
    return h


def column_conservation(alignment):
    """log2(20) - entropy per column, None when more than 50% gaps."""
    out = []
    for j in range(len(alignment[0])):
        col = [row[j] for row in alignment]
        gaps = sum(c == "-" for c in col) / len(col)
        out.append(None if gaps > 0.5 else MAX_ENTROPY - column_entropy(col))
    return out


def gap_fraction(alignment):
    n = len(alignment)
    return [sum(row[j] == "-" for row in alignment) / n for j in range(len(alignment[0]))]


def conservation_score(alignment):
    """Task 2.4 - mean of log2(20) - entropy over columns with at most 50% gaps."""
    values = [v for v in column_conservation(alignment) if v is not None]
    return sum(values) / len(values) if values else 0.0


# ===========================================================================
# ASSIGNMENT 1 · TASK 3 - the network
# ===========================================================================
def generate_network(dataframe):
    """Task 3.1 - NetworkX graph from the interaction table."""
    G = nx.Graph()
    for _, row in dataframe.iterrows():
        a, b = row["preferredName_A"], row["preferredName_B"]
        s = float(row["score"])
        if G.has_edge(a, b):
            G[a][b]["score"] = max(G[a][b]["score"], s)
            G[a][b]["weight"] = G[a][b]["score"]
        else:
            G.add_edge(a, b, score=s, weight=s)
    return G


def get_centralities(network_graph):
    """Task 3.2 - the five measures from Appendix B."""
    G = network_graph
    try:
        eigen = nx.eigenvector_centrality(G, max_iter=5000, tol=1e-8)
    except nx.PowerIterationFailedConvergence:
        eigen = nx.eigenvector_centrality_numpy(G)

    df = pd.DataFrame({
        "degree": pd.Series(dict(G.degree())),
        "betweenness": pd.Series(nx.betweenness_centrality(G, normalized=True)),
        "closeness": pd.Series(nx.closeness_centrality(G)),
        "eigenvector": pd.Series(eigen),
        "pagerank": pd.Series(nx.pagerank(G, weight="weight")),
    })
    df.index.name = "protein"
    return df.sort_values("degree", ascending=False)


# ===========================================================================
# The app
# ===========================================================================
st.set_page_config(page_title="SECB3103 · Seah Zhang Jian", page_icon="🧬", layout="wide")
st.title("SECB3103 · Seah Zhang Jian")
st.caption("A24CS0297 · Lab 1 · Lab 2 · Assignment 1 · Sequence matching")

tab1, tab2, tab3, tab4 = st.tabs(["Lab 1: Protein Retrieval & Analysis",
                                  "Lab 2: Pairwise Sequence Alignment",
                                  "Assignment 1: Conservation vs Centrality",
                                  "Sequence matching"])

# ---------------------------------------------------------------------- LAB 1
with tab1:
    st.subheader("Retrieve & Analyse Protein Sequence")
    protein_id = st.text_input('Enter Uniprot ID')
    retrieve = st.button('Retrieve')

    if retrieve:
        if protein_id.strip() != "":
            try:
                record = retrieve_data(protein_id.strip())
            except Exception as err:
                st.error(f"Could not retrieve '{protein_id}': {err}")
                st.stop()

            st.write('Protein information retrieved successfully!')
            st.write(f"Sequence: {record.seq}")
            st.write(f"Description: {record.description}")
            st.write(f"Name: {record.name}")

            length, aa_comp, mol_weight, ip = get_basic_analysis(record.seq)
            st.write(f"Sequence Length: {length}")
            st.write(f"Molecular Weight: {mol_weight}")
            st.write(f"Isoelectric Point: {ip}")
            st.write(aa_comp)
        else:
            st.warning('Please enter Uniprot ID')

# ---------------------------------------------------------------------- LAB 2
with tab2:
    st.subheader("Pairwise Sequence Alignment")

    seq_a = st.text_input('Enter Sequence A', 'WHAT').upper().strip()
    seq_b = st.text_input('Enter Sequence B', 'WHEAT').upper().strip()

    align_type = st.radio('Select Alignment Type', ['Global (Needleman-Wunsch)', 'Local (Smith-Waterman)'])

    col1, col2, col3 = st.columns(3)
    with col1:
        match_score = st.number_input('Match Score', value=2)
    with col2:
        mismatch_score = st.number_input('Mismatch Score', value=-1)
    with col3:
        gap_score = st.number_input('Gap Score', value=-2)

    align_btn = st.button('Align')

    if align_btn:
        if seq_a != "" and seq_b != "":
            if align_type == 'Global (Needleman-Wunsch)':
                F = nw_fill(seq_a, seq_b, match_score, mismatch_score, gap_score)
                aligned_a, aligned_b, path = nw_traceback(seq_a, seq_b, F, match_score, mismatch_score, gap_score)
                score = F[-1][-1]
            else:
                F = sw_fill(seq_a, seq_b, match_score, mismatch_score, gap_score)
                aligned_a, aligned_b, score, path = sw_traceback(seq_a, seq_b, F, match_score, mismatch_score, gap_score)

            st.write(f"**Alignment Score:** {score}")
            st.write("**Aligned Sequences:**")
            st.code(f"{aligned_a}\n{aligned_b}")

            st.write("**Scoring Matrix & Highlighted Backtrace Path:**")
            st.dataframe(highlight_matrix(seq_a, seq_b, F, path))
        else:
            st.warning('Please enter both Sequence A and Sequence B')

# --------------------------------------------------------------- ASSIGNMENT 1
with tab3:
    st.header("Are well-connected proteins also the more conserved ones?")
    st.caption(f"Seed protein {SEED} (last digit of A24CS0297 is 7) · STRING + UniProtKB, "
               f"combined score ≥ {SCORE_CUTOFF}")

    manifest = load_json_file("manifest.json") or {}
    have_pipeline = cached(f"conservation_{SEED}.json") is not None

    if manifest:
        st.caption("Data downloaded: " + ", ".join(
            f"{k} ({v['saved'][:10]})" for k, v in manifest.items() if not k.startswith("uniprot_")))

    if not have_pipeline:
        st.info("The cached results are not on disk yet. Press the button once: it downloads from "
                "STRING and UniProt (needs internet, about a minute) and saves everything to `data/`.")
        if st.button("Retrieve the data and compute everything"):
            progress = st.progress(0.0, text="downloading partners of RAD51 ...")
            partners = retrieve_ppi_string(SEED)
            progress.progress(0.1, text=f"{len(partners)} partners, checking them one by one ...")

            kept, skipped = [], []
            for i, (_, row) in enumerate(partners.iterrows()):
                if len(kept) == MAX_PARTNERS:
                    break
                gene = row["partner"]
                progress.progress(0.1 + 0.3 * i / len(partners), text=f"UniProt: {gene}")
                family = fetch_family(gene)
                species = {f["species"] for f in family}
                human = next((f for f in family if f["species"] == "human"), None)
                if len(species) < MIN_SPECIES:
                    skipped.append({"gene": gene, "reason": f"only {len(species)} species"})
                elif human is None or human["length"] > MAX_LENGTH:
                    skipped.append({"gene": gene, "reason": f"human {human['length']} aa" if human else "no human"})
                else:
                    kept.append({"gene": gene, "rank": int(row["rank"]), "score": float(row["score"]),
                                 "species": sorted(species, key=lambda s: list(SPECIES).index(s))})
                time.sleep(0.2)

            genes = [SEED] + [k["gene"] for k in kept]
            progress.progress(0.45, text="STRING network among the 21 proteins ...")
            network = retrieve_network(genes)
            save_cache(f"proteins_{SEED}.json",
                       {"seed": SEED, "selected": kept, "skipped": skipped},
                       "selection by the Task 1.2 rule", f"{len(genes)} proteins")

            progress.progress(0.55, text="aligning 21 families ...")
            results = {}
            for i, gene in enumerate(genes):
                family = load_json_file(f"uniprot_{gene}.json")
                msa = build_msa([f["sequence"] for f in family])
                results[gene] = {
                    "gene": gene,
                    "rows": [{"species": f["species"], "accession": f["accession"],
                              "length": f["length"], "aligned": a} for f, a in zip(family, msa)],
                    "columns": len(msa[0]),
                    "sp_score": sp_score(msa),
                    "conservation": conservation_score(msa),
                    "per_column": column_conservation(msa),
                    "gap_fraction": gap_fraction(msa),
                }
                progress.progress(0.55 + 0.4 * (i + 1) / len(genes), text=f"aligned {gene}")
            save_cache(f"conservation_{SEED}.json", results, "computed from the UniProt families")

            progress.progress(1.0, text="done")
            st.success("Everything is saved in data/. Reload the page.")
            st.stop()

    if have_pipeline:
        proteins = load_json_file(f"proteins_{SEED}.json")
        interactions = load_table(f"network_{SEED}.json")
        families = load_json_file(f"conservation_{SEED}.json")
        network = generate_network(interactions)
        centralities = get_centralities(network)
        centralities["conservation"] = [families[g]["conservation"] if g in families else None
                                        for g in centralities.index]

        sub1, sub2, sub3, sub4 = st.tabs(
            ["1 · PPI data", "2 · Centrality", "3 · Conservation", "4 · Answer"])

        # ---------------------------------------------------------- 1 · data
        with sub1:
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("Proteins (nodes)", network.number_of_nodes())
            c2.metric("Interactions (edges)", network.number_of_edges())
            c3.metric("Components", nx.number_connected_components(network))
            c4.metric("Mean partners", f"{2 * network.number_of_edges() / network.number_of_nodes():.1f}")

            st.write(f"Starting from the partners of {SEED} ranked by STRING score, a partner was kept "
                     f"only if it has a reviewed UniProt entry with the same gene name in at least "
                     f"{MIN_SPECIES} of the 8 species and a human sequence of at most {MAX_LENGTH} "
                     f"residues. Partners that failed were skipped, not reordered, until "
                     f"{MAX_PARTNERS} were kept - so the 21 proteins are fixed by the rule.")

            pos = nx.spring_layout(network, seed=11, k=2.4, iterations=600, scale=2.0)
            ex, ey = [], []
            for a, b in network.edges():
                ex += [pos[a][0], pos[b][0], None]
                ey += [pos[a][1], pos[b][1], None]
            degree = dict(network.degree())
            cons = centralities["conservation"].to_dict()

            fig = go.Figure()
            fig.add_trace(go.Scatter(x=ex, y=ey, mode="lines", hoverinfo="skip",
                                     line=dict(width=0.8, color="rgba(140,140,140,0.30)"),
                                     showlegend=False))
            fig.add_trace(go.Scatter(
                x=[pos[n][0] for n in network.nodes()], y=[pos[n][1] for n in network.nodes()],
                mode="markers+text", text=list(network.nodes()), textposition="bottom center",
                textfont=dict(size=11),
                marker=dict(size=[14 + 4.2 * degree[n] for n in network.nodes()],
                            color=[cons.get(n, 0) for n in network.nodes()],
                            colorscale="Viridis", showscale=True,
                            colorbar=dict(title="conservation<br>(bits)", thickness=14, len=0.75),
                            line=dict(width=1.2, color="white")),
                customdata=[[degree[n], cons.get(n, 0)] for n in network.nodes()],
                hovertemplate="<b>%{text}</b><br>%{customdata[0]} partners<br>"
                              "conservation %{customdata[1]:.2f} bits<extra></extra>",
                showlegend=False))
            fig.update_layout(height=640, margin=dict(l=0, r=0, t=6, b=0),
                              xaxis=dict(visible=False), yaxis=dict(visible=False),
                              plot_bgcolor="rgba(0,0,0,0)")
            st.plotly_chart(fig, width="stretch")
            st.caption("Node size = number of partners · colour = conservation of its sequence family.")

            st.subheader("Interaction table")
            show = interactions[["preferredName_A", "preferredName_B", "score",
                                 "escore", "dscore", "tscore"]].copy()
            show.columns = ["protein A", "protein B", "combined", "experiments", "databases", "text mining"]
            st.dataframe(show.round(3), width="stretch", height=300, hide_index=True)
            st.caption(f"{len(interactions)} interactions at combined score ≥ {SCORE_CUTOFF}.")

            with st.expander("Which partners were skipped, and why"):
                st.dataframe(pd.DataFrame(proteins["skipped"]), width="stretch", hide_index=True)

        # ----------------------------------------------------- 2 · centrality
        with sub2:
            st.subheader("The five centrality measures")
            st.write("All five are computed with NetworkX on the undirected network. Degree counts "
                     "partners; betweenness counts how often a protein lies on the shortest path "
                     "between two others (so it finds connectors, not just hubs); closeness is how few "
                     "steps it needs to reach everyone; eigenvector and PageRank give importance to "
                     "proteins whose neighbours are themselves important.")

            view = centralities[["degree", "betweenness", "closeness", "eigenvector", "pagerank"]]
            st.dataframe(view.style.format("{:.4f}").background_gradient(cmap="Blues"),
                         width="stretch")

            choice = st.selectbox("Rank the proteins by",
                                  ["degree", "betweenness", "closeness", "eigenvector", "pagerank"])
            ranked = centralities[choice].sort_values(ascending=False)
            bar = px.bar(x=ranked.values, y=ranked.index, orientation="h", height=460,
                         labels={"x": choice, "y": ""}, color=ranked.values,
                         color_continuous_scale="Blues")
            bar.update_layout(coloraxis_showscale=False, yaxis=dict(autorange="reversed"),
                              margin=dict(l=0, r=0, t=10, b=0))
            st.plotly_chart(bar, width="stretch")

            top = ranked.index[0]
            st.write(f"**{top}** is first on every measure (degree {int(centralities.loc[top, 'degree'])}), "
                     f"so it is both the biggest hub and the main connector. "
                     f"{', '.join(centralities['degree'].nsmallest(3).index)} sit at the edge, which is "
                     f"why their betweenness is close to zero: nothing has to travel through them.")

        # ---------------------------------------------------- 3 · conservation
        with sub3:
            st.subheader("Alignment and conservation of one family")
            gene = st.selectbox("Protein family", sorted(families),
                                index=sorted(families).index(SEED))
            fam = families[gene]
            per = [np.nan if v is None else v for v in fam["per_column"]]

            c1, c2, c3, c4 = st.columns(4)
            c1.metric("Sequences", len(fam["rows"]))
            c2.metric("Alignment columns", fam["columns"])
            c3.metric("Sum-of-pairs score", f"{fam['sp_score']:,}")
            c4.metric("Conservation", f"{fam['conservation']:.2f} bits")

            st.write("Each row is one reviewed UniProt sequence. The alignment comes from my own "
                     "UPGMA + progressive aligner (match +2, mismatch -1, gap -2). Column colour is "
                     "conservation, log2(20) - entropy, with gaps ignored.")

            ncol = len(per)
            win = st.slider("Columns shown at once", min(20, ncol), ncol, min(60, ncol), step=10)
            start = st.slider("First column", 1, max(1, ncol - win + 1), 1, step=10)
            sl = slice(start - 1, min(start - 1 + win, ncol))

            z = np.array([[np.nan if r["aligned"][j] == "-" else per[j] for j in range(sl.start, sl.stop)]
                          for r in fam["rows"]], dtype=float)
            txt = [list(r["aligned"][sl]) for r in fam["rows"]]
            hm = go.Figure(go.Heatmap(
                z=z, text=txt if win <= 80 else None,
                texttemplate="%{text}" if win <= 80 else None,
                textfont=dict(size=12),
                colorscale="Viridis", zmin=0, zmax=MAX_ENTROPY,
                y=[r["species"] for r in fam["rows"]],
                x=[int(i) for i in range(sl.start + 1, sl.stop + 1)],
                colorbar=dict(title="bits"),
                hovertemplate="%{y}<br>column %{x}<br>%{text}<extra></extra>"))
            hm.update_layout(height=70 + 30 * len(fam["rows"]), margin=dict(l=0, r=0, t=10, b=0),
                             xaxis_title="alignment column")
            st.plotly_chart(hm, width="stretch")
            st.caption(f"Columns {sl.start + 1}-{sl.stop} of {ncol}. 0 bits = every residue equally "
                       f"often, {MAX_ENTROPY:.2f} = one residue only. Gaps are blank.")

            line = go.Figure()
            line.add_trace(go.Scatter(y=per, mode="lines", name="conservation (bits)"))
            line.add_trace(go.Scatter(y=fam["gap_fraction"], mode="lines", name="gap fraction",
                                      yaxis="y2", line=dict(dash="dot", color="firebrick")))
            line.update_layout(height=260, margin=dict(l=0, r=0, t=10, b=0),
                               yaxis=dict(title="bits", range=[0, MAX_ENTROPY]),
                               yaxis2=dict(title="gap fraction", overlaying="y", side="right",
                                           range=[0, 1], showgrid=False),
                               xaxis_title="alignment column", legend=dict(orientation="h", y=1.15))
            st.plotly_chart(line, width="stretch")

            with st.expander("Show the alignment as text"):
                st.code("\n".join(f"{r['species'][:11]:>11} {r['aligned']}" for r in fam["rows"]))

            with st.expander("Check the two lecture exercises"):
                st.write("sp_score of GA-TT / GACTT / GA-TA =",
                         sp_score(["GA-TT", "GACTT", "GA-TA"]), "(expected 14)")
                st.write("entropy of K, K, V, E =",
                         round(column_entropy(["K", "K", "V", "E"]), 3), "(expected 1.5)")

        # --------------------------------------------------------- 4 · answer
        with sub4:
            st.subheader("Conservation against centrality")
            measure = st.selectbox("Centrality on the x-axis",
                                   ["degree", "betweenness", "closeness", "eigenvector", "pagerank"])
            data = centralities.dropna(subset=["conservation"])

            x = data[measure].values.astype(float)
            y = data["conservation"].values.astype(float)
            slope, intercept = np.polyfit(x, y, 1)
            xs = np.linspace(x.min(), x.max(), 50)

            fig = px.scatter(data, x=measure, y="conservation", text=data.index,
                             labels={"conservation": "conservation (bits)"}, height=470)
            fig.update_traces(textposition="top center", textfont=dict(size=9),
                              marker=dict(size=11, line=dict(width=1, color="white")))
            fig.add_trace(go.Scatter(x=xs, y=slope * xs + intercept, mode="lines",
                                     name=f"fit (slope {slope:+.2f})",
                                     line=dict(dash="dash", color="firebrick")))
            fig.update_layout(margin=dict(l=0, r=0, t=10, b=0), legend=dict(orientation="h", y=1.12))
            st.plotly_chart(fig, width="stretch")

            rows = []
            for m in ["degree", "betweenness", "closeness", "eigenvector", "pagerank"]:
                rho, p = spearmanr(data[m], data["conservation"])
                rows.append({"measure": m, "spearman rho": rho, "p-value": p})
            res = pd.DataFrame(rows)
            st.dataframe(res.style.format({"spearman rho": "{:+.3f}", "p-value": "{:.3f}"}),
                         width="stretch", hide_index=True)
            st.caption(f"n = {len(data)} proteins. Spearman works on ranks, so it only needs a "
                       "monotonic relationship.")

            lo, hi = res["spearman rho"].min(), res["spearman rho"].max()
            p_max = res["p-value"].max()
            most = ", ".join(centralities["conservation"].nlargest(2).index)
            text = (
                f"**Answer: no.** In this network, proteins with more partners are not the better "
                f"conserved ones. All five centralities correlate weakly and negatively with family "
                f"conservation (Spearman rho between {lo:+.2f} and {hi:+.2f}, n = {len(data)}, "
                f"{'no p below 0.05' if p_max >= 0.05 else f'smallest p = {p_max:.3f}'}), so the "
                f"scatter shows no upward trend. {SEED} is the extreme hub with "
                f"{int(centralities.loc[SEED, 'degree'])} partners yet sits mid-table on conservation "
                f"({centralities.loc[SEED, 'conservation']:.2f} bits), while the most conserved families "
                f"({most}) are low-degree partners. Two reasons this may not hold in general. First, "
                f"conservation is estimated from only "
                f"{min(len(f['rows']) for f in families.values())}-"
                f"{max(len(f['rows']) for f in families.values())} orthologues with very different "
                f"divergence times, so part of the spread is sampling rather than biology. Second, a "
                f"STRING edge is a functional link from text mining, databases and co-expression, not "
                f"proof of physical binding, and sequence conservation measures constraint, not "
                f"functional importance: a hub can be a flexible scaffold whose interaction surface "
                f"stays conserved while its sequence drifts."
            )
            st.markdown("### Interpretation")
            st.markdown(text)
            st.caption(f"{len(text.replace('*', '').split())} words (limit 200)")

# ---------------------------------------------------------- SEQUENCE MATCHING
@st.cache_data(show_spinner=False)
def genome_of(accession):
    """Download one genome from NCBI and keep it while the accession is the same."""
    return mt.fetch_genome(accession)


@st.cache_data(show_spinner=False)
def load_reads(data):
    """Parse an uploaded FASTQ once."""
    return list(mt.read_fastq(StringIO(data.decode())))


@st.cache_data(show_spinner=False)
def run_match(data, genome, method, n):
    """Match the first n reads, as they are and as their reverse complement."""
    reads = list(mt.read_fastq(StringIO(data.decode())))[:n]
    find = dict(naive=mt.naive, boyer_moore=mt.boyer_moore)[method]
    return mt.match_reads(reads, genome, find)


def counts_of(rows):
    """How many reads matched on each strand."""
    c = Counter(r["strand"] for r in rows)
    return {"forward": c["forward"], "reverse": c["reverse"], "none": c["none"],
            "matched": len(rows) - c["none"]}


with tab4:
    st.header("Lab: Sequence matching")

    gen_tab, mat_tab, rep_tab = st.tabs(["1 · Genome", "2 · Matching", "3 · Report"])

    # ---------------------------------------------------------------- genome
    with gen_tab:
        choice = st.selectbox("Genome", list(mt.SAMPLES), key="sm_sample")
        custom = st.text_input("... or another NCBI accession", key="sm_custom")
        accession = custom.strip() or mt.SAMPLES[choice]

        if st.button("Fetch genome", key="sm_fetch") or st.session_state.get("sm_acc") != accession:
            try:
                desc, seq = genome_of(accession)
                st.session_state["sm_acc"] = accession
                st.session_state["sm_desc"] = desc
                st.session_state["sm_seq"] = seq
            except Exception as err:
                st.error("Could not fetch " + accession + ". " + str(err))

        if st.session_state.get("sm_acc") == accession and "sm_seq" in st.session_state:
            seq = st.session_state["sm_seq"]
            st.write("**" + st.session_state["sm_desc"] + "**")
            c1, c2, c3 = st.columns(3)
            c1.metric("Accession", accession)
            c2.metric("Length (bases)", f"{len(seq):,}")
            c3.metric("GC content", f"{mt.gc_percent(seq):.1f} %")

    # -------------------------------------------------------------- matching
    results = {}
    n_reads = 0
    reads = []
    with mat_tab:
        if "sm_seq" not in st.session_state:
            st.info("Fetch a genome in tab 1 first.")
        else:
            genome = st.session_state["sm_seq"]
            up = st.file_uploader("Reads file (FASTQ)", type=["fastq", "fq"], key="sm_reads")

            if up is None:
                st.info("Upload lambda_sim_reads.fastq to begin.")
            else:
                data = up.getvalue()
                reads = load_reads(data)
                n_reads = st.number_input("How many reads to match", 1, len(reads),
                                          min(100, len(reads)), key="sm_n")
                algo = st.radio("Algorithm", ["Naive", "Boyer–Moore", "Both"], key="sm_algo")
                labels = {"Naive": "naive", "Boyer–Moore": "boyer_moore"}
                chosen = ["Naive", "Boyer–Moore"] if algo == "Both" else [algo]

                for label in chosen:
                    results[label] = run_match(data, genome, labels[label], int(n_reads))

                cols = st.columns(len(chosen))
                for col, label in zip(cols, chosen):
                    rows, secs = results[label]
                    c = counts_of(rows)
                    with col:
                        st.subheader(label + f" — {secs:.2f} s")
                        st.write(f"{c['matched']} of {len(rows)} reads match: "
                                 f"{c['forward']} forward, {c['reverse']} reverse, "
                                 f"{c['none']} no match")
                        table = pd.DataFrame([
                            {"read": r["name"], "strand": r["strand"],
                             "times": len(r["offsets"]),
                             "offsets": ", ".join(map(str, r["offsets"]))}
                            for r in rows])
                        st.dataframe(table, height=330, hide_index=True, width="stretch")

                # one read drawn under the part of the genome it matches
                rows = results[chosen[0]][0]
                pick = st.selectbox("Draw one read under the genome", [r["name"] for r in rows],
                                    key="sm_pick")
                seq_of = {name: seq for name, seq, _ in reads[:int(n_reads)]}
                row = next(r for r in rows if r["name"] == pick)

                if row["offsets"]:
                    pattern = seq_of[pick] if row["strand"] == "forward" else mt.revcomp(seq_of[pick])
                    off = row["offsets"][0]
                    flank = 12
                    lo = max(0, off - flank)
                    hi = min(len(genome), off + len(pattern) + flank)
                    pad = " " * (off - lo)
                    st.write(f"**{pick}** on the {row['strand']} strand at offset **{off}**, "
                             f"{len(row['offsets'])} match(es)")
                    st.code("genome  " + genome[lo:hi] + "\n"
                            "        " + pad + "|" * len(pattern) + "\n"
                            "read    " + pad + pattern)
                else:
                    st.write(f"**{pick}** does not match the genome on either strand.")

    # ---------------------------------------------------------------- report
    with rep_tab:
        if not results:
            st.info("Upload the reads and choose an algorithm in tab 2 first.")
        else:
            seq = st.session_state["sm_seq"]
            st.write(f"**Genome:** {st.session_state['sm_desc']} "
                     f"({st.session_state['sm_acc']}, {len(seq):,} bases, "
                     f"GC {mt.gc_percent(seq):.1f} %)")
            st.write(f"**Reads matched:** {n_reads} · **Algorithm(s):** {', '.join(results)}")

            for label, (rows, secs) in results.items():
                c = counts_of(rows)
                total = len(rows)
                st.subheader(f"{label} — {secs:.2f} s")
                k1, k2, k3, k4 = st.columns(4)
                k1.metric("Match", f"{c['matched']} ({100 * c['matched'] / total:.1f} %)")
                k2.metric("No match", f"{c['none']} ({100 * c['none'] / total:.1f} %)")
                k3.metric("Forward strand", f"{c['forward']} ({100 * c['forward'] / total:.1f} %)")
                k4.metric("Reverse only", f"{c['reverse']} ({100 * c['reverse'] / total:.1f} %)")

            label = list(results)[0]
            rows = results[label][0]
            table = pd.DataFrame([
                {"read": r["name"], "strand": r["strand"],
                 "offsets": ";".join(map(str, r["offsets"]))} for r in rows])
            st.dataframe(table, height=300, hide_index=True, width="stretch")
            st.download_button("Download this table as CSV",
                               table.to_csv(index=False).encode("utf-8"),
                               file_name="sequence_matching.csv", mime="text/csv")
