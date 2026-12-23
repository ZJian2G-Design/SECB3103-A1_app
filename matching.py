"""Exact sequence matching: naive, Boyer-Moore, reverse complement and an NCBI genome."""

import time

import requests

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
COMP = str.maketrans("ACGT", "TGCA")
SAMPLES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}


def revcomp(seq):
    """Reverse complement of a DNA sequence."""
    return seq.translate(COMP)[::-1]


def read_fastq(handle):
    """Yield (name, seq, qual) for each record."""
    while True:
        name = handle.readline().rstrip()
        if not name:
            return                      # end of file
        seq = handle.readline().rstrip()
        handle.readline()               # the + line
        qual = handle.readline().rstrip()
        if len(seq) != len(qual):
            raise ValueError(name + ": bad")
        yield name[1:].split()[0], seq.upper(), qual


def naive(p, t):
    """Offsets of p in t, comparing left to right at every alignment."""
    n, m = len(t), len(p)
    hits = []
    for i in range(n - m + 1):
        j = 0
        while j < m and p[j] == t[i + j]:
            j += 1
        if j == m:
            hits.append(i)
    return hits


def boyer_moore(p, t):
    """Offsets of p in t, using the bad character rule."""
    n, m = len(t), len(p)
    hits = []
    i = 0
    while i <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[i + j]:
            j -= 1
        if j < 0:
            hits.append(i)
            shift = 1
        else:
            k = p.rfind(t[i + j], 0, j)     # nearest copy left of j, or -1
            shift = j - k
        i += shift
    return hits


def gc_percent(seq):
    """GC content of a sequence, in percent."""
    gc = seq.count("G") + seq.count("C")
    return 100 * gc / len(seq)


def fetch_genome(accession):
    """Download one nuccore record from NCBI: (description, sequence)."""
    params = {"db": "nuccore", "id": accession, "rettype": "fasta",
              "retmode": "text", "tool": "secb3103", "email": "seahzhangjian@graduate.utm.my"}
    reply = requests.get(EFETCH, params=params, timeout=30)
    lines = [line.strip() for line in reply.text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise ValueError("NCBI has no sequence for " + accession)
    return lines[0][1:], "".join(lines[1:]).upper()


def match_read(p, genome, find):
    """(strand, offsets) for one read: as it is, then its reverse complement."""
    for strand, pattern in (("forward", p), ("reverse", revcomp(p))):
        offsets = find(pattern, genome)
        if offsets:
            return strand, offsets
    return "none", []


def match_reads(reads, genome, find):
    """One dict per read, plus the time the matching took."""
    start = time.perf_counter()
    rows = []
    for name, seq, _ in reads:
        strand, offsets = match_read(seq, genome, find)
        rows.append({"name": name, "strand": strand, "offsets": offsets})
    return rows, time.perf_counter() - start
