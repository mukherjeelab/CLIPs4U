#!/usr/bin/env python
"""Simulated small-RNA PAR-CLIP reads with ground truth for the reference / aligner experiment (Phase 4).

    simulate_smallrna.py --ext-dir resources/GRCh38_gencode_50/ext_all_none \
        --contigs-dir resources/GRCh38_gencode_50/extra_contigs_all \
        --gtf resources/GRCh38_gencode_50/annotation.gtf --n-per-class 20000 --out reads.fa

Read classes (sense strand, end-to-end fragments, lengths as the collapsed La/SSB reads, 15-40 nt):

* ``mature_trna`` - fragments of the mature tRNA contigs incl. the 3' CCA (5' fragments, 3' fragments
  ending in CCA, internal fragments; nuclear and mitochondrial tRNAs);
* ``pre_trna`` - precursor fragments at a genomic tRNA gene that reach >= 3 nt into the 5' leader or
  the 3' trailer (trailer up to the first T4 Pol III terminator, incl. the Us) or into the intron;
* ``rrna`` - fragments of the 45S contig (``rrna_mature``: 18S / 5.8S / 28S; ``rrna_spacer``: rest);
* ``ncrna`` - fragments of the other contig RNAs (5S, snRNAs, 7SL, 7SK, Y RNAs, vault RNAs, RPPH1, RMRP);
* ``mrna`` - background: one-exon fragments of protein-coding / lncRNA genes.

Per read, balanced: 0-2 T>C conversions (read orientation, not at modification sites), 0-1 other
random mismatches, 0-1 modification-like mismatches (tRNA classes only) at a known mismatch-inducing site
(m1A, m1G, m2,2G, m3C, I, m1I, acp3U, m3U, m1acp3Y; I -> G, others -> a random other base, so a modified
U can read as C, a false conversion). Names carry the truth (``|``-separated, contig names contain ``_``):

    s<i>|<class>|L<len>|m<other>|c<conv>|x<mod>|<source>|<start0>|<strand>

``source`` is a contig (``ext_...``, strand +) or a genomic sequence of the extended reference.
"""

import argparse
import collections
import gzip
import itertools
import random
import re

LENGTHS = {15: 31, 16: 45, 17: 62, 18: 80, 19: 99, 20: 111, 21: 117, 22: 120, 23: 120, 24: 120, 25: 113,
           26: 107, 27: 100, 28: 94, 29: 83, 30: 80, 31: 78, 32: 72, 33: 66, 34: 62, 35: 57, 36: 49, 37: 41,
           38: 33, 39: 25, 40: 16}
RT_MODS = {"m1A", "m1G", "m2,2G", "m3C", "I", "m1I", "acp3U", "m3U", "m1acp3Y"}
CLASSES = ("mature_trna", "pre_trna", "rrna", "ncrna", "mrna")
MOD_CLASSES = ("mature_trna", "pre_trna")
COMP = str.maketrans("ACGTN", "TGCAN")
MIN_FLANK = 3  # nt of leader / trailer / intron a precursor read must contain
LEADER = 15
TRAILER_MAX = 30


def rc(s):
    return s.translate(COMP)[::-1]


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh]


def mod_sites(path):
    """{(seq, strand): {pos0: (type, ref_base)}} for mismatch-inducing modifications."""
    out = collections.defaultdict(dict)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            kind = f[3].split(":")[1]
            if kind in RT_MODS:
                out[(f[0], f[5])][int(f[1])] = kind
    return out


def exons(gtf):
    out = set()
    opener = gzip.open if gtf.endswith(".gz") else open
    with opener(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "exon":
                continue
            m = re.search(r'gene_type "([^"]+)"', f[8])
            if m and m.group(1) in ("protein_coding", "lncRNA") and int(f[4]) - int(f[3]) >= 50:
                out.add((f[0], int(f[3]) - 1, int(f[4]), f[6]))
    return sorted(out)


def precursors(copies_bed, fa):
    """Pre-tRNA transcripts of genomic tRNA genes: (chrom, strand, start0, end, body_start, body_end)
    in genomic coordinates; the RNA spans leader + body (+ intron) + trailer."""
    genes = collections.defaultdict(list)
    with open(copies_bed) as fh:
        for line in fh:
            chrom, s, e, contig, part, strand, member = line.rstrip("\n").split("\t")[:7]
            if contig.startswith("ext_tRNA-") and part in ("body", "intron"):
                genes[(chrom, strand, member)].append((int(s), int(e)))
    out = []
    for (chrom, strand, _member), parts in genes.items():
        bs, be = min(p[0] for p in parts), max(p[1] for p in parts)
        has_intron = len(parts) > 1
        clen = fa.get_reference_length(chrom)
        if strand == "+":
            ts, flank = be, fa.fetch(chrom, be, min(clen, be + 50)).upper()
        else:
            ts, flank = bs, rc(fa.fetch(chrom, max(0, bs - 50), bs).upper())
        m = re.search("TTTT", flank)
        tlen = min(TRAILER_MAX, m.end()) if m else LEADER
        if strand == "+":
            start, end = max(0, bs - LEADER), min(clen, be + tlen)
        else:
            start, end = max(0, bs - tlen), min(clen, be + LEADER)
        out.append((chrom, strand, start, end, bs, be, has_intron, parts))
    return out


def mutate(rnd, seq, nconv, nother, nmod, mods):
    """seq in read orientation; mods: {read_pos: type}. Returns the mutated read or None."""
    seq = list(seq)
    used = set()
    if nmod:
        cand = [i for i in mods if 0 <= i < len(seq)]
        if not cand:
            return None
        i = rnd.choice(cand)
        ref = seq[i]
        seq[i] = "G" if mods[i] in ("I", "m1I") and ref == "A" else rnd.choice([b for b in "ACGT" if b != ref])
        used.add(i)
    tpos = [i for i, b in enumerate(seq) if b == "T" and i not in used and i not in mods]
    if len(tpos) < nconv:
        return None
    for i in rnd.sample(tpos, nconv):
        seq[i] = "C"
        used.add(i)
    for i in rnd.sample([i for i in range(len(seq)) if i not in used], nother):
        seq[i] = rnd.choice([b for b in "ACGT" if b != seq[i] and not (seq[i] == "T" and b == "C")])
    return "".join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ext-dir", required=True, help="unmasked extended reference (genome.fa incl. contigs)")
    ap.add_argument("--contigs-dir", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--n-per-class", type=int, default=20000)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    import pysam

    rnd = random.Random(args.seed)
    fa = pysam.FastaFile(f"{args.ext_dir}/genome.fa")
    manifest = read_tsv(f"{args.contigs_dir}/contigs.tsv")
    mods = mod_sites(f"{args.contigs_dir}/modification_sites.bed")
    contig_seq = {r["contig"]: fa.fetch(r["contig"]).upper() for r in manifest}
    by_class = collections.defaultdict(list)
    for r in manifest:
        by_class[{"trna": "mature_trna", "mt_trna": "mature_trna", "rrna45s": "rrna", "ncrna": "ncrna"}[r["class"]]] \
            .append(r["contig"])
    rrna_mature = []
    for r in manifest:
        if r["class"] == "rrna45s":
            for feat in r["features"].split(";"):
                rng, label = feat.split(":", 1)
                if re.search(r"\b(18S|5\.8S|28S)\b", label):
                    a, b = map(int, rng.split("-"))
                    rrna_mature.append((a - 1, b))
    pre = precursors(f"{args.contigs_dir}/genomic_copies.bed", fa)
    ex = exons(args.gtf)
    ex_cum = list(itertools.accumulate(e[2] - e[1] for e in ex))
    lens, lw = zip(*LENGTHS.items())

    def window(lo, hi, L, sites):
        """Start of an L-nt window inside [lo, hi), covering a random site of ``sites`` when given."""
        if hi - lo < L:
            return None
        if sites is None:
            return rnd.randrange(lo, hi - L + 1)
        inside = [i for i in sites if lo <= i < hi]
        if not inside:
            return None
        i = rnd.choice(inside)
        a, b = max(lo, i - L + 1), min(i, hi - L)
        return rnd.randrange(a, b + 1) if a <= b else None

    def contig_read(contig, L, kind, need_mod):
        s = contig_seq[contig]
        if len(s) < L:
            return None
        sites = list(mods.get((contig, "+"), {})) if need_mod else None
        if kind == "5p":
            p = 0
        elif kind == "3p":
            p = len(s) - L
        else:
            p = window(0, len(s), L, sites)
            if p is None:
                return None
        m = {i - p: t for i, t in mods.get((contig, "+"), {}).items() if p <= i < p + L}
        return contig, p, "+", s[p:p + L], m, None

    def generate(cls, L, need_mod):
        if cls == "mature_trna":
            kind = rnd.choices(("5p", "3p", "int"), (35, 35, 30))[0]
            return contig_read(rnd.choice(by_class[cls]), L, kind, need_mod)
        if cls == "ncrna":
            return contig_read(rnd.choice(by_class[cls]), L, "int", need_mod)
        if cls == "rrna":
            r = contig_read(by_class[cls][0], L, "int", need_mod)
            if r is None:
                return None
            mature = any(a <= r[1] and r[1] + L <= b for a, b in rrna_mature)
            return r[:5] + ("rrna_mature" if mature else "rrna_spacer",)
        if cls == "pre_trna":
            chrom, strand, start, end, bs, be, has_intron, parts = rnd.choice(pre)
            gm = mods.get((chrom, strand), {})
            p = window(start, end, L, list(gm) if need_mod else None)
            if p is None:
                return None
            lead = (bs - p) if strand == "+" else (p + L - be)  # nt of 5' leader in the read
            trail = (p + L - be) if strand == "+" else (bs - p)
            intron = 0
            if has_intron:
                gaps = sorted(parts)
                for (_, e1), (s2, _) in zip(gaps, gaps[1:]):
                    intron = max(intron, min(p + L, s2) - max(p, e1))
            sub = ("pre_trna_leader" if lead >= MIN_FLANK else "pre_trna_trailer" if trail >= MIN_FLANK
                   else "pre_trna_intron" if intron >= MIN_FLANK else None)
            if sub is None:
                return None
            g = fa.fetch(chrom, p, p + L).upper()
            if strand == "+":
                m = {i - p: t for i, t in gm.items() if p <= i < p + L}
                return chrom, p, strand, g, m, sub
            m = {p + L - 1 - i: t for i, t in gm.items() if p <= i < p + L}
            return chrom, p, strand, rc(g), m, sub
        chrom, s, e, strand = rnd.choices(ex, cum_weights=ex_cum)[0]
        if e - s < L:
            return None
        p = rnd.randrange(s, e - L + 1)
        g = fa.fetch(chrom, p, p + L).upper()
        return chrom, p, strand, (g if strand == "+" else rc(g)), {}, None

    n = 0
    with open(args.out, "w") as out:
        for cls in CLASSES:
            k = 0
            while k < args.n_per_class:
                combo = k % 12
                nconv, nother, nmod = combo % 3, (combo // 3) % 2, combo // 6
                if cls not in MOD_CLASSES:
                    nmod = 0  # no mismatch-inducing modification sites known (or too few: 45S has 4)
                L = rnd.choices(lens, lw)[0]
                r = generate(cls, L, bool(nmod))
                if r is None:
                    continue
                src, p, strand, seq, m, sub = r
                if "N" in seq:
                    continue
                read = mutate(rnd, seq, nconv, nother, nmod, m)
                if read is None:
                    continue
                label = sub or cls
                out.write(f">s{n}|{label}|L{L}|m{nother}|c{nconv}|x{nmod}|{src}|{p}|{strand}\n{read}\n")
                n += 1
                k += 1


if __name__ == "__main__":
    main()
