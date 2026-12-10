"""Masking of probable false-positive conversion sites (Phase 2.5).

A T>C mismatch is not necessarily a 4SU crosslink: the sample may carry a T/C
SNP, or the reference U may be modified (tRNA/rRNA modifications can make the
reverse transcriptase misincorporate). Such positions are collected in a mask:

* SNPs: dbSNP common variants (human; NCBI b151 GRCh38) and/or a user VCF.
  Only variants that look like the conversion on a strand are kept: for T>C,
  REF T / ALT C masks the + strand and REF A / ALT G the - strand;
* RNA modifications: MODOMICS sequences of tRNAs and rRNAs (one-letter codes)
  aligned to the mature small-RNA contigs; tRNA positions are also projected
  onto the genomic tRNA genes the contig represents;
* any user BED of positions (e.g. T>C sites seen in a no-4SU control library).

PARalyzer takes conversions from the alignment's MD tag (Phase 2.2), so masked
conversions are *reverted in the reads* before PARalyzer: the read base is set
back to the reference base and MD/NM are recomputed. Clusters, groups and the
conversion statistics are then computed without them.

Mask BED (0-based, BED6+): chrom, start, end, label, 0, strand[, parent base].
"""

from __future__ import annotations

import gzip
import json

#: reference / read base of a conversion per transcript strand (alignment orientation)
CONVERSION_BASES = {
    "T>C": {"+": ("T", "C"), "-": ("A", "G")},
    "G>A": {"+": ("G", "A"), "-": ("C", "T")},
}
#: RNA parent nucleoside whose modification can mimic the conversion
CONVERSION_PARENT = {"T>C": "U", "G>A": "G"}

DBSNP_COMMON = {
    "GRCh38": "https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF/00-common_all.vcf.gz",
}
MODOMICS_API = "https://genesilico.pl/modomics/api"
MODOMICS_ORGANISM = {"hs": "Homo sapiens", "mm": "Mus musculus"}


def modomics_url(kind: str, organism: str | None = None) -> str:
    if kind == "modifications":
        return f"{MODOMICS_API}/modifications?format=json"
    return (f"{MODOMICS_API}/sequences?RNAtype={kind}&organism="
            f"{MODOMICS_ORGANISM[organism].replace(' ', '%20')}&format=json")


# --------------------------------------------------------------------- SNPs

def vcf_conversion_sites(lines, conversion: str, name_map=None, label: str = "snp"):
    """Yield ``(chrom, start0, strand, label)`` for SNVs that mimic ``conversion``."""
    pairs = CONVERSION_BASES[conversion]
    plus, minus = pairs["+"], pairs["-"]
    for line in lines:
        if line.startswith("#"):
            continue
        f = line.rstrip("\r\n").split("\t", 5)
        if len(f) < 5 or len(f[3]) != 1:
            continue
        chrom = f[0] if name_map is None else name_map.get(f[0])
        if chrom is None:
            continue
        ref = f[3].upper()
        for alt in f[4].upper().split(","):
            if len(alt) != 1:
                continue
            if (ref, alt) == plus:
                yield chrom, int(f[1]) - 1, "+", label
            elif (ref, alt) == minus:
                yield chrom, int(f[1]) - 1, "-", label


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith((".gz", ".bgz")) else open(path)


# ---------------------------------------------------------------- MODOMICS

def _records(data):
    if isinstance(data, (str, bytes)):
        data = json.loads(data)
    return list(data.values()) if isinstance(data, dict) else list(data)


def modification_codes(data) -> dict:
    """MODOMICS ``modifications`` JSON -> {one-letter code: (short_name, parent base)}"""
    codes = {}
    for rec in _records(data):
        code = rec.get("new_abbrev")
        parents = rec.get("reference_moiety") or []
        if code and len(parents) == 1 and parents[0] in "ACGU":
            name = rec.get("short_name") or rec.get("name") or code
            # nucleoside (Y) and nucleotide (pY) entries share a code: keep the shorter name
            if code not in codes or len(name) < len(codes[code][0]):
                codes[code] = (name, parents[0])
    return codes


def decode_modomics(seq: str, codes: dict):
    """-> list of (parent base or None, modification short name or None) per position."""
    out = []
    for ch in seq:
        if ch in "ACGU":
            out.append((ch, None))
        elif ch == "T":
            out.append(("U", None))
        elif ch in codes:
            name, parent = codes[ch]
            out.append((parent, name))
        else:  # unknown / gap / N
            out.append((None, None))
    return out


def _aligner(mode: str):
    from Bio import Align

    al = Align.PairwiseAligner()
    al.mode = mode
    al.match_score, al.mismatch_score = 2, -3
    al.open_gap_score, al.extend_gap_score = -5, -2
    return al


def align_positions(ref: str, query: str, mode: str = "global"):
    """Align ``query`` (RNA letters ok) to ``ref`` (DNA) -> (identity over aligned columns,
    aligned query length, {query index: ref index})."""
    q = query.replace("U", "T")
    aln = _aligner(mode).align(ref, q)[0]
    mapping, same = {}, 0
    for (r0, r1), (q0, q1) in zip(*aln.aligned):
        r0, r1, q0 = int(r0), int(r1), int(q0)
        for k in range(r1 - r0):
            mapping[q0 + k] = r0 + k
            same += ref[r0 + k] == q[q0 + k]
    n = len(mapping)
    return (same / n if n else 0.0), n, mapping


def _isotype(subtype: str) -> str:
    return {"Ini": "iMet", "SeC": "SeC", "Sec": "SeC"}.get(subtype, subtype)


def trna_modification_sites(contigs, records, codes, min_identity: float = 0.75):
    """Modified positions of tRNA contigs.

    ``contigs``: (contig, isotype, anticodon, sequence); ``records``: MODOMICS tRNA records.
    The best-scoring MODOMICS record of the same isotype is aligned to each contig; a match with
    >= 95 % identity and the same anticodon is 'observed', otherwise 'inferred' (homology).
    Yields (contig, pos0, parent, modification, status, modomics source label).
    """
    by_iso: dict = {}
    for i, rec in enumerate(records):
        dec = decode_modomics(rec.get("seq") or "", codes)
        plain = "".join(p or "N" for p, _ in dec)
        anti = "".join(p or "N" for p, _ in decode_modomics(rec.get("anticodon") or "", codes))
        by_iso.setdefault(_isotype(rec.get("subtype") or ""), []).append((i, dec, plain, anti))
    for contig, isotype, anticodon, seq in contigs:
        cands = by_iso.get(isotype) or []
        if isotype == "Met":
            cands = cands + by_iso.get("iMet", [])
        best = None
        for i, dec, plain, anti in cands:
            ident, n, mapping = align_positions(seq, plain)
            score = ident * min(1.0, n / max(len(seq) - 3, 1))
            if best is None or score > best[0]:
                best = (score, ident, i, dec, anti, mapping)
        if best is None or best[1] < min_identity:
            continue
        _, ident, i, dec, anti, mapping = best
        status = "observed" if ident >= 0.95 and anti.replace("U", "T") == anticodon else "inferred"
        for qi, (parent, mod) in enumerate(dec):
            if mod and qi in mapping:
                ri = mapping[qi]
                if seq[ri] == parent.replace("U", "T"):
                    yield contig, ri, parent, mod, status, f"modomics{i}"


def rrna_modification_sites(contig: str, seq: str, records, codes, min_identity: float = 0.8):
    """Modified positions of the 45S contig from MODOMICS rRNA records (18S, 5.8S, 28S).
    Per subunit the record with most modifications that aligns over >= 90 % of its length wins."""
    best: dict = {}
    for i, rec in enumerate(records):
        dec = decode_modomics(rec.get("seq") or "", codes)
        n_mod = sum(1 for _, m in dec if m)
        if not n_mod or len(dec) < 100:
            continue
        plain = "".join(p or "N" for p, _ in dec)
        ident, n, mapping = align_positions(seq, plain, mode="local")
        if ident < min_identity or n < 0.9 * len(plain):
            continue
        sub = rec.get("subtype") or "rRNA"
        key = (sub, len(plain) // 500)  # LSU-S (5.8S) vs LSU-L (28S)
        if key not in best or n_mod > best[key][0]:
            best[key] = (n_mod, i, dec, mapping, ident)
    for _, i, dec, mapping, ident in best.values():
        status = "observed" if ident >= 0.98 else "inferred"
        for qi, (parent, mod) in enumerate(dec):
            if mod and qi in mapping and seq[mapping[qi]] == parent.replace("U", "T"):
                yield contig, mapping[qi], parent, mod, status, f"modomics{i}"


def mature_to_genomic(pos0: int, gene_name: str, blocks, strand: str, mature_len: int):
    """Map a position of a mature tRNA contig to the genome. ``blocks``: the gene's exon intervals
    (0-based half-open, genomic order). Returns the genomic 0-based position or None (CCA / G-1)."""
    offset = 1 if "-His-" in gene_name else 0
    p = pos0 - offset
    body = sum(e - s for s, e in blocks)
    if p < 0 or p >= body or mature_len - 3 - offset != body:
        return None
    ordered = sorted(blocks) if strand == "+" else sorted(blocks, reverse=True)
    for s, e in ordered:
        if p < e - s:
            return s + p if strand == "+" else e - 1 - p
        p -= e - s
    return None


# ---------------------------------------------------------- applying the mask

class Mask:
    """Masked positions per (chrom, strand) with labels (numpy arrays; millions of sites are fine)."""

    def __init__(self):
        self._pos: dict = {}
        self._lab: dict = {}
        self.labels: list = []

    def _code(self, label: str) -> int:
        try:
            return self.labels.index(label)
        except ValueError:
            self.labels.append(label)
            return len(self.labels) - 1

    def add_rows(self, rows):
        """rows: (chrom, start0, end, label, strand '+'/'-'). Earlier labels win for duplicates."""
        import numpy as np

        buf: dict = {}
        for chrom, start, end, label, strand in rows:
            code = self._code(label)
            lst = buf.setdefault((chrom, strand), ([], []))
            for p in range(start, end):
                lst[0].append(p)
                lst[1].append(code)
        for key, (ps, cs) in buf.items():
            ps = np.asarray(ps, dtype=np.int64)
            cs = np.asarray(cs, dtype=np.int32)
            if key in self._pos:
                ps = np.concatenate([self._pos[key], ps])
                cs = np.concatenate([self._lab[key], cs])
            order = np.argsort(ps, kind="stable")
            ps, cs = ps[order], cs[order]
            keep = np.ones(len(ps), dtype=bool)
            keep[1:] = ps[1:] != ps[:-1]
            self._pos[key], self._lab[key] = ps[keep], cs[keep]
        return self

    @classmethod
    def from_rows(cls, rows):
        return cls().add_rows(rows)

    def add_bed(self, path: str, parent: str | None = None):
        """BED (plain/gz); rows without strand mask both strands. ``parent``: keep only rows whose
        7th column (parent base of a modification) equals it."""
        def rows():
            with open_text(path) as handle:
                for line in handle:
                    if line.startswith(("#", "track", "browser")) or not line.strip():
                        continue
                    f = line.rstrip("\n").split("\t")
                    if parent is not None and len(f) > 6 and f[6] != parent:
                        continue
                    strand = f[5] if len(f) > 5 and f[5] in ("+", "-") else "."
                    label = f[3] if len(f) > 3 and f[3] else "bed"
                    for st in ("+", "-") if strand == "." else (strand,):
                        yield f[0], int(f[1]), int(f[2]), label, st
        return self.add_rows(rows())

    @classmethod
    def from_bed(cls, path: str, parent: str | None = None):
        return cls().add_bed(path, parent)

    def hits(self, chrom: str, strand: str, start: int, end: int):
        """Masked positions in [start, end) -> list of (pos, label)."""
        import numpy as np

        ps = self._pos.get((chrom, strand))
        if ps is None:
            return []
        i, j = np.searchsorted(ps, [start, end])
        lab = self._lab[(chrom, strand)]
        return [(int(ps[k]), self.labels[lab[k]]) for k in range(i, j)]

    def __len__(self):
        return int(sum(len(v) for v in self._pos.values()))


class Regions:
    """Stranded intervals with overlap queries (tRNA / rRNA regions for ``discard_small_rna``)."""

    def __init__(self, intervals):
        import numpy as np

        by_key: dict = {}
        for chrom, start, end, strand in intervals:
            by_key.setdefault((chrom, strand), []).append((start, end))
        self._idx = {}
        for key, lst in by_key.items():
            merged = []
            for s, e in sorted(lst):
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            arr = np.asarray(merged, dtype=np.int64)
            self._idx[key] = (arr[:, 0], arr[:, 1])

    @classmethod
    def from_bed(cls, path: str):
        def rows():
            with open_text(path) as handle:
                for line in handle:
                    if line.startswith(("#", "track")) or not line.strip():
                        continue
                    f = line.rstrip("\n").split("\t")
                    strand = f[5] if len(f) > 5 and f[5] in ("+", "-") else "."
                    for st in ("+", "-") if strand == "." else (strand,):
                        yield f[0], int(f[1]), int(f[2]), st
        return cls(rows())

    def overlaps(self, chrom: str, strand: str, start: int, end: int) -> bool:
        import numpy as np

        idx = self._idx.get((chrom, strand))
        if idx is None:
            return False
        starts, ends = idx
        i = int(np.searchsorted(starts, end)) - 1  # last (merged) interval starting before ``end``
        return i >= 0 and ends[i] > start

    def __len__(self):
        return sum(len(v[0]) for v in self._idx.values())


def md_from_pairs(ref_bases, read_bases) -> str:
    """MD string from aligned (ref base or None for insertion, read base or None for deletion)."""
    md, run, in_del = [], 0, False
    for r, q in zip(ref_bases, read_bases):
        if r is None:  # insertion: not in MD
            continue
        if q is None:  # deletion
            if not in_del:
                md.append(str(run))
                md.append("^")
                run, in_del = 0, True
            md.append(r)
            continue
        if in_del:
            in_del = False
        if r.upper() == q.upper():
            run += 1
        else:
            md.append(str(run))
            md.append(r.upper())
            run = 0
    md.append(str(run))
    # a mismatch right after a deletion gets the 0 separator from the loop: 3^AC0T2
    return "".join(md)


def revert_conversions(read, mask: Mask, conversion: str):
    """Revert masked conversions in a pysam AlignedSegment (needs an MD tag).
    Returns the labels of the reverted positions (empty list if the read is unchanged)."""
    if read.is_unmapped or not read.has_tag("MD"):
        return []
    strand = "-" if read.is_reverse else "+"
    ref_base, read_base = CONVERSION_BASES[conversion][strand]
    hits = mask.hits(read.reference_name, strand, read.reference_start, read.reference_end)
    if not hits:
        return []
    pairs = read.get_aligned_pairs(with_seq=True)  # (qpos, rpos, ref base; lower case = mismatch)
    hit_pos = dict(hits)
    seq = list(read.query_sequence)
    reverted = []
    for qpos, rpos, rb in pairs:
        if qpos is None or rpos is None or rpos not in hit_pos:
            continue
        if rb.upper() == ref_base and seq[qpos].upper() == read_base:
            seq[qpos] = ref_base
            reverted.append(hit_pos[rpos])
    if not reverted:
        return []
    quals = read.query_qualities
    refs = [rb.upper() if rb is not None else None for _, _, rb in pairs]
    bases = [seq[q] if q is not None else None for q, _, _ in pairs]
    read.query_sequence = "".join(seq)
    read.query_qualities = quals
    read.set_tag("MD", md_from_pairs(refs, bases))
    if read.has_tag("NM"):
        read.set_tag("NM", max(0, read.get_tag("NM") - len(reverted)))
    # XM is left alone: bowtie 1 uses it for the number of alignments, bowtie2 for mismatches
    if read.has_tag("nM"):  # STAR: mismatches
        read.set_tag("nM", max(0, read.get_tag("nM") - len(reverted)))
    return reverted
