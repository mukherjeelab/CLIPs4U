"""PCLIPtools cluster calling (Polash & Hafner, NAR 2026), reimplemented in Python.

Port of ``pcliptools-cluster`` v0.7.3 (github.com/paulahsan/pcliptools @ c0dd53a, CC0). Upstream
pipes ``samtools mpileup`` / ``bedtools`` / awk / R; the statistics here are the same:

1. Per strand, mismatch counts per position as ``samtools mpileup --min-MQ 55 --min-BQ 20 --no-BAQ``
   gives them for primary alignments: ``depth`` (bases passing the base-quality filter, plus
   deletions and reference skips, which mpileup also counts), ``conversion`` (T>C in transcript
   orientation) and ``others`` (every other mismatch to A/C/G/T).
2. Read groups: positions covered by at least ``min_depth`` primary alignments of the strand (all
   mapping qualities, ``bedtools genomecov``: deletions do not cover, spliced gaps do), merged into regions, cut into ``max_width`` windows from
   the region start; windows shorter than ``min_width`` are dropped.
3. Per window over the positions with pileup data: ``total_coverage`` (sum of depth), ``read_depth``
   (median depth), ``count_T2C``, ``count_nonT2C``, ``loc_T2C`` (positions with a conversion). Windows
   without a conversion are dropped.
4. Error rate = genome-wide ``sum(others) / sum(depth) / 11`` (11 non-T>C substitution types), replaced by
   ``sum(count_nonT2C) / sum(total_coverage)`` of the windows if that is smaller. One-sided Poisson test
   ``P(X >= count_T2C | total_coverage * rate)``, p rounded to 3 decimals, Benjamini-Hochberg FDR (also
   rounded). Clusters: FDR <= 0.05.

Deliberate differences to upstream (all bugs that do not change results on ordinary data):

* upstream complements the whole mpileup line with ``tr ATCG, TAGC.`` for the reverse strand, which
  also rewrites chromosome names containing those letters (``chrUn_GL…``, ``ext_tRNA-Ala-AGC…``) so their
  reverse-strand windows lose their statistics; here only bases are complemented;
* ``loc_T2C`` upstream counts runs of non-zero digits in the comma-joined counts (a count of 101 counts
  as two positions); here it is the number of positions with a conversion;
* positions with an ``N`` reference base reuse the previous line's counts in the upstream awk; here they
  have no mismatches (their depth still counts);
* the conversion is configurable (``T>C`` default, e.g. ``G>A`` for 6-thioguanosine);
* "confident" clusters upstream additionally require an Ensembl gene annotation (intergenic and
  multigenic windows are dropped); annotation is left to the CLIPs4U annotation step.

Reads are counted once per alignment, as upstream (which aligns collapsed reads): collapsed copy numbers
(``Read<rank>-<count>``) are only used for the PARalyzer-compatible ``ReadCount`` column.
"""

from __future__ import annotations

import bisect
import math
import re
from dataclasses import dataclass, field

import numpy as np

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_CODE = {b: i for i, b in enumerate("ACGT")}
_M_OPS = (0, 7, 8)  # M, =, X
_DEPTH_ONLY_OPS = (2, 3)  # D, N: counted in mpileup depth, no base
N_NON_CONVERSION_TYPES = 11

METRIC_COLUMNS = ["chr", "start", "end", "group_name", "read_depth", "strand", "total_coverage",
                  "count_T2C", "count_nonT2C", "loc_T2C"]
STAT_COLUMNS = METRIC_COLUMNS + ["pois_prob_T2C", "pois_prob_nonT2C", "pois_test", "FDR"]


@dataclass
class Params:
    min_depth: int = 3
    min_width: int = 11
    max_width: int = 50
    min_mapq: int = 55
    min_baseq: int = 20
    conversion: str = "T>C"
    fdr: float = 0.05

    def conversion_bases(self, strand: str) -> tuple[int, int]:
        """(reference, read) base codes of the conversion in genome orientation for a strand."""
        ref, read = (b.strip().upper() for b in self.conversion.split(">"))
        if strand == "-":
            ref, read = ref.translate(COMPLEMENT), read.translate(COMPLEMENT)
        return ord(ref), ord(read)


@dataclass
class Window:
    chrom: str
    start: int  # 0-based, half-open
    end: int
    strand: str
    total_coverage: int = 0
    read_depth: float = 0.0
    count_t2c: int = 0
    count_non_t2c: int = 0
    loc_t2c: int = 0
    mode_pos: int = 0  # 0-based genome position with most conversions
    mode_score: float = 0.0
    read_count: int = 0  # collapsed copies of the MAPQ-passing reads overlapping the window
    sequence: str = ""
    name: str = ""
    pois_prob_t2c: float = 0.0
    pois_prob_non_t2c: float = 0.0
    p_value: float = 1.0
    fdr: float = 1.0


@dataclass
class ScanResult:
    windows: list = field(default_factory=list)
    total_depth: int = 0
    total_conversion: int = 0
    total_others: int = 0
    untested: list = field(default_factory=list)  # (chrom, start, strand) of windows without conversions

    @property
    def genome_error_rate(self) -> float:
        if not self.total_depth:
            return 0.0
        return self.total_others / self.total_depth / N_NON_CONVERSION_TYPES


_COPIES = re.compile(r"-(\d+)$")


def copies(read_name: str) -> int:
    """Copy number of a collapsed read (``Read<rank>-<count>``); 1 otherwise."""
    m = _COPIES.search(read_name)
    return int(m.group(1)) if m else 1


def runs(mask: np.ndarray):
    """``[(start, end), ...]`` of the True runs of a boolean array."""
    if not mask.any():
        return []
    padded = np.concatenate(([False], mask, [False])).astype(np.int8)
    edges = np.flatnonzero(np.diff(padded))
    return list(zip(edges[0::2].tolist(), edges[1::2].tolist()))


def cut_windows(start: int, end: int, params: Params):
    """``bedtools makewindows -w max_width`` of one region, then the ``min_width`` filter."""
    out = []
    for w in range(start, end, params.max_width):
        e = min(w + params.max_width, end)
        if e - w >= params.min_width:
            out.append((w, e))
    return out


def _process_block(chrom, strand, block_start, block_end, reads, fasta, params, result):
    length = block_end - block_start
    ref = np.frombuffer(fasta.fetch(chrom, block_start, block_end).upper().encode(), dtype=np.uint8)
    if len(ref) < length:  # reads past the sequence end: pad with N
        ref = np.concatenate((ref, np.full(length - len(ref), ord("N"), dtype=np.uint8)))
    cov = np.zeros(length + 1, dtype=np.int64)
    depth = np.zeros(length, dtype=np.int64)
    present = np.zeros(length + 1, dtype=np.int64)  # mpileup prints a line: any MAPQ-passing read
    conv = np.zeros(length, dtype=np.int64)
    others = np.zeros(length, dtype=np.int64)
    conv_ref, conv_read = params.conversion_bases(strand)
    acgt = np.frombuffer(b"ACGT", dtype=np.uint8)
    ref_is_acgt = np.isin(ref, acgt)
    used = []
    for read in reads:
        rs, re_ = read.reference_start - block_start, read.reference_end - block_start
        cov[rs] += 1
        cov[re_] -= 1
        pos = rs
        for op, n in read.cigartuples:  # bedtools genomecov: deletions are not covered, N gaps are
            if op == 2:
                cov[pos] -= 1
                cov[pos + n] += 1
            if op in (0, 2, 3, 7, 8):
                pos += n
        if read.mapping_quality < params.min_mapq or read.query_sequence is None:
            continue
        used.append(read)
        present[rs] += 1
        present[re_] -= 1
        seq = np.frombuffer(read.query_sequence.upper().encode(), dtype=np.uint8)
        quals = read.query_qualities
        quals = np.asarray(quals, dtype=np.int64) if quals is not None else np.full(len(seq), 255)
        qpos, rpos = 0, rs
        for op, n in read.cigartuples:
            if op in _M_OPS:
                q = seq[qpos:qpos + n]
                r = ref[rpos:rpos + n]
                ok = quals[qpos:qpos + n] >= params.min_baseq
                depth[rpos:rpos + n] += ok
                mism = ok & (q != r) & np.isin(q, acgt) & ref_is_acgt[rpos:rpos + n]
                is_conv = mism & (r == conv_ref) & (q == conv_read)
                conv[rpos:rpos + n] += is_conv
                others[rpos:rpos + n] += mism & ~is_conv
                qpos += n
                rpos += n
            elif op in _DEPTH_ONLY_OPS:
                depth[rpos:rpos + n] += 1
                rpos += n
            elif op in (1, 4):  # I, S
                qpos += n
    cov = np.cumsum(cov[:-1])
    present = np.cumsum(present[:-1]) > 0
    result.total_depth += int(depth[present].sum())
    result.total_conversion += int(conv.sum())
    result.total_others += int(others.sum())

    windows = []
    for a, b in runs(cov >= params.min_depth):
        for ws, we in cut_windows(a, b, params):
            sel = present[ws:we]
            c = conv[ws:we]
            t2c = int(c.sum())
            if t2c < 1:  # untested, but numbered like upstream (names count every window)
                result.untested.append((chrom, block_start + ws, strand))
                continue
            d = depth[ws:we][sel]
            mode = int(np.argmax(c))
            w = Window(chrom, block_start + ws, block_start + we, strand,
                       total_coverage=int(d.sum()), read_depth=float(np.median(d)),
                       count_t2c=t2c, count_non_t2c=int(others[ws:we].sum()),
                       loc_t2c=int((c > 0).sum()), mode_pos=block_start + ws + mode,
                       mode_score=float(c[mode] / depth[ws + mode]) if depth[ws + mode] else 0.0)
            seq = ref[ws:we].tobytes().decode()
            w.sequence = seq.translate(COMPLEMENT)[::-1] if strand == "-" else seq
            windows.append(w)
    if windows:
        starts = [w.start for w in windows]
        for read in used:
            lo = bisect.bisect_right(starts, read.reference_start) - 1
            k = copies(read.query_name)
            for i in range(max(lo, 0), len(windows)):
                w = windows[i]
                if w.start >= read.reference_end:
                    break
                if w.end > read.reference_start:
                    w.read_count += k
    result.windows.extend(windows)


def scan(bam, fasta, params: Params, contigs=None) -> ScanResult:
    """Count mismatches and build read-group windows over a coordinate-sorted, indexed BAM.

    ``bam`` / ``fasta`` are open ``pysam.AlignmentFile`` / ``pysam.FastaFile`` objects.
    """
    result = ScanResult()
    for chrom in contigs or bam.references:
        blocks = {"+": [None, None, []], "-": [None, None, []]}  # start, end, reads
        for read in bam.fetch(chrom):
            if read.is_unmapped or read.is_secondary or read.reference_end is None:
                continue
            strand = "-" if read.is_reverse else "+"
            blk = blocks[strand]
            if blk[2] and read.reference_start > blk[1]:  # gap: earlier reads cannot reach further
                _process_block(chrom, strand, blk[0], blk[1], blk[2], fasta, params, result)
                blk[2] = []
            if not blk[2]:
                blk[0], blk[1] = read.reference_start, read.reference_end
            blk[1] = max(blk[1], read.reference_end)
            blk[2].append(read)
        for strand, blk in blocks.items():
            if blk[2]:
                _process_block(chrom, strand, blk[0], blk[1], blk[2], fasta, params, result)
    return result


# ----------------------------------------------------------------------------- statistics
def poisson_upper(x: int, lam: float) -> float:
    """``P(X >= x)`` for ``X ~ Poisson(lam)`` (R ``poisson.test(..., alternative="greater")``)."""
    if x <= 0:
        return 1.0
    if lam <= 0:
        return 0.0
    return _gammp(float(x), lam)


def _gammp(a: float, x: float) -> float:
    """Regularised lower incomplete gamma P(a, x) (series / continued fraction)."""
    gln = math.lgamma(a)
    if x < a + 1.0:
        ap, total = a, 1.0 / a
        delta = total
        for _ in range(100000):
            ap += 1.0
            delta *= x / ap
            total += delta
            if abs(delta) < abs(total) * 1e-16:
                break
        return min(1.0, total * math.exp(-x + a * math.log(x) - gln))
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 100000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-16:
            break
    return max(0.0, 1.0 - math.exp(-x + a * math.log(x) - gln) * h)


def dpois(x: int, lam: float) -> float:
    if lam <= 0:
        return 1.0 if x == 0 else 0.0
    return math.exp(x * math.log(lam) - lam - math.lgamma(x + 1))


def bh_adjust(p: list) -> list:
    """R ``p.adjust(p, method = "BH")``."""
    n = len(p)
    if not n:
        return []
    order = sorted(range(n), key=lambda i: p[i], reverse=True)
    out = [0.0] * n
    running = 1.0
    for rank, i in enumerate(order):
        running = min(running, n / (n - rank) * p[i])
        out[i] = min(1.0, running)
    return out


def r_round(x: float, digits: int = 3) -> float:
    return round(x + 0.0, digits)


def error_rate(result: ScanResult) -> tuple[float, str]:
    """Rate used for the Poisson test and where it came from (``genome`` / ``windows``)."""
    rate = result.genome_error_rate
    cov = sum(w.total_coverage for w in result.windows)
    if cov:
        local = sum(w.count_non_t2c for w in result.windows) / cov
        if rate > local:
            return local, "windows"
    return rate, "genome"


def test_windows(result: ScanResult) -> float:
    """Poisson tests and BH FDR for all windows (in place); returns the error rate used."""
    rate, _ = error_rate(result)
    for w in result.windows:
        lam = w.total_coverage * rate
        w.pois_prob_t2c = r_round(dpois(w.count_t2c, lam))
        w.pois_prob_non_t2c = r_round(dpois(w.count_non_t2c, lam))
        w.p_value = r_round(poisson_upper(w.count_t2c, lam))
    for w, q in zip(result.windows, bh_adjust([w.p_value for w in result.windows])):
        w.fdr = r_round(q)
    return rate


def name_windows(windows: list, untested=()) -> list:
    """Name ``forward_rg_N`` / ``reverse_rg_N`` as upstream: per strand, all windows (including those
    without conversions, which are not tested) sorted by chromosome name and start."""
    out = []
    for strand, label in (("+", "forward"), ("-", "reverse")):
        keys = sorted([(w.chrom, w.start, i) for i, w in enumerate(windows) if w.strand == strand]
                      + [(c, s, -1) for c, s, st in untested if st == strand])
        group = []
        for n, (_, _, i) in enumerate(keys, 1):
            if i >= 0:
                windows[i].name = f"{label}_rg_{n}"
                group.append(windows[i])
        out.extend(group)
    return out


def call(bam, fasta, params: Params, contigs=None):
    """Full run: ``(windows, scan_result, error_rate)``; windows are named and tested."""
    result = scan(bam, fasta, params, contigs)
    result.windows = name_windows(result.windows, result.untested)
    result.untested = []
    rate = test_windows(result)
    return result.windows, result, rate


# ----------------------------------------------------------------------------- output
def _num(x: float):
    return int(x) if float(x).is_integer() else x


def stat_row(w: Window) -> list:
    return [w.chrom, w.start, w.end, w.name, _num(w.read_depth), w.strand, w.total_coverage,
            w.count_t2c, w.count_non_t2c, w.loc_t2c, w.pois_prob_t2c, w.pois_prob_non_t2c,
            w.p_value, w.fdr]


GROUP_COLUMNS = ["Chromosome", "Strand", "GroupStart", "GroupEnd", "GroupID", "GroupSequence",
                 "ReadCount", "ConversionLocationCount", "ConversionEventCount"]
CLUSTER_COLUMNS = ["Chromosome", "Strand", "ClusterStart", "ClusterEnd", "ClusterID", "ClusterSequence",
                   "ReadCount", "ModeLocation", "ModeScore", "ConversionLocationCount",
                   "ConversionEventCount", "NonConversionEventCount"]


def group_row(w: Window) -> list:
    """PARalyzer ``.groups`` row (1-based inclusive coordinates)."""
    return [w.chrom, w.strand, w.start + 1, w.end, w.name, w.sequence, w.read_count, w.loc_t2c,
            w.count_t2c]


def cluster_row(w: Window) -> list:
    """PARalyzer ``.clusters`` row (1-based inclusive coordinates)."""
    return [w.chrom, w.strand, w.start + 1, w.end, w.name, w.sequence, w.read_count, w.mode_pos + 1,
            w.mode_score, w.loc_t2c, w.count_t2c, w.count_non_t2c]
