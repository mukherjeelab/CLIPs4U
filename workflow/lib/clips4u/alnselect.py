"""Alignment selection after the aligner (Phase 3).

Aligners that report several alignments per read (bowtie2 ``-k``, later HISAT-3N, NextGenMap,
bowtie ``-a``) are reduced here to what PARalyzer gets from bowtie ``-v N -m M --best --strata``:

* soft clips: PARalyzer 1.5 mis-counts conversions in soft-clipped reads (Phase 2.2 probe), so
  alignments with ``S`` are rejected (default) or converted to hard clips (``hard_clip``: clipped
  bases removed from SEQ/QUAL; MD and NM describe only aligned bases and stay valid);
* gaps (I/D) rejected unless allowed;
* mismatch limit from the MD tag; optionally conversion-aware: conversions (T>C in read
  orientation) are counted separately and allowed up to ``max_conversions``;
* best stratum: fewest non-conversion mismatches, then fewest conversions;
* optional length budget: reads whose best alignment has more mismatches (incl. conversions) than
  allowed for their length are rejected (``15:0,20:2,26:3``);
* multimapper cap: reads with more than ``max_multimappers`` best alignments are suppressed;
  when the aligner was asked for ``report_limit`` alignments and returned that many, the read is
  suppressed too (the hit list may be incomplete) - unless the aligner lists hits best-first by total
  mismatches (bowtie ``--best``) and the unlisted hits provably cannot reach the best stratum;
* optional contig preference (``prefer_prefix``, e.g. ``ext_``): when the best stratum contains
  alignments to extended-reference contigs, only those are kept - the genomic copies of the contig
  RNA then neither count as multimappers nor receive the read (an alternative to copy masking that
  keeps reads which match only the genomic locus, e.g. pre-tRNAs with leader/trailer);
* one alignment per read is kept, chosen pseudo-randomly but reproducibly (hash of the read name),
  so ties are not resolved by reference order; NH:i is set to the number of best alignments.
"""

from __future__ import annotations

import re
import zlib
from collections import Counter
from dataclasses import dataclass

from clips4u.convmask import CONVERSION_BASES

SOFT_CLIP_POLICIES = ("reject", "hard_clip")
_MD_TOKEN = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
_MD_DELETION = re.compile(r"\^[A-Za-z]+")
_MD_SPLIT = re.compile(r"([A-Za-z])")

# pysam CIGAR operation codes
M, I, D, N, S, H, P, EQ, X = range(9)
_QUERY_OPS = (M, I, S, EQ, X)
_REF_OPS = (M, D, N, EQ, X)


@dataclass
class Policy:
    max_mismatches: int = 1
    max_multimappers: int = 10
    soft_clips: str = "reject"
    allow_indels: bool = False
    min_aligned_length: int = 15
    conversion: str | None = None  # conversion-aware mode, e.g. "T>C"
    max_conversions: int = 0
    report_limit: int = 0  # alignments requested from the aligner (0: unlimited / unknown)
    #: the aligner lists hits best-first by total mismatches (bowtie --best): a full hit list then
    #: still proves the best stratum complete when the worst listed hit has more mismatches
    best_first: bool = False
    #: ((min_length, max_total_mismatches), ...) ascending: mismatches incl. conversions allowed in the
    #: best alignment of a read of that aligned length (short reads with mismatches are often misplaced)
    length_budget: tuple = ()
    #: reference-name prefix of preferred sequences (extended-reference contigs); None: no preference
    prefer_prefix: str | None = None
    #: with prefer_prefix: a contig hit with up to this many more mismatches (incl. conversions) than the
    #: best genomic hits still wins (reads of ncRNAs / tRNAs that tie with a 1-mismatch pseudo-copy)
    prefer_slack: int = 0

    def __post_init__(self):
        if self.soft_clips not in SOFT_CLIP_POLICIES:
            raise ValueError(f"soft_clips must be one of {SOFT_CLIP_POLICIES}, got {self.soft_clips!r}")
        if self.conversion is not None and self.conversion not in CONVERSION_BASES:
            raise ValueError(f"unknown conversion {self.conversion!r}")


def parse_length_budget(text: str) -> tuple:
    """``"15:0,20:2,26:3"`` -> ((15, 0), (20, 2), (26, 3))."""
    if not text:
        return ()
    pairs = []
    for item in text.replace(";", ",").split(","):
        length, n = item.split(":")
        pairs.append((int(length), int(n)))
    return tuple(sorted(pairs))


def mapq_for(n_hits: int) -> int:
    """STAR's MAPQ convention from the number of tied best hits: 255 unique, 3 for two hits, 1 for three
    or four, 0 above (PCLIPtools counts MAPQ >= 55, i.e. unique reads; PARalyzer ignores MAPQ)."""
    if n_hits <= 1:
        return 255
    if n_hits == 2:
        return 3
    return 1 if n_hits <= 4 else 0


def budget_for(length: int, budget: tuple):
    """Allowed mismatches for an aligned length (``None``: no limit; shorter than all keys: 0)."""
    if not budget:
        return None
    allowed = 0
    for min_len, n in budget:
        if length >= min_len:
            allowed = n
    return allowed


def mismatch_bases(read):
    """``[(ref_base, read_base), ...]`` of the mismatches of an alignment (from MD and CIGAR).

    Raises ``ValueError`` when the MD tag is missing.
    """
    if not read.has_tag("MD"):
        raise ValueError(f"{read.query_name}: no MD tag")
    md = read.get_tag("MD")
    seq = read.query_sequence
    cig = read.cigartuples
    if len(cig) == 1 and cig[0][0] in (M, EQ, X) and "^" not in md:  # fast path: no clips / gaps
        if md.isdigit():
            return []
        seq = seq.upper()
        out = []
        i = 0
        for tok in _MD_SPLIT.split(md):  # "12A3C0" -> ["12", "A", "3", "C", "0"]
            if tok.isdigit():
                i += int(tok)
            elif tok:
                out.append((tok.upper(), seq[i]))
                i += 1
        return out
    # aligned query positions, in reference order, for M/=/X operations
    aligned_q = []
    q = 0
    for op, length in cig:
        if op in (M, EQ, X):
            aligned_q.extend(range(q, q + length))
        if op in _QUERY_OPS:
            q += length
    out = []
    i = 0  # index into aligned_q
    for num, deletion, base in _MD_TOKEN.findall(md):
        if num:
            i += int(num)
        elif deletion:
            continue  # deleted reference bases do not consume aligned query positions
        else:
            out.append((base.upper(), seq[aligned_q[i]].upper()))
            i += 1
    return out


def to_hard_clips(read) -> bool:
    """Convert soft clips to hard clips in place; return whether anything changed."""
    cig = read.cigartuples
    if not any(op == S for op, _ in cig):
        return False
    ops = [op for op, _ in cig]
    first = 1 if ops[0] == H else 0  # S can only follow an outer H
    last = len(cig) - 2 if ops[-1] == H else len(cig) - 1
    left = cig[first][1] if ops[first] == S else 0
    right = cig[last][1] if ops[last] == S and last != first else 0
    seq = read.query_sequence
    qual = read.query_qualities
    end = len(seq) - right
    new_cig = [(H if op == S else op, length) for op, length in cig]
    # merge adjacent hard clips (an existing H next to the converted S)
    merged = []
    for op, length in new_cig:
        if merged and merged[-1][0] == H and op == H:
            merged[-1] = (H, merged[-1][1] + length)
        else:
            merged.append((op, length))
    read.query_sequence = seq[left:end]
    if qual is not None:
        read.query_qualities = qual[left:end]
    read.cigartuples = merged
    return True


def evaluate(read, policy: Policy):
    """Check one alignment; returns ``(key, reason)``.

    ``key`` is the stratum key (lower is better) or ``None`` when the alignment fails the policy,
    ``reason`` names the check that failed (or ``"hard_clipped"`` / ``""``).
    """
    note = ""
    cig = read.cigartuples
    if len(cig) > 1:  # a single M / = / X operation has no clips or gaps
        if any(op == S for op, _ in cig):
            if policy.soft_clips == "reject":
                return None, "soft_clip"
            to_hard_clips(read)
            note = "hard_clipped"
        if not policy.allow_indels and any(op in (I, D) for op, _ in read.cigartuples):
            return None, "indel"
    elif cig[0][0] == S:
        return None, "soft_clip"  # fully clipped
    if read.query_alignment_length < policy.min_aligned_length:
        return None, "too_short"
    mism = mismatch_bases(read)
    conv = 0
    if policy.conversion:
        conv_pair = CONVERSION_BASES[policy.conversion]["-" if read.is_reverse else "+"]
        conv = mism.count(conv_pair)
    other = len(mism) - conv
    if other > policy.max_mismatches:
        return None, "mismatches"
    if conv > policy.max_conversions:
        return None, "conversions"
    return (other, conv), note


def n_mismatches(read) -> int:
    """Number of mismatches from the MD tag (letters outside ``^`` deletions)."""
    md = read.get_tag("MD")
    if "^" in md:
        md = _MD_DELETION.sub("", md)
    return len(md) - sum(md.count(d) for d in "0123456789")


def _t_max(mapped) -> int:
    return max(n_mismatches(r) for r in mapped)


def complete_best_stratum(mapped, best, policy: Policy, t_max: int | None = None) -> bool:
    """For a full, best-first (by total mismatches) hit list: can an unlisted hit have a key <= best?

    Unlisted hits have at least ``t_max`` mismatches (the worst listed). A hit with key (o, c) <= best
    has o < o* (any c <= max_conversions) or o == o* and c <= c*; all such hits have fewer than
    ``t_max`` mismatches - and were therefore listed - when t_max > o* + c* and t_max > o* - 1 + K.
    """
    t_max = _t_max(mapped) if t_max is None else t_max
    o, c = best
    if t_max <= o + c:
        return False
    return o == 0 or t_max > o - 1 + policy.max_conversions


def no_better_unlisted(mapped, best, policy: Policy, t_max: int | None = None) -> bool:
    """For a full, best-first hit list: no unlisted hit can have a key < best (equal is possible)."""
    t_max = _t_max(mapped) if t_max is None else t_max
    o, c = best
    if t_max < o + c:
        return False
    return o == 0 or t_max > o - 1 + policy.max_conversions


def pick(name: str, n: int) -> int:
    """Reproducible pseudo-random index in ``range(n)`` for a read."""
    return zlib.crc32(name.encode()) % n if n > 1 else 0


def select(group, policy: Policy, stats: Counter):
    """Select the alignment to keep from all records of one read (or ``None``)."""
    stats["reads"] += 1
    mapped = [r for r in group if not r.is_unmapped]
    if not mapped:
        stats["unaligned"] += 1
        return None
    valid = []
    reasons = Counter()
    for r in mapped:
        key, reason = evaluate(r, policy)
        if key is None:
            reasons[reason] += 1
        else:
            valid.append((key, r))
            if reason:
                stats["alignments_" + reason] += 1
    for reason, n in reasons.items():
        stats["alignments_rejected_" + reason] += n
    if not valid:
        stats["rejected"] += 1
        # attribute the read to the most frequent reason
        stats["rejected_" + reasons.most_common(1)[0][0]] += 1
        return None
    best = min(k for k, _ in valid)
    tied = [r for k, r in valid if k == best]
    truncated = bool(policy.report_limit) and len(mapped) >= policy.report_limit
    t_max = _t_max(mapped) if truncated and policy.best_first else None
    if truncated and policy.best_first and complete_best_stratum(mapped, best, policy, t_max):
        truncated = False
    if policy.prefer_prefix:
        preferred = [r for r in tied if r.reference_name.startswith(policy.prefer_prefix)]
        if not preferred and policy.prefer_slack:
            near = [(k, r) for k, r in valid if sum(k) <= sum(best) + policy.prefer_slack
                    and r.reference_name.startswith(policy.prefer_prefix)]
            cbest = min(k for k, _ in near) if near else None
            if near:
                # the contig hit must also pass the length budget, else the read would be dropped instead of
                # staying on its exact genomic hit
                allowed = budget_for(near[0][1].query_alignment_length, policy.length_budget)
                if allowed is not None and sum(cbest) > allowed:
                    near = []
            if near:
                # all hits of the contig stratum must be listed (then the genomic best stratum is too);
                # checked on the raw hit list: completeness of the genomic stratum does not imply it
                full = bool(policy.report_limit) and len(mapped) >= policy.report_limit
                if not full or (policy.best_first and (t_max if t_max is not None else _t_max(mapped))
                                > sum(cbest)):
                    best, truncated = cbest, False
                    tied = preferred = [r for k, r in near if k == cbest]
                    stats["assigned_to_contig_slack"] += 1
        if preferred:
            if len(preferred) < len(tied):
                stats["assigned_to_contig"] += 1
            tied = preferred
            if truncated and policy.best_first and no_better_unlisted(mapped, best, policy, t_max):
                # unlisted hits are at best in the same stratum: they only add genomic copies (or
                # further contig hits - NH may then be too low, the assignment stays on a contig)
                truncated = False
    allowed = budget_for(tied[0].query_alignment_length, policy.length_budget)
    if allowed is not None and sum(best) > allowed:
        stats["rejected"] += 1
        stats["rejected_length_budget"] += 1
        return None
    if len(tied) > policy.max_multimappers or truncated:
        stats["suppressed_multimapper"] += 1
        return None
    keep = tied[pick(group[0].query_name, len(tied))]
    keep.flag &= ~(0x100 | 0x800)  # primary, not supplementary
    keep.set_tag("NH", len(tied), "i")
    keep.mapping_quality = mapq_for(len(tied))
    stats["aligned"] += 1
    stats["aligned_unique" if len(tied) == 1 else "aligned_multi"] += 1
    if policy.conversion:
        stats[f"aligned_with_{min(best[1], 3)}{'+' if best[1] >= 3 else ''}_conversions"] += 1
    return keep


class TextRecord:
    """Minimal read-only view of a SAM text line with a plain ``<n>M`` CIGAR (or unmapped) - the
    attributes ``evaluate`` / ``select`` use, without building a pysam record for every hit (most hits
    are discarded). ``to_segment`` returns the pysam record with the changes ``select`` made."""

    __slots__ = ("line", "query_name", "flag", "reference_name", "mapping_quality", "cigartuples",
                 "query_sequence", "query_alignment_length", "_md", "_nh")

    def __init__(self, line: str, fields: list):
        self.line = line
        self.query_name = fields[0]
        self.flag = int(fields[1])
        self.reference_name = fields[2]
        self.mapping_quality = int(fields[4])
        self.query_sequence = fields[9]
        n = len(fields[9])
        self.cigartuples = [(M, n)] if fields[5] != "*" else None
        self.query_alignment_length = n if fields[5] != "*" else 0
        self._md = None
        self._nh = None
        for tag in fields[11:]:
            if tag.startswith("MD:Z:"):
                self._md = tag[5:]
                break

    @classmethod
    def parse(cls, line: str):
        """A TextRecord for simple lines, ``None`` when a full pysam record is needed."""
        fields = line.split("\t")
        cigar = fields[5]
        if cigar == "*" or (cigar[-1] == "M" and cigar[:-1].isdigit() and int(cigar[:-1]) == len(fields[9])):
            return cls(line, fields)
        return None

    is_reverse = property(lambda self: bool(self.flag & 0x10))
    is_unmapped = property(lambda self: bool(self.flag & 0x4))
    is_supplementary = property(lambda self: bool(self.flag & 0x800))

    def has_tag(self, tag):
        return tag == "MD" and self._md is not None

    def get_tag(self, tag):
        if tag != "MD" or self._md is None:
            raise KeyError(tag)
        return self._md

    def set_tag(self, tag, value, value_type=None):
        if tag != "NH":
            raise NotImplementedError(tag)
        self._nh = value

    def to_segment(self, header):
        import pysam
        rec = pysam.AlignedSegment.fromstring(self.line, header)
        rec.flag = self.flag
        rec.mapping_quality = self.mapping_quality
        if self._nh is not None:
            rec.set_tag("NH", self._nh, "i")
        return rec


def grouped(records):
    """Group consecutive records by read name (aligners write all hits of a read together)."""
    group, name = [], None
    for r in records:
        if r.is_supplementary:
            continue
        if r.query_name != name and group:
            yield group
            group = []
        name = r.query_name
        group.append(r)
    if group:
        yield group


STATS_ORDER = ("reads", "aligned", "aligned_unique", "aligned_multi", "unaligned", "suppressed_multimapper",
               "rejected", "rejected_soft_clip", "rejected_indel", "rejected_mismatches", "rejected_conversions",
               "rejected_too_short", "rejected_length_budget", "alignments_hard_clipped", "assigned_to_contig",
               "assigned_to_contig_slack")


def write_stats(stats: Counter, path: str):
    keys = list(STATS_ORDER) + sorted(k for k in stats if k not in STATS_ORDER)
    with open(path, "w") as out:
        for k in keys:
            out.write(f"{k}\t{stats.get(k, 0)}\n")
