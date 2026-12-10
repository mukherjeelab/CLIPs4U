"""Extended reference: genome + contigs of mature small RNAs (Phase 2.3).

Some abundant RNAs cannot be represented by their genomic copies:

* nuclear tRNAs – introns are spliced out, CCA is added post-transcriptionally,
  tRNA-His gets an extra G at position -1, and identical copies at many loci
  make reads multi-mapping (bowtie ``-m 10`` drops them);
* mitochondrial tRNAs – CCA added;
* the 45S pre-rRNA – only fragments of the rDNA are in the assembly;
* abundant Pol III / snRNA transcripts with many pseudogenes (5S, U1-U12,
  7SL, Y RNAs, 7SK, vault RNAs, RPPH1, RMRP).

Each of them becomes an extra sequence ("contig", name prefix ``ext_``) that
is appended to the genome. Identical sequences are merged into one contig.
For every contig the genomic copies it represents are recorded, so they can be
hard-masked (``genomic_copy_masking``):

* ``none``    – genome unchanged (reads may map to contig or genomic copy);
* ``partial`` – mature body of the copies set to N (tRNA leader, trailer and
  intron stay, so pre-tRNA reads remain mappable);
* ``full``    – body, intron and ``flank`` nt on each side set to N (tRNAs);
  other classes are masked over their body only in both modes.

PARalyzer needs no N padding around the contigs (Phase 2.2 probe).
"""

from __future__ import annotations

import csv
import gzip
import re
from collections import OrderedDict

from clips4u.replib import RRNA_45S, gtf_transcripts, read_fasta, revcomp, transcript_sequence

PREFIX = "ext_"
#: version of the extended-reference build. The genome / index rules ignore input timestamps
#: (``ancient``) so that re-creating identical contigs does not trigger a 1 h index rebuild;
#: bump this when the contig sequences or the masking logic change, to force the rebuild
#: (from "2" on the version is part of the reference directory name, ``ext_<set>_<mode>_v2``).
EXTREF_VERSION = "1"
CONTIG_CLASSES = ("trna", "mt_trna", "rrna45s", "ncrna")
MASKING_MODES = ("none", "partial", "full")
CCA = "CCA"

#: abundant small RNAs taken from the GTF by gene name (one contig per distinct sequence)
CANONICAL_NCRNA = {
    "hs": ["RNA5S1", "RNU1-1", "RNU2-1", "RNU4-1", "RNU4-2", "RNU5A-1", "RNU5B-1", "RNU6-1", "RNU6-2",
           "RNU6-7", "RNU6-8", "RNU6-9", "RNU7-1", "RNU11", "RNU12", "RNU4ATAC", "RNU6ATAC", "RN7SL1",
           "RN7SL2", "RNY1", "RNY3", "RNY4", "RNY5", "RN7SK", "VTRNA1-1", "VTRNA1-2", "VTRNA1-3",
           "VTRNA2-1", "RPPH1", "RMRP"],
    # GENCODE M39 names; U4, U5A and U6atac are not annotated in M39 (add them via extra_contigs_fasta)
    "mm": ["Rn5s", "Rnu1a1", "Rnu1b1", "Rnu1b2", "Rnu2-10", "Rnu5g", "Rnu6", "Rnu7", "Rnu11", "Rnu12",
           "Rnu4atac", "Rn7s1", "Rn7s2", "Rny1", "Rny3", "Rn7sk", "Vaultrc5", "Rpph1", "Rmrp"],
}
#: gene types loaded to find the canonical ncRNAs by name (mouse Rmrp is 'lncRNA' in GENCODE)
NCRNA_LOOKUP_TYPES = ("lncRNA",)
#: GTF gene types searched for further identical copies of a canonical ncRNA (e.g. RNA5S1..17)
NCRNA_COPY_TYPES = ("rRNA", "snRNA", "misc_RNA", "vault_RNA", "ribozyme", "scaRNA", "snoRNA")
#: genomic pieces of the rDNA unit (RepeatMasker names / GTF gene names)
RDNA_REPEAT = re.compile(r"^(LSU|SSU)-rRNA")
RDNA_GENE = re.compile(r"^(RNA5-8SN|5_8S_rRNA|RNA18SN|RNA28SN|RNA45SN|Rn45s|Rn18s|Rn28s|Rn5-8s)")


def parse_classes(value) -> list[str]:
    """``extra_contigs`` config value -> ordered list of classes."""
    if isinstance(value, (list, tuple)):
        items = [str(v) for v in value]
    else:
        items = str(value or "").replace(";", ",").split(",")
    items = [i.strip().lower() for i in items if i.strip()]
    if not items or items == ["all"]:
        return list(CONTIG_CLASSES)
    if items == ["none"]:
        return []
    bad = [i for i in items if i not in CONTIG_CLASSES]
    if bad:
        raise ValueError(f"unknown extra_contigs class(es) {bad}; choose from {CONTIG_CLASSES} or 'all'")
    return [c for c in CONTIG_CLASSES if c in items]


def contig_set_tag(classes, user_fasta: bool = False) -> str:
    tag = "all" if list(classes) == list(CONTIG_CLASSES) else "-".join(classes) or "none"
    return tag + ("+user" if user_fasta else "")


# --------------------------------------------------------------------- tRNAs

def _blocks(row) -> list[tuple[int, int]]:
    if row.get("exon_starts"):
        return list(zip(map(int, row["exon_starts"].split(",")), map(int, row["exon_ends"].split(","))))
    return [(int(row["start"]), int(row["end"]))]


def read_table(path: str):
    with gzip.open(path, "rt") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def isodecoder(gene_name: str) -> str:
    """tRNA-Ala-AGC-1-1 -> tRNA-Ala-AGC-1"""
    parts = gene_name.split("-")
    return "-".join(parts[:-1]) if len(parts) >= 5 else gene_name


def mature_trna(gene_name: str, body: str) -> str:
    """Spliced gene body -> mature tRNA: CCA added, G-1 on tRNA-His."""
    seq = body.upper() + CCA
    if "-His-" in gene_name:
        seq = "G" + seq
    return seq


def trna_contigs(rows, fetch, flank: int):
    """High-confidence nuclear tRNAs (``gene_type == 'tRNA'`` rows of the tRNA table)."""
    groups: "OrderedDict[str, dict]" = OrderedDict()
    for row in sorted(rows, key=lambda r: r["gene_name"]):
        if row["gene_type"] != "tRNA":
            continue
        blocks = _blocks(row)
        body = "".join(fetch(row["seqnames"], s - 1, e) for s, e in blocks)
        if row["strand"] == "-":
            body = revcomp(body)
        seq = mature_trna(row["gene_name"], body)
        g = groups.setdefault(seq, {"cls": "trna", "seq": seq, "members": [], "copies": []})
        g["members"].append(row["gene_name"])
        chrom, strand = row["seqnames"], row["strand"]
        start, end = int(row["start"]), int(row["end"])
        g["copies"] += [(chrom, s - 1, e, strand, "body", row["gene_name"]) for s, e in blocks]
        g["copies"] += [(chrom, a, b - 1, strand, "intron", row["gene_name"])
                        for (_, a), (b, _) in zip(blocks, blocks[1:]) if b - 1 > a]
        if flank:
            g["copies"] += [(chrom, max(0, start - 1 - flank), start - 1, strand, "flank", row["gene_name"]),
                            (chrom, end, end + flank, strand, "flank", row["gene_name"])]
    for g in groups.values():
        ids = list(OrderedDict.fromkeys(isodecoder(m) for m in g["members"]))
        g["name"] = ids[0] if len(ids) == 1 else ids[0] + "+" + str(len(ids) - 1)
    return list(groups.values())


# ------------------------------------------------------------ GTF-derived RNAs

def _canonical_transcripts(gtf_records: dict) -> dict:
    """gene_name -> the longest transcript record (GTF records from ``gtf_transcripts``)."""
    best: dict = {}
    for tid, rec in sorted(gtf_records.items()):
        length = sum(e - s + 1 for s, e in rec["exons"])
        name = rec["gene_name"]
        if name not in best or length > best[name][0]:
            best[name] = (length, tid, rec)
    return {n: (tid, rec) for n, (_, tid, rec) in best.items()}


def _body_copies(rec, label):
    return [(rec["chrom"], s - 1, e, rec["strand"], "body", label) for s, e in rec["exons"]]


def mt_trna_contigs(gtf_records: dict, fetch):
    out = []
    for name, (tid, rec) in sorted(_canonical_transcripts(
            {t: r for t, r in gtf_records.items() if r["gene_type"] == "Mt_tRNA"}).items()):
        seq = transcript_sequence(fetch, rec) + CCA
        out.append({"cls": "mt_trna", "name": name, "seq": seq, "members": [name], "copies": _body_copies(rec, name)})
    return out


def ncrna_contigs(gtf_records: dict, fetch, names):
    """Canonical ncRNAs by gene name; every GTF transcript with an identical sequence is a genomic copy."""
    canonical = _canonical_transcripts(gtf_records)
    groups: "OrderedDict[str, dict]" = OrderedDict()
    missing = []
    for name in names:
        if name not in canonical:
            missing.append(name)
            continue
        seq = transcript_sequence(fetch, canonical[name][1])
        g = groups.setdefault(seq, {"cls": "ncrna", "name": name, "seq": seq, "members": [], "copies": [],
                                    "gene_type": canonical[name][1]["gene_type"]})
        g["members"].append(name)
    if groups:
        seen = set()
        for tid, rec in sorted(gtf_records.items()):
            if rec["gene_type"] not in NCRNA_COPY_TYPES:
                continue
            seq = transcript_sequence(fetch, rec)
            key = (rec["chrom"], tuple(rec["exons"]), rec["strand"])
            if seq in groups and key not in seen:
                seen.add(key)
                g = groups[seq]
                g["copies"] += _body_copies(rec, rec["gene_name"])
                if rec["gene_name"] not in g["members"]:
                    g["members"].append(rec["gene_name"])
    return list(groups.values()), missing


# ------------------------------------------------------------------- 45S rRNA

def parse_genbank(text: str):
    """Minimal GenBank reader -> (accession.version, sequence, [(start1, end1, type, label), ...])."""
    accession, features, seq_lines = None, [], []
    section = None
    current = None
    for line in text.splitlines():
        if line.startswith("VERSION"):
            accession = line.split()[1]
        elif line.startswith("FEATURES"):
            section = "features"
            continue
        elif line.startswith("ORIGIN"):
            section = "origin"
            continue
        elif line.startswith("//"):
            break
        if section == "features":
            if len(line) > 5 and line[5] != " ":
                key, loc = line[5:21].strip(), line[21:].strip()
                m = re.match(r"^<?(\d+)\.\.>?(\d+)$", loc)
                current = None
                if m and key in ("rRNA", "misc_RNA", "misc_feature", "precursor_RNA"):
                    current = [int(m.group(1)), int(m.group(2)), key, ""]
                    features.append(current)
            elif current is not None and not current[3]:
                q = re.match(r'\s+/(product|note|standard_name)="?([^"]*)', line)
                if q:
                    current[3] = q.group(2).strip()
        elif section == "origin":
            seq_lines.append(re.sub(r"[^A-Za-z]", "", line))
    return accession, "".join(seq_lines).upper(), [tuple(f) for f in features]


#: mature rRNA coordinates for 45S records that carry no sub-features. NR_046233.2 (mouse): taken
#: from BK000964.3 (complete rDNA repeat) by exact sequence matching - 1-4007 and 4008-7034 are
#: identical; the 28S end is shifted by a 3 nt indel (BK000964.3 8123-12852 -> 8123-12849).
KNOWN_45S_FEATURES = {
    "NR_046233.2": [(4008, 5877, "rRNA", "18S rRNA"), (6878, 7034, "rRNA", "5.8S rRNA"),
                    (8123, 12849, "rRNA", "28S rRNA")],
}


def read_45s(path: str):
    """45S source: GenBank (sub-features kept) or FASTA (first record)."""
    with open(path) as handle:
        text = handle.read()
    if text.lstrip().startswith("LOCUS"):
        acc, seq, feats = parse_genbank(text)
        acc = acc or "rRNA45S"
    else:
        records = list(read_fasta(text, is_text=True))
        if not records:
            raise ValueError(f"no sequence in {path}")
        (acc, seq), feats = records[0], []
    if not any(re.search(r"\b(18S|5\.8S|28S)\b", f[3]) for f in feats):
        feats = feats + KNOWN_45S_FEATURES.get(acc, [])
    return acc, seq, feats


def rrna45s_regions(length: int, features):
    """45S sub-regions (start1, end1, name): 5'ETS, 18S, ITS1, 5.8S, ITS2, 28S, 3'ETS.
    Without 18S/5.8S/28S coordinates the whole molecule is one region ('45S')."""
    mature = {}
    for s, e, _, label in features:
        m = re.search(r"\b(18S|5\.8S|28S)\b", label)
        if m and m.group(1) not in mature:
            mature[m.group(1)] = (s, e)
    if set(mature) != {"18S", "5.8S", "28S"}:
        return [(1, length, "45S")]
    (a1, a2), (b1, b2), (c1, c2) = mature["18S"], mature["5.8S"], mature["28S"]
    regions = [(1, a1 - 1, "5'ETS"), (a1, a2, "18S"), (a2 + 1, b1 - 1, "ITS1"), (b1, b2, "5.8S"),
               (b2 + 1, c1 - 1, "ITS2"), (c1, c2, "28S"), (c2 + 1, length, "3'ETS")]
    return [r for r in regions if r[1] >= r[0]]


def rrna45s_contig(path: str, repeat_rows, gtf_records: dict):
    acc, seq, feats = read_45s(path)
    copies = []
    for r in repeat_rows:
        if RDNA_REPEAT.match(r["gene_name"]):
            copies.append((r["seqnames"], int(r["start"]) - 1, int(r["end"]), r["strand"], "body", r["gene_name"]))
    for tid, rec in sorted(gtf_records.items()):
        if RDNA_GENE.match(rec["gene_name"] or ""):
            copies += _body_copies(rec, rec["gene_name"])
    return {"cls": "rrna45s", "name": "rRNA45S", "seq": seq, "members": [acc], "copies": copies,
            "features": feats}


def user_contigs(path: str):
    return [{"cls": "user", "name": "user_" + name, "seq": seq, "members": [name], "copies": []}
            for name, seq in read_fasta(path)]


# ------------------------------------------------------------------ assembly

def finalize(contigs, genome_names=()) -> list[dict]:
    """Assign unique ``ext_`` names; raise if they clash with genome sequences."""
    used = set()
    for c in contigs:
        base = PREFIX + re.sub(r"[^A-Za-z0-9_.+\-]", "_", c["name"])
        name, i = base, 1
        while name in used:
            i += 1
            name = f"{base}_{i}"
        used.add(name)
        c["contig"] = name
    clash = used & set(genome_names)
    if clash:
        raise ValueError(f"extra contig name(s) already used by the genome: {sorted(clash)[:5]}")
    return contigs


def mask_intervals(contigs, mode: str):
    """Genomic intervals (chrom, start0, end) to set to N for a masking mode."""
    if mode == "none":
        return []
    kinds = {"partial": {"body"}, "full": {"body", "intron", "flank"}}[mode]
    out = [(chrom, s, e, c["contig"]) for c in contigs for chrom, s, e, _, kind, _ in c["copies"]
           if kind in kinds and e > s]
    return sorted(out)


def merge_intervals(intervals):
    """(chrom, start, end[, ...]) -> merged {chrom: [(start, end), ...]}"""
    by_chrom: dict = {}
    for chrom, s, e, *_ in sorted(intervals):
        lst = by_chrom.setdefault(chrom, [])
        if lst and s <= lst[-1][1]:
            lst[-1] = (lst[-1][0], max(lst[-1][1], e))
        else:
            lst.append((s, e))
    return by_chrom


def apply_mask(seq: str, intervals) -> str:
    """Set ``[(start0, end), ...]`` of ``seq`` to N."""
    if not intervals:
        return seq
    buf = bytearray(seq, "ascii")
    for s, e in intervals:
        buf[s:e] = b"N" * (min(e, len(buf)) - s)
    return buf.decode("ascii")


#: gene types of the contig annotation (ranked in annotation/<organism>/annot_categories.txt)
CONTIG_GENE_TYPES = {"trna": "tRNA_mature", "mt_trna": "Mt_tRNA_mature", "rrna45s": "rRNA_45S",
                     "user": "user_contig"}


def _gtf_line(contig, start, end, feature, attrs) -> str:
    text = " ".join(f'{k} "{v}";' for k, v in attrs.items() if v not in (None, ""))
    return f"{contig}\tCLIPs4U\t{feature}\t{start}\t{end}\t.\t+\t.\t{text}\n"


def contig_gtf(contigs) -> str:
    """GTF records (gene, transcript, exon) for the contigs.

    tRNA contigs carry the isotype (``transcript_type``) and anticodon; the 45S is split into
    its regions (one gene per region, ``gene_name`` 45S_18S, 45S_ITS1, ...); ncRNA contigs keep
    the gene type of their GTF gene (snRNA, rRNA, misc_RNA, ...)."""
    out = []
    for c in contigs:
        cls, contig, length = c["cls"], c["contig"], len(c["seq"])
        gene_type = c.get("gene_type") or CONTIG_GENE_TYPES.get(cls, "user_contig")
        base = {"gene_type": gene_type, "contig_class": cls, "members": ",".join(c["members"][:50])}
        if cls == "rrna45s":
            pieces = [(s, e, name if name == "45S" else f"45S_{name}", name)
                      for s, e, name in rrna45s_regions(length, c.get("features", []))]
        elif cls == "trna":
            parts = c["name"].split("-")
            isotype, anticodon = (parts[1], parts[2]) if len(parts) >= 3 else ("", "")
            base.update({"transcript_type": isotype, "anticodon": anticodon})
            pieces = [(1, length, c["name"], None)]
        else:
            pieces = [(1, length, c["name"], None)]
        for start, end, gene_name, region in pieces:
            gid = contig if len(pieces) == 1 else f"{contig}_{region.replace(chr(39), '')}"
            attrs = {"gene_id": gid, "transcript_id": gid + ".1", "gene_name": gene_name, **base}
            if region:
                attrs["transcript_type"] = region
            attrs.setdefault("transcript_type", gene_type)
            for feature in ("gene", "transcript", "exon"):
                out.append(_gtf_line(contig, start, end, feature, attrs))
    return "".join(out)


def read_manifest(path: str) -> list[dict]:
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def efetch_genbank_url(accession: str) -> str:
    from clips4u.replib import NCBI_EFETCH
    return f"{NCBI_EFETCH}?db=nuccore&id={accession}&rettype=gb&retmode=text"


def default_45s_genbank(organism: str) -> str:
    return efetch_genbank_url(RRNA_45S[organism])


__all__ = [n for n in dir() if not n.startswith("_")] + ["gtf_transcripts"]
