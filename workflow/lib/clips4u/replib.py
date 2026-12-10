"""Repeat / abundant-RNA filter library (sequences for the optional ``rem_rep`` step).

The library replaces the bundled ``annotation/{hs,mm}/rep_idx.tar.gz`` STAR
indexes (built from an undocumented ``hg38rep_rRNA.fa``). It has the same
composition, rebuilt from primary sources:

* Dfam curated repeat-family consensus sequences for the organism's taxon
  (incl. ancestral clades) – transposable elements and RNA-derived families
  (SSU/LSU rRNA, 5S, 7SL, 7SK, U1, U2, tRNA families, ...);
* the 45S pre-rRNA (RefSeq NR_046235.3 human, NR_046233.2 mouse);
* the ``rRNA`` and ``rRNA_pseudogene`` transcripts of the selected GENCODE GTF
  (5S and 5.8S genes and pseudogenes).
"""

from __future__ import annotations

import gzip
import json
import math
import re

DFAM_TAXA = {"hs": 9606, "mm": 10090}
RRNA_45S = {"hs": "NR_046235.3", "mm": "NR_046233.2"}
GTF_FILTER_TYPES = ("rRNA", "rRNA_pseudogene")
#: Dfam families of the RNAs represented by the extended reference's contigs (tRNAs, rRNA, 5S, 7SL,
#: 7SK, Y RNAs, U1-U7 snRNAs); left out of the filter library when ``rep_library_exclude_contig_rnas``
CONTIG_RNA_FAMILY = re.compile(r"^(DF\d+_)?(5S|7SK|7SLRNA|HY\d|LSU-rRNA_\w+|SSU-rRNA_\w+|tRNA-.*|U[1-7])$")
DFAM_API = "https://dfam.org/api/families"
NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def dfam_page_url(taxon: int, start: int, limit: int = 1000) -> str:
    return (f"{DFAM_API}?clade={taxon}&clade_relatives=ancestors&format=full"
            f"&limit={limit}&start={start}")


def efetch_fasta_url(accession: str) -> str:
    return f"{NCBI_EFETCH}?db=nuccore&id={accession}&rettype=fasta&retmode=text"


def _safe_name(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.\-]+", "_", text).strip("_")


def dfam_records(pages):
    """Yield ``(name, sequence)`` from Dfam ``format=full`` JSON pages.

    Names are ``<accession>_<name>`` (e.g. ``DF000000002_AluY``); families
    without a consensus sequence are skipped.
    """
    for page in pages:
        data = json.loads(page) if isinstance(page, (str, bytes)) else page
        for fam in data.get("results", []):
            seq = (fam.get("consensus_sequence") or "").upper()
            if not seq:
                continue
            yield f"{fam['accession']}_{_safe_name(fam.get('name') or '')}", seq


def read_fasta(path_or_text: str, is_text: bool = False):
    """Yield ``(name, sequence)``; the name is the first word of the header."""
    if is_text:
        lines = path_or_text.splitlines()
    else:
        opener = gzip.open if path_or_text.endswith(".gz") else open
        with opener(path_or_text, "rt") as handle:
            lines = handle.read().splitlines()
    name, chunks = None, []
    for line in lines:
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(chunks).upper()
            name, chunks = line[1:].split()[0] if line[1:].split() else "seq", []
        elif line.strip():
            chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks).upper()


_ATTR = re.compile(r'(\S+) "([^"]*)"')


def gtf_transcripts(gtf_path: str, gene_types=GTF_FILTER_TYPES) -> dict:
    """Exons of transcripts whose ``gene_type`` is in ``gene_types``.

    Returns ``{transcript_id: {"chrom", "strand", "gene_name", "gene_type", "exons": [(start1, end1), ...]}}``
    with 1-based inclusive exon coordinates sorted by position.
    """
    wanted = set(gene_types)
    opener = gzip.open if gtf_path.endswith(".gz") else open
    transcripts: dict = {}
    with opener(gtf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            attrs = dict(_ATTR.findall(f[8]))
            if attrs.get("gene_type") not in wanted:
                continue
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            rec = transcripts.setdefault(tid, {"chrom": f[0], "strand": f[6], "gene_name": attrs.get("gene_name", ""),
                                               "gene_type": attrs["gene_type"], "exons": []})
            rec["exons"].append((int(f[3]), int(f[4])))
    for rec in transcripts.values():
        rec["exons"].sort()
    return transcripts


def transcript_sequence(fetch, rec: dict) -> str:
    """Spliced transcript sequence; ``fetch(chrom, start0, end)`` returns genome sequence."""
    seq = "".join(fetch(rec["chrom"], s - 1, e) for s, e in rec["exons"]).upper()
    return revcomp(seq) if rec["strand"] == "-" else seq


def star_index_params(lengths) -> dict:
    """``--genomeSAindexNbases`` / ``--genomeChrBinNbits`` for a small multi-sequence library (STAR manual)."""
    lengths = list(lengths)
    total = max(sum(lengths), 1)
    sa = min(14, int(math.log2(total) / 2 - 1))
    chr_bin = min(18, int(math.log2(max(total / max(len(lengths), 1), 100))))
    return {"genomeSAindexNbases": max(sa, 4), "genomeChrBinNbits": chr_bin}


def write_fasta(records, path: str, width: int = 80) -> dict:
    """Write records; duplicate names get a numeric suffix. Returns summary counts."""
    seen: dict = {}
    n = total = 0
    with open(path, "w") as out:
        for name, seq in records:
            if not seq:
                continue
            if name in seen:
                seen[name] += 1
                name = f"{name}_{seen[name]}"
            else:
                seen[name] = 0
            out.write(f">{name}\n")
            for i in range(0, len(seq), width):
                out.write(seq[i:i + width] + "\n")
            n += 1
            total += len(seq)
    return {"sequences": n, "bases": total}
