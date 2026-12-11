"""Generate a tiny synthetic PAR-CLIP project (genome, GTF, FASTQ, config).

Binding sites are placed on both strands; reads covering them carry T>C
conversions (in transcript orientation) at two crosslink positions, reads
elsewhere are background without conversions. The 3' adapter is appended to
every insert. Can be used from tests or on the command line::

    python tests/make_synthetic_project.py OUTDIR
"""

from __future__ import annotations

import gzip
import os
import random
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from synthetic import revcomp, write_fasta  # noqa: E402

ADAPTER3 = "TGGAATTCTCGGGTGCCAAGG"
READ_LEN = 50


def write_annotation_sources(data: str, sites, extra_trnas=()) -> dict:
    """GtRNAdb archive + UCSC rmsk + chromAlias in their original formats.

    A high-confidence tRNA covers binding site 0 (same strand), so its cluster
    must be annotated as tRNA (tRNA ranks above protein_coding). The UCSC-style
    scaffold name in the alias table checks the name translation.
    ``extra_trnas``: further high-confidence tRNAs, dicts with chrom, start0,
    strand, name and blocks [(offset, size), ...] (BED12 style).
    """
    import io
    import tarfile

    chrom, centre, strand = sites[0]
    start0, end = centre - 45, centre + 45
    bed = (f"{chrom}\t{start0}\t{end}\ttRNA-Leu-CAG-1-1\t1000\t{strand}\t{start0}\t{end}\t0\t1\t{end - start0},\t0,\n"
           f"chrUn_SYN01v1\t9\t81\ttRNA-Gly-CCC-2-1\t1000\t+\t9\t81\t0\t1\t72,\t0,\n")
    name_map = ""
    conf = ""
    for i, t in enumerate(extra_trnas, start=2):
        size = t["blocks"][-1][0] + t["blocks"][-1][1]
        sizes = ",".join(str(b[1]) for b in t["blocks"]) + ","
        offs = ",".join(str(b[0]) for b in t["blocks"]) + ","
        e = t["start0"] + size
        bed += (f"{t['chrom']}\t{t['start0']}\t{e}\t{t['name']}\t1000\t{t['strand']}\t{t['start0']}\t{e}\t0\t"
                f"{len(t['blocks'])}\t{sizes}\t{offs}\n")
        name_map += f"{t['chrom']}.trna{i}\t{t['name']}\n"
        aa, anti = t["name"].split("-")[1:3]
        conf += f"{t['chrom']}\t{i}\t{t['start0'] + 1}\t{e}\t{aa}\t{anti}\t0\t0\t80\t60\t20\tInf\t{aa}\t100\tcytosolic\thigh confidence set\n"
    header = "Sequence\t\ttRNA\tBounds\n" + "Name\ttRNA#\tBegin\tEnd\n" + "--------\t------\t-----\t------\n"
    files = {
        "syn1-tRNAs.bed": bed,
        "syn1-tRNAs_name_map.txt": f"tRNAscan-SE_id\tGtRNAdb_id\n{chrom}.trna1\ttRNA-Leu-CAG-1-1\nchrUn_SYN01v1.trna1\ttRNA-Gly-CCC-2-1\n" + name_map,
        "syn1-tRNAs-confidence-set.out": header + f"{chrom}\t1\t{end}\t{start0 + 1}\tLeu\tCAG\t0\t0\t80\t60\t20\tInf\tLeu\t100\tcytosolic\thigh confidence set\n" + conf,
    }
    trna = os.path.join(data, "syn1-tRNAs.tar.gz")
    with tarfile.open(trna, "w:gz") as tar:
        for name, text in files.items():
            raw = text.encode()
            info = tarfile.TarInfo(name)
            info.size = len(raw)
            tar.addfile(info, io.BytesIO(raw))
    rmsk = os.path.join(data, "rmsk.txt.gz")
    with gzip.open(rmsk, "wt") as handle:
        handle.write("585\t463\t13\t6\t17\tchr2\t100\t300\t-1\t+\tAluY\tSINE\tAlu\t1\t300\t0\t1\n")
        handle.write("585\t463\t13\t6\t17\tchrUn_SYN01v1\t100\t300\t-1\t+\tL1HS\tLINE\tL1\t1\t300\t0\t2\n")
    alias = os.path.join(data, "chromAlias.txt")
    with open(alias, "w") as handle:
        handle.write("# sequenceName\talias names\nchr1\t1\nchr2\t2\nchr3\t3\nchrUn_SYN01v1\tSYN01.1\n")
    return {"trna_source": trna, "rmsk_source": rmsk, "chrom_alias_source": alias}


def make_project(outdir: str, seed: int = 7, n_sites: int = 6, reads_per_site: int = 150,
                 background: int = 400, samples=("siteA", "siteB"), annotation_sources: bool = True,
                 repeat_library: bool = False, repeat_reads: int = 300, small_rna: bool = False,
                 small_rna_reads: int = 200, snp_site: bool = False) -> dict:
    """``small_rna``: add chr3 with a 12-copy tRNA family (tRNA-Ala-AGC-1-1..12, more copies than
    bowtie ``-m 10`` accepts) and an intron-containing tRNA (tRNA-Tyr-GTA-1-1), plus a 45S
    sequence that is not in the genome; reads come from the *mature* RNAs (CCA added,
    intron spliced) and carry T>C conversions.
    ``snp_site``: a homozygous 'SNP' pair on chr2 (two reference T read as C in every read, no
    crosslink); both positions are written to data/snps.vcf."""
    rng = random.Random(seed)
    os.makedirs(outdir, exist_ok=True)
    data = os.path.join(outdir, "data")
    work = os.path.join(outdir, "work")
    os.makedirs(data, exist_ok=True)
    os.makedirs(work, exist_ok=True)

    chroms = {"chr1": "".join(rng.choice("ACGT") for _ in range(20000)),
              "chr2": "".join(rng.choice("ACGT") for _ in range(15000)),
              # small scaffold named like GENCODE (GenBank accession), UCSC calls it chrUn_SYN01v1
              "SYN01.1": "".join(rng.choice("ACGT") for _ in range(1000))}
    small = {}
    if small_rna:
        t_rich = lambda n: "".join(rng.choice("ACGTT") for _ in range(n))  # noqa: E731
        ala = t_rich(72)
        tyr_ex1, tyr_intron, tyr_ex2 = t_rich(38), "AAAAGGGAAACCCC", t_rich(36)
        chr3, trnas = [], []
        for i in range(12):
            strand = "+" if i % 2 == 0 else "-"
            chr3.append("".join(rng.choice("ACGT") for _ in range(250)))
            trnas.append({"chrom": "chr3", "start0": sum(map(len, chr3)), "strand": strand,
                          "name": f"tRNA-Ala-AGC-1-{i + 1}", "blocks": [(0, 72)]})
            chr3.append(ala if strand == "+" else revcomp(ala))
        chr3.append("".join(rng.choice("ACGT") for _ in range(250)))
        tyr_gene = tyr_ex1 + tyr_intron + tyr_ex2
        trnas.append({"chrom": "chr3", "start0": sum(map(len, chr3)), "strand": "+", "name": "tRNA-Tyr-GTA-1-1",
                      "blocks": [(0, 38), (38 + len(tyr_intron), 36)]})
        chr3.append(tyr_gene)
        chr3.append("".join(rng.choice("ACGT") for _ in range(400)))
        chroms["chr3"] = "".join(chr3)
        r45s = "".join(rng.choice("ACGT") for _ in range(1500))
        with open(os.path.join(data, "syn45S.fa"), "w") as handle:
            handle.write(f">NR_SYN45S.1 synthetic 45S\n{r45s}\n")
        small = {"trnas": trnas, "mature": {"ext_tRNA-Ala-AGC-1": ala + "CCA",
                                             "ext_tRNA-Tyr-GTA-1": tyr_ex1 + tyr_ex2 + "CCA",
                                             "ext_rRNA45S": r45s}}
    snp = None
    if snp_site:
        # two T 15 nt apart (bowtie -v 1: every read covers exactly one of them)
        c2 = list(chroms["chr2"])
        c2[13500] = c2[13515] = "T"
        chroms["chr2"] = "".join(c2)
        snp = {"chrom": "chr2", "positions": [13500, 13515], "start": 13470, "end": 13545}
        with open(os.path.join(data, "snps.vcf"), "w") as handle:
            handle.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for p in snp["positions"]:
                handle.write(f"chr2\t{p + 1}\t.\tT\tC\t.\t.\t.\n")

    genome = write_fasta(os.path.join(data, "genome.fa"), chroms)

    # binding sites: (chrom, centre, strand)
    sites = []
    for i in range(n_sites):
        chrom = "chr1" if i % 2 == 0 else "chr2"
        centre = 1000 + i * 2000 + rng.randint(0, 300)
        strand = "+" if i % 3 else "-"
        sites.append((chrom, centre, strand))

    gtf_lines = []
    for i, (chrom, centre, strand) in enumerate(sites):
        start, end = centre - 400, centre + 400
        attrs = f'gene_id "G{i}"; transcript_id "T{i}"; gene_type "protein_coding"; gene_name "GENE{i}";'
        gtf_lines.append(f"{chrom}\tsynthetic\tgene\t{start}\t{end}\t.\t{strand}\t.\t{attrs}")
        gtf_lines.append(f"{chrom}\tsynthetic\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{attrs}")
        gtf_lines.append(f"{chrom}\tsynthetic\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs}")
    gtf = os.path.join(data, "genes.gtf")
    with open(gtf, "w") as handle:
        handle.write("\n".join(gtf_lines) + "\n")

    def tx_seq(chrom, start, length, strand):
        seq = chroms[chrom][start:start + length]
        return seq if strand == "+" else revcomp(seq)

    # optional repeat / abundant-RNA filter library: a repeat-family consensus and a
    # "45S" that are NOT part of the genome; reads sampled from them must be removed
    # by the rem_rep step
    rep_seqs = {}
    if repeat_library:
        rep_seqs = {"DF999_SYNREP1": "".join(rng.choice("ACGT") for _ in range(400)),
                    "NR_SYN45S": "".join(rng.choice("ACGT") for _ in range(2000))}
        with open(os.path.join(data, "repeats_consensus.fa"), "w") as handle:
            handle.write(f">DF999_SYNREP1\n{rep_seqs['DF999_SYNREP1']}\n")
        with open(os.path.join(data, "rrna45s.fa"), "w") as handle:
            handle.write(f">NR_SYN45S synthetic 45S\n{rep_seqs['NR_SYN45S']}\n")
    repeat_inserts = {}

    fastqs = {}
    for s_idx, sample in enumerate(samples):
        records = []
        n = 0
        for chrom, centre, strand in sites:
            # two crosslink positions near the centre = first T's in transcript orientation
            for _ in range(reads_per_site):
                length = rng.randint(20, 32)
                start = centre - rng.randint(5, length - 5)
                insert = list(tx_seq(chrom, start, length, strand))
                t_positions = [j for j, b in enumerate(insert) if b == "T"]
                if t_positions and rng.random() < 0.7:
                    j = rng.choice(t_positions[:3]) if rng.random() < 0.8 else rng.choice(t_positions)
                    insert[j] = "C"
                records.append("".join(insert))
                n += 1
        for _ in range(background):
            chrom = rng.choice(list(chroms))
            length = rng.randint(20, 32)
            start = rng.randint(0, len(chroms[chrom]) - length - 1)
            records.append(tx_seq(chrom, start, length, rng.choice("+-")))
        inserts = set()
        for _ in range(repeat_reads if rep_seqs else 0):
            seq = rep_seqs[rng.choice(sorted(rep_seqs))]
            length = rng.randint(20, 32)
            start = rng.randint(0, len(seq) - length)
            insert = seq[start:start + length]
            insert = insert if rng.random() < 0.5 else revcomp(insert)
            inserts.add(insert)
            records.append(insert)
        repeat_inserts[sample] = inserts
        for k in range(120 if snp else 0):
            length = rng.randint(20, 26)
            p1, p2 = snp["positions"]
            if k % 2:  # covers p1 only
                start = rng.randint(p1 - length + 1, p2 - length)
                pos = p1
            else:      # covers p2 only
                start = rng.randint(p1 + 1, p2)
                pos = p2
            insert = list(chroms["chr2"][start:start + length])
            insert[pos - start] = "C"
            records.append("".join(insert))
        for k in range(small_rna_reads if small else 0):
            # mature small RNAs: half of the tRNA reads end at the CCA, one T>C per read
            contig = ("ext_tRNA-Ala-AGC-1", "ext_tRNA-Tyr-GTA-1", "ext_rRNA45S")[k % 3]
            seq = small["mature"][contig]
            length = rng.randint(20, 32)
            if contig == "ext_rRNA45S":
                start = 600 + rng.randint(-40, 40)
            elif rng.random() < 0.5:
                start = len(seq) - length
            else:
                start = rng.randint(20, len(seq) - length - 3)  # Tyr: spans the splice junction
            insert = list(seq[start:start + length])
            ts = [j for j, b in enumerate(insert) if b == "T"]
            if ts:
                insert[rng.choice(ts[:4])] = "C"
            records.append("".join(insert))
        rng.shuffle(records)
        path = os.path.join(work, f"{sample}.fq.gz")
        with gzip.open(path, "wt") as handle:
            for i, insert in enumerate(records):
                read = (insert + ADAPTER3 + "A" * READ_LEN)[:READ_LEN]
                handle.write(f"@{sample}_{i}\n{read}\n+\n{'I' * len(read)}\n")
        fastqs[sample] = path

    config = {
        "three_prime_adapter": ADAPTER3,
        "genome_fasta": genome,
        "gtf": gtf,
        "resources_dir": os.path.join(outdir, "resources"),
        "threads": 2,
        "paralyzer_memory": "1G",
        "cutadapt_params1": "-m 18 -M 40",
        # pre-Phase-4.5 aligner settings (plain bowtie -v 1 -m 10); the tests of each feature were written
        # against them - test_integration.py::test_phase45_defaults_end_to_end runs the shipped defaults
        "conversion_aware": False,
        "multimapper_assignment": "random",
    }
    if annotation_sources:
        config.update(write_annotation_sources(data, sites, small.get("trnas", ())))
    if small:
        config.update({"extended_reference": True, "extra_contigs": "trna,rrna45s",
                       "rrna45s_source": os.path.join(data, "syn45S.fa")})
    if repeat_library:
        config.update({"rem_rep": True,
                       "dfam_source": os.path.join(data, "repeats_consensus.fa"),
                       "rrna45s_source": os.path.join(data, "rrna45s.fa")})
    config_path = os.path.join(outdir, "config.yaml")
    with open(config_path, "w") as handle:
        yaml.safe_dump(config, handle)
    return {"work": work, "config": config_path, "genome": genome, "gtf": gtf, "sites": sites,
            "fastqs": fastqs, "chroms": chroms, "repeat_inserts": repeat_inserts, "small_rna": small,
            "snp_site": snp}


if __name__ == "__main__":
    info = make_project(sys.argv[1])
    print(f"work dir: {info['work']}\nconfig:   {info['config']}")
