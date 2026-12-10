"""Masking of false-positive conversion sites (Phase 2.5)."""

import json
import random
import subprocess

import pysam
import pytest

import build_modification_sites as bms
import build_snp_sites as bss
import filter_alignments as mc
from clips4u import convmask
from conftest import have_tools
from synthetic import revcomp, write_fasta

VCF = """##fileformat=VCFv4.1
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t10\trs1\tT\tC\t.\t.\t.
1\t20\trs2\tA\tG\t.\t.\t.
1\t30\trs3\tC\tT\t.\t.\t.
1\t40\trs4\tT\tA,C\t.\t.\t.
1\t50\trs5\tTA\tCA\t.\t.\t.
MT\t5\trs6\tG\tA\t.\t.\t.
7\t5\trs7\tT\tC\t.\t.\t.
"""


def test_vcf_conversion_sites():
    name_map = {"1": "chr1", "MT": "chrM"}
    got = list(convmask.vcf_conversion_sites(VCF.splitlines(), "T>C", name_map, "snp:x"))
    assert got == [("chr1", 9, "+", "snp:x"), ("chr1", 19, "-", "snp:x"), ("chr1", 39, "+", "snp:x")]
    ga = list(convmask.vcf_conversion_sites(VCF.splitlines(), "G>A", name_map))
    assert ga == [("chr1", 29, "-", "snp"), ("chrM", 4, "+", "snp")]


def test_build_snp_sites_cli(tmp_path):
    vcf = tmp_path / "a.vcf"
    vcf.write_text(VCF)
    fai = tmp_path / "g.fa.fai"
    fai.write_text("chr1\t100\t6\t60\t61\nchrM\t50\t200\t60\t61\n")
    alias = tmp_path / "alias.txt"
    alias.write_text("# sequenceName\talias names\nchr1\t1\tCM000663.2\nchrM\tMT\tJ01415.2\n")
    out = tmp_path / "snp.bed.gz"
    assert bss.main(["--vcf", str(vcf), "--fai", str(fai), "--alias", str(alias), "--label", "snp:dbSNP",
                     "--output", str(out)]) == 0
    rows = [r.split("\t") for r in pysam.TabixFile(str(out)).fetch("chr1")]
    assert [(r[1], r[5]) for r in rows] == [("9", "+"), ("19", "-"), ("39", "+")]


def test_mask_lookup_and_labels(tmp_path):
    m = convmask.Mask.from_rows([("c", 5, 7, "a", "+"), ("c", 6, 7, "b", "+"), ("c", 9, 10, "x", "-")])
    assert m.hits("c", "+", 0, 100) == [(5, "a"), (6, "a")]  # first label wins
    assert m.hits("c", "-", 0, 9) == [] and m.hits("c", "-", 9, 10) == [(9, "x")]
    assert len(m) == 3
    bed = tmp_path / "m.bed"
    bed.write_text("c\t1\t2\tctrl\nc\t3\t4\tmod:Y:observed\t0\t+\tU\nc\t4\t5\tmod:m1A:observed\t0\t+\tA\n")
    m2 = convmask.Mask.from_bed(str(bed), parent="U")
    assert m2.hits("c", "+", 0, 10) == [(1, "ctrl"), (3, "mod:Y:observed")] and m2.hits("c", "-", 0, 10) == [(1, "ctrl")]


@pytest.mark.parametrize("refs,reads,md", [
    ("ACGT", "ACGT", "4"),
    ("ACGT", "ACCT", "2G1"),
    ("ACGTA", ["A", "C", None, None, "A"], "2^GT1"),
    ("ACGTAC", ["A", None, "T", "T", "A", "C"], "1^C0G3"),
    ("AC", "TC", "0A1"),
])
def test_md_from_pairs(refs, reads, md):
    assert convmask.md_from_pairs(list(refs), list(reads)) == md


@pytest.mark.skipif(not have_tools("samtools"), reason="samtools not on PATH")
def test_revert_matches_samtools_calmd(tmp_path):
    """Random reads with mismatches, insertions, deletions and soft clips: after reverting masked
    conversions our MD/NM equal those recomputed by samtools calmd."""
    rng = random.Random(3)
    ref = "".join(rng.choice("ACGT") for _ in range(400))
    fa = write_fasta(tmp_path / "ref.fa", {"c": ref})
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "c", "LN": len(ref)}]}
    raw = tmp_path / "raw.sam"
    with pysam.AlignmentFile(str(raw), "w", header=header) as out:
        for i in range(300):
            pos = rng.randint(5, 340)
            reverse = rng.random() < 0.5
            ops, seq, r = [], [], pos
            if rng.random() < 0.2:
                ops.append((4, 2))
                seq += ["G", "G"]
            for _ in range(rng.randint(3, 6)):
                kind = rng.random()
                if ops and ops[-1][0] in (1, 2):
                    kind = 0.0  # aligners never emit adjacent indel operations
                if kind < 0.75:
                    n = rng.randint(3, 8)
                    for k in range(n):
                        b = ref[r + k]
                        if rng.random() < 0.3:  # conversions and other mismatches
                            b = {"T": "C", "A": "G"}.get(b, b) if rng.random() < 0.7 else rng.choice("ACGT")
                        seq.append(b)
                    ops.append((0, n))
                    r += n
                elif kind < 0.88:
                    ops.append((2, rng.randint(1, 2)))
                    r += ops[-1][1]
                else:
                    ops.append((1, 1))
                    seq.append(rng.choice("ACGT"))
            if ops[-1][0] != 0:
                ops.append((0, 2))
                seq += list(ref[r:r + 2])
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.reference_id, a.reference_start = f"r{i}", 0, pos
            a.flag = 16 if reverse else 0
            a.cigartuples, a.query_sequence = ops, "".join(seq)
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.mapping_quality = 255
            out.write(a)
    calmd = tmp_path / "md.sam"
    subprocess.run(f"samtools calmd -S {raw} {fa} > {calmd}", shell=True, check=True, capture_output=True)
    # mask every reference T (+) and A (-) position
    mask = convmask.Mask.from_rows([("c", i, i + 1, "m", "+") for i, b in enumerate(ref) if b == "T"]
                                   + [("c", i, i + 1, "m", "-") for i, b in enumerate(ref) if b == "A"])
    edited = tmp_path / "edited.sam"
    n_changed = 0
    with pysam.AlignmentFile(str(calmd)) as fin, pysam.AlignmentFile(str(edited), "w", template=fin) as fout:
        for read in fin:
            n_changed += bool(convmask.revert_conversions(read, mask, "T>C"))
            fout.write(read)
    assert n_changed > 50
    check = tmp_path / "check.sam"
    subprocess.run(f"samtools calmd -S {edited} {fa} > {check}", shell=True, check=True, capture_output=True)
    ours = {r.query_name: r for r in pysam.AlignmentFile(str(edited))}
    for r in pysam.AlignmentFile(str(check)):
        o = ours[r.query_name]
        assert o.get_tag("MD") == r.get_tag("MD"), (r.query_name, r.cigarstring)
        assert o.get_tag("NM") == r.get_tag("NM")
        # no conversion is left at a masked position
        for q, p, rb in o.get_aligned_pairs(matches_only=True, with_seq=True):
            b = o.query_sequence[q]
            assert not (not o.is_reverse and rb.upper() == "T" and b == "C")
            assert not (o.is_reverse and rb.upper() == "A" and b == "G")


CODES = {  # MODOMICS API format: {id: record}
    "1": {"new_abbrev": "P", "short_name": "Y", "reference_moiety": ["U"]},
    "2": {"new_abbrev": "P", "short_name": "pY", "reference_moiety": ["U"]},
    "3": {"new_abbrev": "D", "short_name": "D", "reference_moiety": ["U"]},
    "4": {"new_abbrev": "\"", "short_name": "m1A", "reference_moiety": ["A"]},
    "5": {"new_abbrev": "#", "short_name": "Gm", "reference_moiety": ["G"]},
}


def test_modification_codes_and_decoding():
    codes = convmask.modification_codes(CODES)
    assert codes["P"] == ("Y", "U") and codes["#"] == ("Gm", "G")
    assert convmask.decode_modomics("AP#?", codes) == [("A", None), ("U", "Y"), ("G", "Gm"), (None, None)]


def test_trna_modification_mapping_and_genomic_projection():
    codes = convmask.modification_codes(CODES)
    mature = "GCATTCGATTAGCTCAAGTGGTAGAGCATTCGACTGAAGATCGAGGTCCCGGGTTCGATTCCCGGATGCGAACCA"
    # MODOMICS-like record: D at 15/16 (0-based 14,15 -> 'TT'? use real U positions), Y at 54
    seq = list(mature.replace("T", "U"))
    ups = [i for i, b in enumerate(seq) if b == "U"]
    seq[ups[2]], seq[ups[5]] = "D", "P"
    seq[0] = "#"  # Gm on a G
    rec = {"seq": "".join(seq), "subtype": "Ala", "anticodon": "UGC"}
    contigs = [("ext_tRNA-Ala-TGC-1", "Ala", "TGC", mature), ("ext_tRNA-Cys-GCA-1", "Cys", "GCA", mature)]
    sites = list(convmask.trna_modification_sites(contigs, [rec], codes))
    got = {(c, p, parent, mod, status) for c, p, parent, mod, status, _ in sites}
    assert got == {("ext_tRNA-Ala-TGC-1", ups[2], "U", "D", "observed"),
                   ("ext_tRNA-Ala-TGC-1", ups[5], "U", "Y", "observed"),
                   ("ext_tRNA-Ala-TGC-1", 0, "G", "Gm", "observed")}  # no Cys record -> no sites
    # mature -> genome: minus-strand gene with an intron
    blocks = [(100, 110), (120, 130)]
    assert convmask.mature_to_genomic(0, "tRNA-Tyr-GTA-1-1", blocks, "-", 23) == 129
    assert convmask.mature_to_genomic(10, "tRNA-Tyr-GTA-1-1", blocks, "-", 23) == 109
    assert convmask.mature_to_genomic(20, "tRNA-Tyr-GTA-1-1", blocks, "-", 23) is None  # CCA
    assert convmask.mature_to_genomic(0, "tRNA-His-GTG-1-1", [(5, 15)], "+", 14) is None  # G-1
    assert convmask.mature_to_genomic(1, "tRNA-His-GTG-1-1", [(5, 15)], "+", 14) == 5


def test_build_modification_sites_cli(tmp_path):
    mature = "GCATTCGATTAGCTCAAGTGGTAGAGCATTCGACTGAAGATCGAGGTCCCGGGTTCGATTCCCGGATGCGAACCA"
    body = mature[:-3]
    contigs = tmp_path / "contigs.fa"
    contigs.write_text(f">ext_tRNA-Ala-TGC-1\n{mature}\n")
    copies = tmp_path / "copies.bed"
    copies.write_text(f"chr1\t1000\t{1000 + len(body)}\text_tRNA-Ala-TGC-1\tbody\t-\ttRNA-Ala-TGC-1-1\n")
    seq = list(mature.replace("T", "U"))
    seq[3] = "P"  # U at index 3
    trna = tmp_path / "trna.json"
    trna.write_text(json.dumps({"1": {"seq": "".join(seq), "subtype": "Ala", "anticodon": "UGC"}}))
    mods = tmp_path / "mods.json"
    mods.write_text(json.dumps(CODES))
    out, summary = tmp_path / "m.bed", tmp_path / "m.tsv"
    assert bms.main(["--modifications", str(mods), "--trna", str(trna), "--contigs", str(contigs),
                     "--copies", str(copies), "--output", str(out), "--summary", str(summary)]) == 0
    rows = [ln.split("\t") for ln in out.read_text().splitlines()]
    assert rows == [["chr1", str(1000 + len(body) - 1 - 3), str(1000 + len(body) - 3), "mod:Y:observed", "0", "-", "U"],
                    ["ext_tRNA-Ala-TGC-1", "3", "4", "mod:Y:observed", "0", "+", "U"]]
    assert "tRNA contigs with MODOMICS sites: 1 of 1" in summary.read_text()
    assert revcomp(body)[len(body) - 1 - 3] == "A"  # genomic minus-strand copy: T on the transcript


@pytest.mark.skipif(not have_tools("samtools"), reason="samtools not on PATH")
def test_mask_conversions_cli(tmp_path):
    ref = {"c": "AAAATTTTCCCCGGGGTTTTAAAA"}
    fa = write_fasta(tmp_path / "ref.fa", ref)
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "c", "LN": 24}]}
    raw = tmp_path / "raw.sam"
    with pysam.AlignmentFile(str(raw), "w", header=header) as out:
        for name, seq, flag in (("plus", "TTCTCCCCGG", 0), ("minus", "CCCCGGGGTTTTGAAA", 16)):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.reference_id, a.flag = name, 0, flag
            a.reference_start = 4 if name == "plus" else 8
            a.cigartuples, a.query_sequence = [(0, len(seq))], seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(a)
    sam = tmp_path / "in.sam"
    subprocess.run(f"samtools calmd -S {raw} {fa} > {sam}", shell=True, check=True, capture_output=True)
    snp = tmp_path / "snp.vcf"
    snp.write_text("#CHROM\tPOS\tID\tREF\tALT\n1\t7\t.\tT\tC\n")      # plus read: T>C at 0-based 6
    bed = tmp_path / "ctrl.bed"
    bed.write_text("c\t20\t21\tctrl\t0\t-\n")                          # minus read: A>G at 0-based 20
    fai = tmp_path / "ref.fa.fai"
    alias = tmp_path / "alias.txt"
    alias.write_text("c\t1\n")
    out, stats = tmp_path / "out.sam", tmp_path / "stats.tsv"
    assert mc.main(["--sam", str(sam), "--output", str(out), "--stats", str(stats), "--vcf", str(snp),
                    "--mask", str(bed), "--fai", str(fai), "--alias", str(alias)]) == 0
    reads = {r.query_name: r for r in pysam.AlignmentFile(str(out))}
    assert reads["plus"].query_sequence == "TTTTCCCCGG" and reads["plus"].get_tag("MD") == "10"
    assert reads["minus"].query_sequence == "CCCCGGGGTTTTAAAA" and reads["minus"].get_tag("MD") == "16"
    text = stats.read_text()
    assert "alignments_changed\t2" in text and "reverted:snp:user_vcf\t1" in text and "reverted:ctrl\t1" in text
