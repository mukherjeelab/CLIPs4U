"""Alignment selection after the aligner (Phase 3): soft clips, gaps, mismatches, conversions, multimappers."""

from collections import Counter

import pysam
import pytest

import select_alignments as sa
from clips4u.alnselect import Policy, evaluate, grouped, mismatch_bases, pick, select, to_hard_clips

HEADER = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 1000},
                                                                     {"SN": "c2", "LN": 1000},
                                                                     {"SN": "ext_tRNA-X", "LN": 1000}]})


def seg(name="r", seq="ACGTACGTACGTACGTACGT", cigar="20M", md="20", pos=100, ref="c1", flag=0, nm=None):
    a = pysam.AlignedSegment(HEADER)
    a.query_name = name
    a.query_sequence = seq
    a.flag = flag
    a.reference_name = ref
    a.reference_start = pos
    a.mapping_quality = 255
    a.cigarstring = cigar
    a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    if md is not None:
        a.set_tag("MD", md)
    if nm is not None:
        a.set_tag("NM", nm)
    return a


def unmapped(name="r"):
    a = pysam.AlignedSegment(HEADER)
    a.query_name, a.query_sequence, a.flag = name, "ACGT" * 5, 4
    return a


def test_mismatch_bases_from_md_with_clips_and_indels():
    # read ACGTTCGTAC... : position 4 ref A -> read T
    assert mismatch_bases(seg(seq="ACGTTCGTACGTACGTACGT", md="4A15")) == [("A", "T")]
    # soft clip of 2: MD covers aligned bases only
    assert mismatch_bases(seg(seq="GGACGTTCGTACGTACGTAC", cigar="2S18M", md="4A13")) == [("A", "T")]
    # deletion in the reference (^G) and an insertion in the read
    r = seg(seq="ACGTACGTACCGTACGTACG", cigar="10M1I5M1D4M", md="15^G2T1")
    assert mismatch_bases(r) == [("T", "C")]  # read pos 18
    with pytest.raises(ValueError):
        mismatch_bases(seg(md=None))


def test_to_hard_clips_keeps_md_valid():
    r = seg(seq="GGACGTTCGTACGTACGTAT", cigar="2S16M2S", md="4A11")
    assert to_hard_clips(r)
    assert r.cigarstring == "2H16M2H" and r.query_sequence == "ACGTTCGTACGTACGT"
    assert len(r.query_qualities) == 16
    assert mismatch_bases(r) == [("A", "T")]
    assert not to_hard_clips(seg())
    r = seg(seq="GGACGTACGTACGTACGTAC", cigar="3H2S18M", md="18")
    to_hard_clips(r)
    assert r.cigarstring == "5H18M"


def test_soft_clips_rejected_by_default_and_hard_clipped_on_request():
    r = seg(seq="GGACGTACGTACGTACGTAC", cigar="2S18M", md="18")
    assert evaluate(r, Policy()) == (None, "soft_clip")
    key, note = evaluate(r, Policy(soft_clips="hard_clip"))
    assert key == (0, 0) and note == "hard_clipped" and r.cigarstring == "2H18M"
    # clipping below the minimum aligned length
    short = seg(seq="GGGGGGACGTACGTACGTAC", cigar="8S12M", md="12")
    assert evaluate(short, Policy(soft_clips="hard_clip")) == (None, "too_short")
    with pytest.raises(ValueError):
        Policy(soft_clips="keep")


def test_indels_and_mismatch_limit():
    assert evaluate(seg(cigar="10M1D10M", md="10^A10"), Policy()) == (None, "indel")
    assert evaluate(seg(cigar="10M1D10M", md="10^A10"), Policy(allow_indels=True))[0] == (0, 0)
    two = seg(seq="TCGTACGTACGTACGTACGA", md="0A18T0")
    assert evaluate(two, Policy()) == (None, "mismatches")
    assert evaluate(two, Policy(max_mismatches=2))[0] == (2, 0)


def test_conversion_aware_counting_is_strand_specific():
    # + strand: ref T -> read C is a conversion; ref C -> read T is not
    plus = seg(seq="ACGCACGCACGTACGTACGT", md="3T3T12")
    assert evaluate(plus, Policy(max_mismatches=0)) == (None, "mismatches")
    assert evaluate(plus, Policy(max_mismatches=0, conversion="T>C", max_conversions=2))[0] == (0, 2)
    assert evaluate(plus, Policy(max_mismatches=0, conversion="T>C", max_conversions=1)) == (None, "conversions")
    # the same mismatches on a - strand read are not T>C in read orientation (that would be A>G)
    minus = seg(seq="ACGCACGCACGTACGTACGT", md="3T3T12", flag=16)
    assert evaluate(minus, Policy(max_mismatches=1, conversion="T>C", max_conversions=2)) == (None, "mismatches")
    minus_conv = seg(seq="ACGGACGTACGTACGTACGT", md="3A16", flag=16)  # ref A -> read G
    assert evaluate(minus_conv, Policy(max_mismatches=0, conversion="T>C", max_conversions=1))[0] == (0, 1)


def test_select_best_stratum_multimappers_and_reproducible_choice():
    st = Counter()
    exact = [seg(pos=p) for p in (100, 300, 500)]
    one_mm = seg(seq="ACGTTCGTACGTACGTACGT", md="4A15", pos=700)
    keep = select(exact + [one_mm], Policy(), st)
    assert keep.reference_start in (100, 300, 500) and keep.get_tag("NH") == 3
    assert keep.mapping_quality == 1  # STAR convention (PCLIPtools keeps MAPQ >= 55)
    assert not keep.is_secondary
    again = select([seg(pos=p) for p in (100, 300, 500)] + [one_mm], Policy(), Counter())
    assert again.reference_start == keep.reference_start  # same read name -> same choice
    assert keep.reference_start == (100, 300, 500)[pick("r", 3)]
    # too many best hits
    assert select([seg(pos=p) for p in range(0, 220, 20)], Policy(max_multimappers=10), st) is None
    assert st["suppressed_multimapper"] == 1
    # the aligner's report limit was reached: hit list possibly incomplete
    assert select([seg(pos=p) for p in (0, 50, 100)], Policy(max_multimappers=10, report_limit=3), st) is None
    assert st["suppressed_multimapper"] == 2
    # a unique best hit beats more distant hits; mismatched-only reads in a lower stratum
    best = select([one_mm, seg(pos=900)], Policy(), Counter())
    assert best.reference_start == 900 and best.get_tag("NH") == 1
    assert best.mapping_quality == 255


def test_select_counts_unaligned_and_rejected():
    st = Counter()
    assert select([unmapped()], Policy(), st) is None
    assert select([seg(seq="GGACGTACGTACGTACGTAC", cigar="2S18M", md="18")], Policy(), st) is None
    assert st["reads"] == 2 and st["unaligned"] == 1 and st["rejected_soft_clip"] == 1


def test_grouped_by_read_name_skips_supplementary():
    recs = [seg("a"), seg("a", pos=200, flag=256), seg("b"), seg("b", flag=2048), seg("c")]
    assert [[r.query_name for r in g] for g in grouped(recs)] == [["a", "a"], ["b"], ["c"]]


def test_script_end_to_end(tmp_path):
    sam = tmp_path / "in.sam"
    with pysam.AlignmentFile(str(sam), "wh", header=HEADER) as out:
        for r in [seg("u1"), seg("m1", pos=10), seg("m1", pos=60, flag=256),
                  seg("clip", seq="GGACGTACGTACGTACGTAC", cigar="2S18M", md="18"), unmapped("x")]:
            out.write(r)
    outp, stats = tmp_path / "out.sam", tmp_path / "s.tsv"
    assert sa.main(["--input", str(sam), "--output", str(outp), "--stats", str(stats)]) == 0
    kept = {r.query_name: r for r in pysam.AlignmentFile(str(outp))}
    assert set(kept) == {"u1", "m1"} and kept["m1"].get_tag("NH") == 2
    assert kept["m1"].mapping_quality == 3 and kept["u1"].mapping_quality == 255
    st = dict(line.split("\t") for line in stats.read_text().splitlines())
    assert st["reads"] == "4"
    assert st["aligned"] == "2" and st["rejected_soft_clip"] == "1" and st["unaligned"] == "1"
    assert sa.main(["--input", str(sam), "--output", str(outp), "--stats", str(stats),
                    "--soft-clips", "hard_clip", "--min-aligned-length", "15"]) == 0
    clip = [r for r in pysam.AlignmentFile(str(outp)) if r.query_name == "clip"][0]
    assert clip.cigarstring == "2H18M" and clip.query_sequence == "ACGTACGTACGTACGTAC"


@pytest.mark.parametrize("cigar,seq_len,expect_cigar,expect_seq", [
    ("2S18M", 20, "2H18M", (2, 20)),
    ("18M2S", 20, "18M2H", (0, 18)),
    ("1H2S15M3S1H", 20, "3H15M4H", (2, 17)),
])
def test_hard_clip_shapes(cigar, seq_len, expect_cigar, expect_seq):
    seq = "ACGTGCATGCAAGTCCGTAA"[:seq_len]
    r = seg(seq=seq, cigar=cigar, md=None)
    to_hard_clips(r)
    assert r.cigarstring == expect_cigar and r.query_sequence == seq[expect_seq[0]:expect_seq[1]]


def test_full_best_first_list_with_complete_best_stratum_is_kept():
    # 21 hits requested and returned; the best (0 mismatches) is unique, the worst listed have 2
    # mismatches -> no unlisted hit can be as good: keep (bowtie --best ordering)
    hits = [seg(pos=100)] + [seg(seq="TCGTACGTACGTACGTACGA", md="0A18T0", pos=200 + 20 * i) for i in range(20)]
    pol = dict(max_mismatches=2, max_multimappers=10, report_limit=21)
    assert select(hits, Policy(**pol), Counter()) is None  # not best-first: conservative
    keep = select(hits, Policy(**pol, best_first=True), Counter())
    assert keep is not None and keep.reference_start == 100
    # all listed hits in the best stratum: unlisted ones may tie -> suppressed
    same = [seg(pos=100 + 20 * i) for i in range(21)]
    assert select(same, Policy(**pol, best_first=True), Counter()) is None
    # conversion-aware: best key (1 other, 0 conv); a key (0, c<=K) hit could be unlisted at t_max=2
    # when K >= 2 -> conservative; with K = 0 the list is complete
    one = seg(seq="ACGTTCGTACGTACGTACGT", md="4A15", pos=100)
    rest = [seg(seq="TCGTACGTACGTACGTACGA", md="0A18T0", pos=200 + 20 * i) for i in range(20)]
    aware = dict(max_mismatches=2, max_multimappers=10, report_limit=21, best_first=True, conversion="T>C")
    assert select([one] + rest, Policy(**aware, max_conversions=2), Counter()) is None
    assert select([one] + rest, Policy(**aware, max_conversions=0), Counter()) is not None


def test_length_budget():
    from clips4u.alnselect import budget_for, parse_length_budget
    b = parse_length_budget("20:2,15:0,26:3")
    assert b == ((15, 0), (20, 2), (26, 3))
    assert budget_for(14, b) == 0 and budget_for(19, b) == 0 and budget_for(20, b) == 2 and budget_for(40, b) == 3
    assert budget_for(18, ()) is None
    short_mm = seg(seq="ACGTTCGTACGTACGTAC", md="4A13", cigar="18M")
    st = Counter()
    assert select([short_mm], Policy(length_budget=b), st) is None and st["rejected_length_budget"] == 1
    assert select([seg(seq="ACGTTCGTACGTACGTACGT", md="4A15")], Policy(length_budget=b), Counter()) is not None
    assert select([seg(seq="ACGTACGTACGTACGTAC", md="18", cigar="18M")], Policy(length_budget=b), Counter())


def test_prefer_contigs():
    # 15 identical genomic copies + 1 contig hit in the best stratum: suppressed without preference,
    # assigned to the contig with it (genomic copies do not count as multimappers)
    hits = [seg(pos=100 + 20 * i) for i in range(15)] + [seg(ref="ext_tRNA-X", pos=5)]
    pol = dict(max_mismatches=1, max_multimappers=10, report_limit=101, best_first=True)
    assert select(hits, Policy(**pol), Counter()) is None
    st = Counter()
    keep = select(hits, Policy(**pol, prefer_prefix="ext_"), st)
    assert keep.reference_name == "ext_tRNA-X" and keep.get_tag("NH") == 1 and st["assigned_to_contig"] == 1
    assert keep.mapping_quality == 255  # unique on the contig
    # a contig hit outside the best stratum does not win (pre-tRNA read matching only the genomic locus)
    pre = [seg(pos=100), seg(seq="ACGTTCGTACGTACGTACGT", md="4A15", ref="ext_tRNA-X", pos=5)]
    assert select(pre, Policy(**pol, prefer_prefix="ext_"), Counter()).reference_name == "c1"
    # full best-first list (101 hits, all tied): contig hit listed, unlisted hits can only tie -> kept
    full = [seg(pos=100 + 5 * i) for i in range(100)] + [seg(ref="ext_tRNA-X", pos=5)]
    assert select(full, Policy(**pol, prefer_prefix="ext_"), Counter()).reference_name == "ext_tRNA-X"
    # ... but not when the aligner does not list best-first (an unlisted hit could be better)
    assert select(full, Policy(**{**pol, "best_first": False}, prefer_prefix="ext_"), Counter()) is None
    # conversion-aware: listed best (1 other, 0 conv) on the contig; an unlisted (0, 2) hit is possible
    # when t_max = 1 < o - 1 + K + 1 -> conservative
    one = seg(seq="ACGTTCGTACGTACGTACGT", md="4A15", ref="ext_tRNA-X", pos=5)
    rest = [seg(seq="ACGTTCGTACGTACGTACGT", md="4A15", pos=100 + 5 * i) for i in range(100)]
    aware = dict(pol, conversion="T>C", max_conversions=2, prefer_prefix="ext_")
    assert select([one] + rest, Policy(**aware), Counter()) is None


def test_prefer_contigs_slack():
    # ncRNA read: exact genomic pseudo-copy + contig hit with 1 mismatch
    hits = [seg(pos=100), seg(seq="ACGTTCGTACGTACGTACGT", md="4A15", ref="ext_tRNA-X", pos=5)]
    pol = dict(max_mismatches=1, report_limit=101, best_first=True, prefer_prefix="ext_")
    assert select(hits, Policy(**pol), Counter()).reference_name == "c1"
    st = Counter()
    keep = select(hits, Policy(**pol, prefer_slack=1), st)
    assert keep.reference_name == "ext_tRNA-X" and keep.get_tag("NH") == 1 and st["assigned_to_contig_slack"] == 1
    # two mismatches more: no switch with slack 1
    two = [seg(pos=100), seg(seq="ACGTTCGTACGTACGTACGT", md="4A14A0", ref="ext_tRNA-X", pos=5)]
    assert select(two, Policy(**{**pol, "max_mismatches": 2}, prefer_slack=1), Counter()).reference_name == "c1"
    # truncated list whose worst hit is in the contig stratum: other contig hits may be unlisted -> no switch,
    # the genomic best stratum (complete: worst listed hit has more mismatches) is used
    mm = "ACGTTCGTACGTACGTACGT"
    trunc = [seg(pos=100)] + [seg(seq=mm, md="4A15", pos=200 + 5 * i) for i in range(99)] + \
        [seg(seq=mm, md="4A15", ref="ext_tRNA-X", pos=5)]
    assert select(trunc, Policy(**pol, prefer_slack=1), Counter()).reference_name == "c1"
    # length budget "15:0,21:1": a 20 nt read may have no mismatch -
    # the 1-mismatch contig hit would exceed the budget -> the read stays on its exact genomic hit
    st = Counter()
    keep = select(hits, Policy(**pol, prefer_slack=1, length_budget=((15, 0), (21, 1))), st)
    assert keep is not None and keep.reference_name == "c1" and st["assigned_to_contig_slack"] == 0


def test_text_record_matches_pysam():
    from clips4u.alnselect import TextRecord
    a = seg("t", seq="ACGTTCGTACGTACGTACGT", md="4A15", flag=16, nm=1)
    t = TextRecord.parse(a.to_string())
    assert t is not None and t.is_reverse and not t.is_unmapped and t.query_alignment_length == 20
    assert mismatch_bases(t) == mismatch_bases(a) and evaluate(t, Policy(conversion="T>C", max_conversions=1)) \
        == evaluate(a, Policy(conversion="T>C", max_conversions=1))
    assert TextRecord.parse(seg(seq="GGACGTACGTACGTACGTAC", cigar="2S18M", md="18").to_string()) is None
    assert TextRecord.parse(unmapped().to_string()).is_unmapped
    t.flag |= 256
    t.set_tag("NH", 3, "i")
    s = t.to_segment(HEADER)
    assert s.flag & 256 and s.get_tag("NH") == 3 and s.get_tag("NM") == 1


def test_script_threads_give_identical_output(tmp_path):
    sam = tmp_path / "in.sam"
    rows = []
    for i in range(300):
        n = f"r{i}"
        rows += [seg(n, pos=10 + i), seg(n, seq="ACGTTCGTACGTACGTACGT", md="4A15", pos=500 + i, flag=16)]
        if i % 3 == 0:
            rows.append(seg(n, ref="ext_tRNA-X", pos=i))
        if i % 7 == 0:
            rows.append(seg(n, seq="GGACGTACGTACGTACGTAC", cigar="2S18M", md="18", pos=700))
        if i % 11 == 0:
            rows = rows[:-2] + [unmapped(n)]
    with pysam.AlignmentFile(str(sam), "wh", header=HEADER) as out:
        for r in rows:
            out.write(r)
    res = {}
    for threads in ("1", "3"):
        o, st = tmp_path / f"o{threads}.sam", tmp_path / f"s{threads}.tsv"
        assert sa.main(["--input", str(sam), "--output", str(o), "--stats", str(st), "--threads", threads,
                        "--batch-size", "17", "--soft-clips", "hard_clip", "--prefer-prefix", "ext_",
                        "--conversion", "T>C", "--max-conversions", "1"]) == 0
        res[threads] = (o.read_text(), st.read_text())
    assert res["1"] == res["3"] and "ext_tRNA-X" in res["1"][0]


def test_mapq_for():
    from clips4u.alnselect import mapq_for
    assert [mapq_for(n) for n in (1, 2, 3, 4, 5, 10)] == [255, 3, 1, 1, 0, 0]
