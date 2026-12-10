"""Pin down PARalyzer 1.5 behaviours the workflow design relies on (Phase 2.2).

* conversions are taken from the SAM ``MD`` tag, not from the 2bit genome:
  without MD no cluster is called, and N-masking a converted base in the 2bit
  changes nothing -> masking has to edit the alignments (or the statistics);
* clusters that end exactly at the end of a short contig are called, so the
  mature small-RNA contigs need no N padding (padding only leaks an ``N`` into
  the first base of the reported sequence);
* soft-clipped reads are mis-counted, hard-clipped ones are not (bowtie2
  ``--local`` output must be hard-clipped before PARalyzer, Phase 3).

Run with:  pytest -m integration tests/test_paralyzer_behaviour.py
"""

import csv
import os
import random
import re
import subprocess

import pytest

from conftest import have_tools
from synthetic import write_fasta
from clips4u.paralyzer import render_ini

pytestmark = [pytest.mark.integration,
              pytest.mark.skipif(not have_tools("bowtie", "bowtie-build", "samtools", "faToTwoBit", "PARalyzer"),
                                 reason="bowtie/samtools/faToTwoBit/PARalyzer not on PATH")]

CFG = dict(BANDWIDTH=3, CONVERSION="T>C", MINIMUM_READ_COUNT_PER_GROUP=5, MINIMUM_READ_COUNT_PER_CLUSTER=2,
           MINIMUM_READ_COUNT_FOR_KDE=3, MINIMUM_CLUSTER_SIZE=11, MINIMUM_CONVERSION_LOCATIONS_FOR_CLUSTER=2,
           MINIMUM_CONVERSION_COUNT_FOR_CLUSTER=2, MINIMUM_READ_COUNT_FOR_CLUSTER_INCLUSION=1,
           MINIMUM_READ_LENGTH=15, MAXIMUM_NUMBER_OF_NON_CONVERSION_MISMATCHES=1,
           signal_extension="EXTEND_BY_READ", use_pcr_duplicates=False)


@pytest.fixture(scope="module")
def probe(tmp_path_factory):
    d = tmp_path_factory.mktemp("paralyzer_probe")
    rng = random.Random(7)
    rand = lambda n, alpha="ACGT": "".join(rng.choice(alpha) for _ in range(n))  # noqa: E731
    chr1 = list(rand(3000))
    for c in (600, 1500, 2400):
        chr1[c - 25:c + 25] = rand(50, "ACGTTT")
    chr1 = "".join(chr1)
    ctg = rand(70, "ACGTTT") + "CCA"  # a 'mature tRNA' contig without padding
    genome = {"chr1": chr1, "ctg": ctg}
    write_fasta(d / "ref.fa", genome)

    def one_conversion(seg, start, preferred):
        idx = [j for j, b in enumerate(seg) if b == "T" and start + j in preferred] or \
              [j for j, b in enumerate(seg) if b == "T"]
        if idx and rng.random() < 0.9:
            seg[rng.choice(idx)] = "C"
        return "".join(seg)

    reads, site_b = [], None
    for tag, centre in (("A", 600), ("B", 1500), ("C", 2400)):
        preferred = set([i for i in range(centre - 10, centre + 10) if chr1[i] == "T"][:2])
        if tag == "B":
            site_b = sorted(preferred)
        for i in range(40):
            start = centre - 15 + rng.randint(-8, 8)
            reads.append((f"{tag}{i}-1", one_conversion(list(chr1[start:start + 30]), start, preferred)))
    for i in range(30):  # reads ending exactly at the contig's 3' CCA
        length = rng.randint(22, 32)
        reads.append((f"E{i}-1", one_conversion(list(ctg[-length:]), len(ctg) - length, set())))
    with open(d / "reads.fa", "w") as fh:
        fh.writelines(f">{n}\n{s}\n" for n, s in reads)

    sh = lambda cmd: subprocess.run(cmd, shell=True, check=True, cwd=d, capture_output=True)  # noqa: E731
    sh("bowtie-build -q ref.fa bwt && bowtie -v 1 -m 10 --best --strata -S -x bwt -f reads.fa 2>/dev/null "
       "| samtools view -h -F 4 - | samtools sort -O sam -o aligned.sam - && faToTwoBit ref.fa ref.2bit")
    masked = dict(genome, chr1="".join("N" if i in site_b else b for i, b in enumerate(chr1)))
    write_fasta(d / "masked.fa", masked)
    sh("faToTwoBit masked.fa masked.2bit")
    return {"dir": d, "genome": genome, "site_b": site_b}


def run_paralyzer(d, label, sam, twobit):
    ini = d / f"{label}.ini"
    ini.write_text(render_ini(CFG, sam=str(d / sam), genome_2bit=str(d / twobit), out_prefix=str(d / label)))
    subprocess.run(["PARalyzer", "2G", str(ini)], check=True, cwd=d, capture_output=True)
    return list(csv.DictReader(open(d / f"{label}.clusters")))


def edit_sam(src, dst, fn):
    with open(src) as fin, open(dst, "w") as out:
        for line in fin:
            out.write(line if line.startswith("@") else fn(line.rstrip("\n").split("\t")) + "\n")


def by_site(clusters):
    return {(c["Chromosome"], int(c["ClusterStart"]) // 100): c for c in clusters}


def test_contig_end_cluster_without_padding(probe):
    clusters = run_paralyzer(probe["dir"], "plain", "aligned.sam", "ref.2bit")
    ctg = [c for c in clusters if c["Chromosome"] == "ctg"]
    assert ctg, clusters
    assert int(ctg[0]["ClusterEnd"]) == len(probe["genome"]["ctg"])
    assert ctg[0]["ClusterSequence"].endswith("CCA") and "N" not in ctg[0]["ClusterSequence"]
    assert {c["Chromosome"] for c in clusters} == {"chr1", "ctg"} and len(clusters) == 4


def test_conversions_come_from_md_tag(probe):
    d = probe["dir"]
    edit_sam(d / "aligned.sam", d / "nomd.sam", lambda f: "\t".join(x for x in f if not x.startswith("MD:Z:")))
    assert run_paralyzer(d, "nomd", "nomd.sam", "ref.2bit") == []


def test_n_masking_the_2bit_has_no_effect(probe):
    d = probe["dir"]
    plain = by_site(run_paralyzer(d, "plain2", "aligned.sam", "ref.2bit"))
    masked = by_site(run_paralyzer(d, "masked", "aligned.sam", "masked.2bit"))
    assert plain.keys() == masked.keys()
    for k in plain:
        assert plain[k]["ConversionEventCount"] == masked[k]["ConversionEventCount"]
        assert plain[k]["ClusterSequence"] == masked[k]["ClusterSequence"]


def _clip(fields, op):
    # first 3 bases of site-C forward reads become 'adapter'
    if fields[0].startswith("C") and fields[5] == "30M" and fields[1] == "0":
        fields[3] = str(int(fields[3]) + 3)
        if op == "S":
            fields[5], fields[9] = "3S27M", "GGG" + fields[9][3:]
        else:
            fields[5], fields[9], fields[10] = "3H27M", fields[9][3:], fields[10][3:]
        fields = [x for x in fields if not re.match(r"(MD:Z|NM:i):", x)]
    return "\t".join(fields)


def test_soft_clips_are_miscounted_hard_clips_are_not(probe):
    d = probe["dir"]
    plain = by_site(run_paralyzer(d, "plain3", "aligned.sam", "ref.2bit"))
    counts = {}
    for op in "SH":
        edit_sam(d / "aligned.sam", d / f"clip{op}.raw.sam", lambda f, op=op: _clip(f, op))
        subprocess.run(f"samtools calmd -S clip{op}.raw.sam ref.fa > clip{op}.sam", shell=True, check=True,
                       cwd=d, capture_output=True)
        c = by_site(run_paralyzer(d, f"clip{op}", f"clip{op}.sam", "ref.2bit")).get(("chr1", 23))
        counts[op] = int(c["ConversionEventCount"]) if c else 0
    full = int(plain[("chr1", 23)]["ConversionEventCount"])
    assert counts["H"] >= 0.8 * full
    assert counts["S"] < 0.6 * full, (counts, full)
