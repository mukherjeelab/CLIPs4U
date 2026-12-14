"""End-to-end runs of the workflow on a synthetic PAR-CLIP dataset.

These tests run the real tools (cutadapt, seqtk, fastx_toolkit, bowtie/STAR,
samtools, PARalyzer, faToTwoBit, FastQC) up to the conversion statistics.
The R based steps (annotation, report) are not covered here.

Run with:  pytest -m integration
"""

import csv
import json
import os
import subprocess
import sys

import pysam
import pytest
import yaml

from conftest import REPO, have_tools
from make_synthetic_project import make_project
from synthetic import revcomp
from test_workflow_dryrun import job_counts

SNAKEFILE = os.path.join(REPO, "workflow", "Snakefile")
CORE_TOOLS = ("cutadapt", "seqtk", "fastx_collapser", "fastx_trimmer", "samtools", "PARalyzer", "faToTwoBit", "fastqc")

pytestmark = pytest.mark.integration


def run(work, config, targets, *extra):
    cmd = [sys.executable, "-m", "snakemake", "--snakefile", SNAKEFILE, "--directory", work,
           "--cores", "4", *extra, *targets, "--configfile", config]
    return subprocess.run(cmd, capture_output=True, text=True)


def targets_for(samples):
    out = []
    for s in samples:
        out += [f"stats/{s}_groups_conv_stats.tsv", f"stats/{s}_clusters_conv_stats.tsv",
                f"qc/fastqc/{s}_fastqc.html"]
    return out


def check_outputs(info, work):
    genome = pysam.FastaFile(info["genome"])
    for sample in info["fastqs"]:
        clusters = list(csv.DictReader(open(os.path.join(work, "PARalyzer", f"{sample}.clusters"))))
        assert clusters, f"no clusters for {sample}"

        # every planted binding site is recovered on the right strand
        for chrom, centre, strand in info["sites"]:
            hits = [c for c in clusters if c["Chromosome"] == chrom and c["Strand"] == strand
                    and int(c["ClusterStart"]) - 40 <= centre <= int(c["ClusterEnd"]) + 40]
            assert hits, f"site {chrom}:{centre}{strand} not found in {sample}"

        # PARalyzer coordinates are 1-based inclusive
        for c in clusters:
            seq = genome.fetch(c["Chromosome"], int(c["ClusterStart"]) - 1, int(c["ClusterEnd"]))
            if c["Strand"] == "-":
                seq = revcomp(seq)
            assert seq == c["ClusterSequence"]

        stats = list(csv.DictReader(open(os.path.join(work, "stats", f"{sample}_clusters_conv_stats.tsv")),
                                    delimiter="\t"))
        assert len(stats) == len(clusters)
        for row in stats:
            # synthetic reads only carry T>C conversions
            assert int(row["NonT2CConversionCount"]) == 1  # 0 clamped to 1
            assert float(row["conversion_specificity"]) > 0.6

        groups = list(csv.DictReader(open(os.path.join(work, "stats", f"{sample}_groups_conv_stats.tsv")),
                                     delimiter="\t"))
        tc = sum(int(g["T_C"]) for g in groups)
        other = sum(int(g[k]) for g in groups for k in g if "_" in k and k[0] in "ACGT"
                    and not k.endswith(("match", "del")) and k != "T_C")
        assert tc > 0 and other == 0


@pytest.fixture(scope="module")
def bowtie_project(tmp_path_factory):
    if not have_tools(*CORE_TOOLS, "bowtie", "bowtie-build"):
        pytest.skip("bioinformatics tools not on PATH")
    info = make_project(str(tmp_path_factory.mktemp("synthetic")))
    res = run(info["work"], info["config"], targets_for(info["fastqs"]))
    assert res.returncode == 0, res.stderr[-5000:]
    return info


def test_bowtie_end_to_end(bowtie_project):
    check_outputs(bowtie_project, bowtie_project["work"])


def test_logs_needed_by_report_exist(bowtie_project):
    work = bowtie_project["work"]
    for sample in bowtie_project["fastqs"]:
        log = open(os.path.join(work, "logs", "cutadapt_r1", f"{sample}.log")).read()
        assert "Reads with adapters:" in log
        assert "reads processed" in open(os.path.join(work, "logs", "bowtie_ali", f"{sample}.err")).read()
        assert os.path.exists(os.path.join(work, "reads", f"{sample}_trimmed_collapsed.fa"))


def test_temporary_files_removed(bowtie_project):
    work = bowtie_project["work"]
    for sample in bowtie_project["fastqs"]:
        assert not os.path.exists(os.path.join(work, "reads", f"{sample}_trimmed1.fq.gz"))
        assert not os.path.exists(os.path.join(work, "ali", f"{sample}.aligned.mapped.sorted.sam"))
        assert not os.path.exists(os.path.join(work, "PARalyzer", f"{sample}_PARalyzer_Utilized.sam"))


def test_rerun_is_noop(bowtie_project):
    # regression: the old move_trimmed_files rule deleted its input, so every
    # invocation re-ran trimming and everything downstream
    info = bowtie_project
    res = run(info["work"], info["config"], targets_for(info["fastqs"]), "--dry-run")
    assert res.returncode == 0, res.stderr
    assert "Nothing to be done" in res.stdout + res.stderr


def test_resources_are_reused_by_other_projects(bowtie_project, tmp_path):
    info = bowtie_project
    work2 = tmp_path / "work2"
    work2.mkdir()
    os.symlink(info["fastqs"]["siteA"], work2 / "siteA.fq.gz")
    res = run(str(work2), info["config"], targets_for(["siteA"]), "--dry-run")
    assert res.returncode == 0, res.stderr
    counts = job_counts(res.stdout)
    assert counts.get("genome_alignment_bowtie") == 1
    for rule in ("bowtie_index", "faidx_genome", "genome_2bit", "link_user_genome"):
        assert rule not in counts, counts


@pytest.mark.skipif(not have_tools(*CORE_TOOLS, "STAR"), reason="STAR not on PATH")
def test_star_end_to_end(tmp_path):
    info = make_project(str(tmp_path), samples=("siteA",))
    cfg = yaml.safe_load(open(info["config"]))
    cfg.update({
        "aligner": "star",
        # tiny genome: small SA index; reads have no splice junctions
        "star_index_params": "--genomeSAindexNbases 6 --sjdbOverhang 31",
        "star_map_params": "--runMode alignReads --alignEndsType EndToEnd --outFilterMultimapNmax 1 "
                           "--outFilterMismatchNoverReadLmax 0.05 --outSAMattributes All --outSAMtype BAM Unsorted",
    })
    yaml.safe_dump(cfg, open(info["config"], "w"))
    res = run(info["work"], info["config"], targets_for(info["fastqs"]))
    assert res.returncode == 0, res.stderr[-5000:]
    assert os.path.exists(os.path.join(info["work"], "ali", "siteA.Log.final.out"))
    check_outputs(info, info["work"])


def _bowtie2_project(tmp_path, **cfg_kw):
    info = make_project(str(tmp_path), samples=("siteA",))
    cfg = yaml.safe_load(open(info["config"]))
    cfg.update({"aligner": "bowtie2", **cfg_kw})
    yaml.safe_dump(cfg, open(info["config"], "w"))
    res = run(info["work"], info["config"], targets_for(info["fastqs"]))
    assert res.returncode == 0, res.stderr[-5000:]
    return info


def _events(work, sample="siteA"):
    rows = list(csv.DictReader(open(os.path.join(work, "stats", f"{sample}_clusters_conv_stats.tsv")), delimiter="\t"))
    return sum(int(r["ConversionEventCount"]) for r in rows)


@pytest.mark.skipif(not have_tools(*CORE_TOOLS, "bowtie2", "bowtie2-build"), reason="bowtie2 not on PATH")
def test_bowtie2_end_to_end(tmp_path):
    info = _bowtie2_project(tmp_path)
    check_outputs(info, info["work"])
    st = dict(line.rstrip("\n").split("\t") for line in open(os.path.join(info["work"], "logs", "align_select",
                                                                          "siteA.tsv")))
    assert int(st["aligned"]) > 0 and int(st["rejected_soft_clip"]) == 0 and int(st["alignments_hard_clipped"]) == 0
    bam = pysam.AlignmentFile(os.path.join(info["work"], "PARalyzer", "siteA_PARalyzer_Utilized.bam"))
    assert all("S" not in r.cigarstring for r in bam)


@pytest.mark.skipif(not have_tools(*CORE_TOOLS, "bowtie2", "bowtie2-build"), reason="bowtie2 not on PATH")
def test_bowtie2_local_only_with_hard_clips(tmp_path):
    """Local alignment soft-clips ends; with soft_clipping: hard_clip PARalyzer only ever sees hard clips."""
    info = _bowtie2_project(tmp_path, bowtie2_map_params="--local -N 0 -L 10 -i S,1,0.5 -D 20 -R 3",
                            soft_clipping="hard_clip")
    work = info["work"]
    bam = pysam.AlignmentFile(os.path.join(work, "PARalyzer", "siteA_PARalyzer_Utilized.bam"))
    reads = list(bam)
    assert reads and all("S" not in r.cigarstring for r in reads)
    # mismatching read ends (terminal T>C included) are clipped in local mode: never more events than end-to-end
    e2e = _bowtie2_project(tmp_path / "e2e")
    assert _events(work) <= _events(e2e["work"])


@pytest.mark.parametrize("kw,tools", [
    ({"aligner": "hisat3n"}, ("hisat-3n", "hisat-3n-build")),
    ({"aligner": "ngm"}, ("ngm",)),
    ({"conversion_aware": True}, ("bowtie", "bowtie-build")),
    ({"aligner": "bowtie2", "conversion_aware": True}, ("bowtie2", "bowtie2-build")),
])
def test_conversion_aware_alignment_end_to_end(tmp_path, kw, tools):
    """Phase 3.3 approaches run through PARalyzer; no soft clips reach it; at least as many reads and
    conversion events as the plain bowtie -v 1 run (synthetic reads carry up to several T>C)."""
    if not have_tools(*CORE_TOOLS, *tools):
        pytest.skip(f"{tools} not on PATH")
    info = make_project(str(tmp_path / "x"), samples=("siteA",))
    cfg = yaml.safe_load(open(info["config"]))
    cfg.update(kw)
    yaml.safe_dump(cfg, open(info["config"], "w"))
    res = run(info["work"], info["config"], targets_for(info["fastqs"]))
    assert res.returncode == 0, res.stderr[-5000:]
    check_outputs(info, info["work"])
    st = dict(line.rstrip("\n").split("\t") for line in open(os.path.join(info["work"], "logs", "align_select",
                                                                          "siteA.tsv")))
    assert int(st["aligned"]) > 0 and int(st["rejected_soft_clip"]) == 0
    bam = pysam.AlignmentFile(os.path.join(info["work"], "PARalyzer", "siteA_PARalyzer_Utilized.bam"))
    assert all("S" not in r.cigarstring for r in bam)
    base = make_project(str(tmp_path / "base"), samples=("siteA",))
    assert run(base["work"], base["config"], targets_for(base["fastqs"])).returncode == 0
    assert _events(info["work"]) >= _events(base["work"])


@pytest.mark.skipif(not have_tools(*CORE_TOOLS, "bowtie", "STAR"), reason="STAR not on PATH")
def test_repeat_removal_with_rebuilt_library(tmp_path):
    """rem_rep: the filter library is built from the configured sources and indexed with STAR;
    reads from the planted repeat family / 45S are removed before genome mapping."""
    info = make_project(str(tmp_path), samples=("siteA",), repeat_library=True)
    cfg = yaml.safe_load(open(info["config"]))
    res = run(info["work"], info["config"], ["stats/siteA_clusters_conv_stats.tsv"])
    assert res.returncode == 0, res.stderr[-5000:]
    lib_dir = os.path.join(cfg["resources_dir"], "custom_genome", "rep_library")
    summary = open(os.path.join(lib_dir, "rep_library_summary.tsv")).read()
    assert "Dfam consensus\t1\t400" in summary and "45S pre-rRNA\t1\t2000" in summary
    assert os.path.exists(os.path.join(cfg["resources_dir"], "custom_genome", "rep_index", "SA"))
    # reads from the library ended up in the repeat BAM ...
    work = info["work"]
    mapped = int(pysam.view("-c", "-F", "4", os.path.join(work, "ali", "siteA_reps.bam")).strip())
    distinct = len(info["repeat_inserts"]["siteA"])
    assert mapped >= 0.9 * distinct, (mapped, distinct)
    assert not os.path.exists(os.path.join(work, "reads", "siteA_rm_rep.fa"))  # temp file removed
    # the binding sites are still found
    check_outputs(info, work)


def _r_packages_available():
    if not have_tools("Rscript"):
        return False
    pkgs = "plyranges,tidyverse,data.table,RCAS,regioneR,GenomeInfoDb,ggpubr,rtracklayer,rmarkdown,DT,fastqcr,metagene2,universalmotif,ggseqlogo"
    cmd = ["Rscript", "-e", f"quit(status = !all(sapply(strsplit('{pkgs}', ',')[[1]], requireNamespace, quietly = TRUE)))"]
    return subprocess.run(cmd, capture_output=True).returncode == 0


@pytest.mark.skipif(not (have_tools(*CORE_TOOLS, "bowtie", "bamCoverage", "streme", "bedtools") and _r_packages_available()),
                    reason="full runtime environment (env.yml) not available")
def test_full_workflow_with_annotation_and_report(tmp_path):
    """Everything in `rule all`: annotation (R), bigWigs, MEME and the HTML report."""
    info = make_project(str(tmp_path))
    res = run(info["work"], info["config"], [])
    assert res.returncode == 0, res.stderr[-8000:]
    work = info["work"]
    genome = pysam.FastaFile(info["genome"])
    for sample in info["fastqs"]:
        annot = list(csv.DictReader(open(os.path.join(work, "annot", f"{sample}_clusters_annotated.tsv")), delimiter="\t"))
        assert annot
        # site 0 is covered by a planted high-confidence tRNA (ranked above protein_coding),
        # every other cluster lies in a planted gene (GENE<i>)
        chrom0, centre0, strand0 = info["sites"][0]
        for row in annot:
            at_site0 = (row["chromosome"] == chrom0 and row["strand"] == strand0
                        and int(row["start"]) <= centre0 + 45 and int(row["end"]) >= centre0 - 44)
            if at_site0:
                assert (row["gene_type"], row["gene_name"]) == ("tRNA", "tRNA-Leu-CAG-1-1"), row
            else:
                assert row["gene_type"] == "protein_coding" and row["gene_name"].startswith("GENE"), row
        assert any(r["gene_type"] == "tRNA" for r in annot)
        # BED files are 0-based: the interval reproduces the cluster sequence
        bed = os.path.join(work, "genome_viewer_files", f"{sample}_clusters_unfiltered.bed")
        seqs = {r["ClusterID"]: r["ClusterSequence"] for r in annot}
        for line in open(bed):
            chrom, start, end, cid, score, strand = line.split("\t")
            seq = genome.fetch(chrom, int(start), int(end))
            assert (seq if strand.strip() == "+" else revcomp(seq)) == seqs[cid]
        for kind in ("filtered", "unfiltered"):
            for strand in ("fwd", "rev"):
                assert os.path.exists(os.path.join(work, "genome_viewer_files", f"{sample}_clusters_{kind}_{strand}.bw"))
        assert os.path.exists(os.path.join(work, "motif_enrichment", f"{sample}_report.txt"))
    report = open(os.path.join(work, "final_report.html")).read()
    assert "Quitting from" not in report and "## Error" not in report
    assert os.path.exists(os.path.join(work, "final_config.json"))


@pytest.mark.skipif(not (have_tools(*CORE_TOOLS, "bowtie") and _r_packages_available()),
                    reason="full runtime environment (env.yml) not available")
def test_annotation_without_trna_and_repeat_sources(tmp_path):
    """Custom genome and no trna_source / rmsk_source: empty tables, annotation still works."""
    info = make_project(str(tmp_path), samples=("siteA",), annotation_sources=False)
    res = run(info["work"], info["config"], ["annot/siteA_clusters_annotated.tsv"])
    assert res.returncode == 0, res.stderr[-8000:]
    assert "no trna / rmsk annotation source" in res.stderr
    annot = list(csv.DictReader(open(os.path.join(info["work"], "annot", "siteA_clusters_annotated.tsv")), delimiter="\t"))
    assert annot and all(r["gene_type"] == "protein_coding" for r in annot)


# ------------------------------------------------------------------ Phase 2.3
def _bowtie_suppressed(work, sample):
    err = open(os.path.join(work, "logs", "bowtie_ali", f"{sample}.err")).read()
    for line in err.splitlines():
        if "suppressed due to -m" in line:
            return int(line.split(":")[1].split()[0])
    return 0


def _reads_on(bam, contig):
    return int(pysam.view("-c", "-F", "4", bam, contig).strip())


@pytest.fixture(scope="module")
def extended_runs(tmp_path_factory):
    """Same synthetic small-RNA project mapped with every genomic_copy_masking mode."""
    if not have_tools(*CORE_TOOLS, "bowtie", "bowtie-build"):
        pytest.skip("bioinformatics tools not on PATH")
    base = str(tmp_path_factory.mktemp("extended"))
    info = make_project(base, samples=("siteA",), small_rna=True)
    cfg = yaml.safe_load(open(info["config"]))
    runs = {}
    for mode in ("none", "partial", "full"):
        work = os.path.join(base, f"work_{mode}")
        os.makedirs(work)
        os.symlink(info["fastqs"]["siteA"], os.path.join(work, "siteA.fq.gz"))
        conf = os.path.join(base, f"config_{mode}.yaml")
        yaml.safe_dump({**cfg, "genomic_copy_masking": mode}, open(conf, "w"))
        res = run(work, conf, ["stats/siteA_clusters_conv_stats.tsv"])
        assert res.returncode == 0, res.stderr[-5000:]
        runs[mode] = work
    return info, cfg, runs


def test_extended_reference_contigs_and_clusters(extended_runs):
    info, cfg, runs = extended_runs
    resources = os.path.join(cfg["resources_dir"], "custom_genome")
    manifest = list(csv.DictReader(open(os.path.join(resources, "extra_contigs_trna-rrna45s", "contigs.tsv")),
                                   delimiter="\t"))
    ala = next(r for r in manifest if r["contig"] == "ext_tRNA-Ala-AGC-1")
    assert ala["n_members"] == "12" and ala["n_genomic_copies"] == "12"
    mature = info["small_rna"]["mature"]
    for mode, work in runs.items():
        ref = pysam.FastaFile(os.path.join(resources, f"ext_trna-rrna45s_{mode}", "genome.fa"))
        for contig, seq in mature.items():
            assert ref.fetch(contig) == seq
        clusters = list(csv.DictReader(open(os.path.join(work, "PARalyzer", "siteA.clusters"))))
        on = {c["Chromosome"]: c for c in clusters if c["Chromosome"].startswith("ext_")}
        assert set(mature) <= set(on), (mode, sorted(on))
        # cluster sequences are taken from the contigs (1-based coordinates)
        for contig, c in on.items():
            assert ref.fetch(contig, int(c["ClusterStart"]) - 1, int(c["ClusterEnd"])) == c["ClusterSequence"]
        # reads ending in the CCA reach the 3' end of the tRNA contig
        assert int(on["ext_tRNA-Ala-AGC-1"]["ClusterEnd"]) == len(mature["ext_tRNA-Ala-AGC-1"])
        stats = list(csv.DictReader(open(os.path.join(work, "stats", "siteA_clusters_conv_stats.tsv")),
                                    delimiter="\t"))
        assert len(stats) == len(clusters)
        # the ordinary binding sites are still found
        for chrom, centre, strand in info["sites"][1:]:
            assert any(c["Chromosome"] == chrom and c["Strand"] == strand
                       and int(c["ClusterStart"]) - 40 <= centre <= int(c["ClusterEnd"]) + 40 for c in clusters)


def test_masking_modes_move_reads_to_contigs(extended_runs):
    info, cfg, runs = extended_runs
    resources = os.path.join(cfg["resources_dir"], "custom_genome")
    # reads PARalyzer used (the aligned SAM is a temp file)
    bams = {m: os.path.join(w, "PARalyzer", "siteA_PARalyzer_Utilized.bam") for m, w in runs.items()}
    ala = {m: _reads_on(b, "ext_tRNA-Ala-AGC-1") for m, b in bams.items()}
    loci = [f"chr3:{t['start0'] + 1}-{t['start0'] + 86}" for t in info["small_rna"]["trnas"]]
    chr3 = {m: sum(_reads_on(b, region) for region in loci) for m, b in bams.items()}  # genomic tRNA copies
    # none: internal reads of the 12-copy family exceed bowtie -m 10 and are dropped
    assert _bowtie_suppressed(runs["none"], "siteA") > 0
    assert _bowtie_suppressed(runs["partial"], "siteA") == 0
    assert ala["partial"] > ala["none"] and ala["full"] == ala["partial"]
    assert chr3["none"] > 0 and chr3["full"] == 0
    # masked genomes: tRNA bodies are N; partial keeps the Tyr intron, full masks it and the flanks
    tyr = next(t for t in info["small_rna"]["trnas"] if t["name"].startswith("tRNA-Tyr"))
    intron = (tyr["start0"] + 38, tyr["start0"] + 38 + 14)
    for mode in ("partial", "full"):
        chrom3 = pysam.FastaFile(os.path.join(resources, f"ext_trna-rrna45s_{mode}", "genome.fa")).fetch("chr3")
        for t in info["small_rna"]["trnas"]:
            assert set(chrom3[t["start0"]:t["start0"] + 38]) == {"N"}
        assert (set(chrom3[intron[0]:intron[1]]) == {"N"}) == (mode == "full")
        assert (chrom3[tyr["start0"] - 10:tyr["start0"]] == "N" * 10) == (mode == "full")


@pytest.mark.skipif(not (have_tools(*CORE_TOOLS, "bowtie", "bamCoverage", "streme", "bedtools") and _r_packages_available()),
                    reason="full runtime environment (env.yml) not available")
def test_full_workflow_with_extended_reference(tmp_path):
    """rule all with the small-RNA contigs: contig clusters are annotated from the contig GTF records."""
    info = make_project(str(tmp_path), samples=("siteA",), small_rna=True)
    res = run(info["work"], info["config"], [])
    assert res.returncode == 0, res.stderr[-8000:]
    work = info["work"]
    annot = list(csv.DictReader(open(os.path.join(work, "annot", "siteA_clusters_annotated.tsv")), delimiter="\t"))
    by_chrom = {r["chromosome"]: r for r in annot if r["chromosome"].startswith("ext_")}
    assert (by_chrom["ext_tRNA-Ala-AGC-1"]["gene_type"], by_chrom["ext_tRNA-Ala-AGC-1"]["gene_name"]) == \
        ("tRNA_mature", "tRNA-Ala-AGC-1")
    assert by_chrom["ext_tRNA-Tyr-GTA-1"]["gene_type"] == "tRNA_mature"
    assert (by_chrom["ext_rRNA45S"]["gene_type"], by_chrom["ext_rRNA45S"]["gene_name"]) == ("rRNA_45S", "45S")
    assert "all gene types are ranked" in open(os.path.join(work, "qc", "annotation_categories_check.txt")).read()
    report = open(os.path.join(work, "final_report.html")).read()
    assert "Quitting from" not in report and "## Error" not in report
    # tRNA / rRNA summary (Phase 2.6) and motif input without tRNA / rRNA clusters
    trna = list(csv.DictReader(open(os.path.join(work, "small_rna", "siteA_trna_isotypes.tsv")), delimiter="\t"))
    assert {(r["isotype"], r["origin"]) for r in trna} >= {("Ala", "contig"), ("Tyr", "contig")}
    prof = list(csv.DictReader(open(os.path.join(work, "small_rna", "siteA_rrna45s_profile.tsv")), delimiter="\t"))
    assert prof and sum(int(r["conversions"]) for r in prof) > 0
    assert "tRNA and rRNA" in report
    motif_ids = {ln.split("\t")[3] for ln in open(os.path.join(work, "motif_enrichment", "siteA_motif_input.bed"))}
    small_ids = {r["ClusterID"] for r in annot if r["gene_type"] in ("tRNA", "tRNA_mature", "rRNA_45S")}
    assert motif_ids and not motif_ids & small_ids


@pytest.mark.skipif(not have_tools(*CORE_TOOLS, "bowtie", "bowtie-build"), reason="bioinformatics tools not on PATH")
def test_phase45_defaults_end_to_end(tmp_path):
    """Shipped defaults (Phase 4.5) with the small-RNA project: conversion-aware bowtie + length budget, contigs
    preferred over genomic copies (+ slack), no soft clips reaching PARalyzer."""
    info = make_project(str(tmp_path), samples=("siteA",), small_rna=True)
    cfg = yaml.safe_load(open(info["config"]))
    for key in ("conversion_aware", "multimapper_assignment"):
        cfg.pop(key)
    yaml.safe_dump(cfg, open(info["config"], "w"))
    res = run(info["work"], info["config"], ["stats/siteA_clusters_conv_stats.tsv"])
    assert res.returncode == 0, res.stderr[-5000:]
    work = info["work"]
    st = dict(line.rstrip("\n").split("\t") for line in open(os.path.join(work, "logs", "align_select", "siteA.tsv")))
    assert int(st["aligned"]) > 0 and int(st["rejected_soft_clip"]) == 0
    assert int(st["assigned_to_contig"]) > 0  # 12-copy tRNA family: reads go to the contig
    final = json.load(open(os.path.join(work, "final_config.json")))["config"]
    assert final["conversion_aware"] and final["multimapper_assignment"] == "prefer_contigs"
    assert final["mismatch_length_budget"] == "15:0,20:2,26:3" and final["contig_mismatch_slack"] == 0
    bam = os.path.join(work, "PARalyzer", "siteA_PARalyzer_Utilized.bam")
    assert _reads_on(bam, "ext_tRNA-Ala-AGC-1") > 0
    assert all("S" not in r.cigarstring for r in pysam.AlignmentFile(bam))


@pytest.mark.skipif(not have_tools(*CORE_TOOLS, "bowtie"), reason="bioinformatics tools not on PATH")
def test_discard_small_rna(tmp_path):
    """discard_small_rna: sense alignments on tRNA / rRNA contigs and genes are dropped before PARalyzer."""
    info = make_project(str(tmp_path), samples=("siteA",), small_rna=True)
    cfg = yaml.safe_load(open(info["config"]))
    yaml.safe_dump({**cfg, "discard_small_rna": True}, open(info["config"], "w"))
    res = run(info["work"], info["config"], ["stats/siteA_clusters_conv_stats.tsv"])
    assert res.returncode == 0, res.stderr[-5000:]
    clusters = list(csv.DictReader(open(os.path.join(info["work"], "PARalyzer", "siteA.clusters"))))
    assert not [c for c in clusters if c["Chromosome"].startswith("ext_") or c["Chromosome"] == "chr3"]
    for chrom, centre, strand in info["sites"][1:]:  # site 0 lies in the planted tRNA-Leu gene
        assert _clusters_at(info["work"], "siteA", chrom, centre - 40, centre + 40)
    assert not _clusters_at(info["work"], "siteA", *info["sites"][0][:2], info["sites"][0][1])
    stats = dict(ln.rstrip("\n").split("\t") for ln in open(os.path.join(info["work"], "qc", "alignment_filter", "siteA.tsv")))
    assert int(stats["alignments_discarded_small_rna"]) > 100


# ------------------------------------------------------------------ Phase 2.5
def _clusters_at(work, sample, chrom, start, end):
    clusters = csv.DictReader(open(os.path.join(work, "PARalyzer", f"{sample}.clusters")))
    return [c for c in clusters if c["Chromosome"] == chrom and int(c["ClusterStart"]) <= end
            and int(c["ClusterEnd"]) >= start]


@pytest.mark.skipif(not have_tools(*CORE_TOOLS, "bowtie"), reason="bioinformatics tools not on PATH")
def test_conversion_mask_removes_snp_cluster(tmp_path):
    """A homozygous T/C 'SNP' pair produces a PARalyzer cluster; with mask_conversions and the VCF
    the conversions are reverted before PARalyzer and the cluster disappears, real sites stay."""
    info = make_project(str(tmp_path), samples=("siteA",), snp_site=True)
    snp = info["snp_site"]
    cfg = yaml.safe_load(open(info["config"]))
    targets = ["stats/siteA_clusters_conv_stats.tsv"]
    res = run(info["work"], info["config"], targets)
    assert res.returncode == 0, res.stderr[-5000:]
    assert _clusters_at(info["work"], "siteA", snp["chrom"], snp["start"], snp["end"])

    work2 = tmp_path / "masked"
    work2.mkdir()
    os.symlink(info["fastqs"]["siteA"], work2 / "siteA.fq.gz")
    conf = tmp_path / "masked.yaml"
    yaml.safe_dump({**cfg, "mask_conversions": True, "snp_vcf": os.path.join(tmp_path, "data", "snps.vcf")},
                   open(conf, "w"))
    res = run(str(work2), str(conf), targets)
    assert res.returncode == 0, res.stderr[-5000:]
    assert not _clusters_at(str(work2), "siteA", snp["chrom"], snp["start"], snp["end"])
    stats = dict(line.rstrip("\n").split("\t") for line in open(work2 / "qc" / "alignment_filter" / "siteA.tsv"))
    assert int(stats["reverted:snp:user_vcf"]) >= 60  # 120 reads, identical ones collapsed
    for chrom, centre, strand in info["sites"]:
        assert _clusters_at(str(work2), "siteA", chrom, centre - 40, centre + 40), (chrom, centre)


def test_identical_contigs_with_new_timestamp_do_not_rebuild_indexes(extended_runs):
    """Re-created (identical) contigs must not trigger a rebuild of the extended genome / index."""
    info, cfg, runs = extended_runs
    cdir = os.path.join(cfg["resources_dir"], "custom_genome", "extra_contigs_trna-rrna45s")
    for name in ("contigs.fa", "genomic_copies.bed"):
        os.utime(os.path.join(cdir, name))  # newer than genome.fa / index
    conf = os.path.join(os.path.dirname(runs["none"]), "config_none.yaml")
    res = run(runs["none"], conf, ["stats/siteA_clusters_conv_stats.tsv"], "--dry-run")
    assert res.returncode == 0, res.stderr
    assert "Nothing to be done" in res.stdout + res.stderr, res.stdout[-3000:]


def _pcliptools_project(tmp_path, caller):
    """Small-RNA project with the shipped (Phase 4.5) alignment defaults and the given peak caller."""
    info = make_project(str(tmp_path), samples=("siteA",), small_rna=True)
    cfg = yaml.safe_load(open(info["config"]))
    for key in ("conversion_aware", "multimapper_assignment"):
        cfg.pop(key)
    cfg["peak_caller"] = caller
    yaml.safe_dump(cfg, open(info["config"], "w"))
    return info


@pytest.mark.skipif(not have_tools(*CORE_TOOLS, "bowtie"), reason="bioinformatics tools not on PATH")
def test_pcliptools_end_to_end(tmp_path):
    """peak_caller: pcliptools - clusters at the planted sites, PARalyzer not run, MAPQ from NH."""
    info = _pcliptools_project(tmp_path, "pcliptools")
    res = run(info["work"], info["config"], ["stats/siteA_clusters_conv_stats.tsv"])
    assert res.returncode == 0, res.stderr[-5000:]
    work = info["work"]
    assert not os.path.exists(os.path.join(work, "PARalyzer", "siteA.clusters"))
    clusters = list(csv.DictReader(open(os.path.join(work, "pcliptools", "siteA.clusters"))))
    # site 0 lies in a planted tRNA gene: with the extended reference its reads go to the mature contig
    for chrom, centre, strand in info["sites"][1:]:
        assert any(c["Chromosome"] == chrom and c["Strand"] == strand
                   and int(c["ClusterStart"]) - 40 <= centre <= int(c["ClusterEnd"]) + 40 for c in clusters), \
            (chrom, centre, strand)
    contigs = {c["Chromosome"] for c in clusters}
    assert {"ext_tRNA-Leu-CAG-1", "ext_tRNA-Ala-AGC-1"} <= contigs, contigs
    stats = list(csv.DictReader(open(os.path.join(work, "stats", "siteA_clusters_conv_stats.tsv")), delimiter="\t"))
    assert len(stats) == len(clusters)
    summary = json.load(open(os.path.join(work, "pcliptools", "siteA.summary.json")))
    assert summary["clusters"] == len(clusters) and summary["read_groups_tested"] >= len(clusters)
    used = pysam.AlignmentFile(os.path.join(work, "pcliptools", "siteA_PCLIPtools_Utilized.bam"))
    assert all(r.mapping_quality >= 55 and r.get_tag("NH") == 1 for r in used)
    assert all("S" not in r.cigarstring for r in used)


@pytest.mark.skipif(not (have_tools(*CORE_TOOLS, "bowtie", "bamCoverage", "streme", "bedtools") and _r_packages_available()),
                    reason="full runtime environment (env.yml) not available")
def test_both_callers_full_workflow(tmp_path):
    """peak_caller: both - PARalyzer downstream, PCLIPtools annotated separately, consensus + report."""
    info = _pcliptools_project(tmp_path, "both")
    res = run(info["work"], info["config"], [])
    assert res.returncode == 0, res.stderr[-8000:]
    work = info["work"]
    cons = list(csv.DictReader(open(os.path.join(work, "annot", "siteA_consensus_clusters.tsv")), delimiter="\t"))
    called = {r["called_by"] for r in cons}
    assert "both" in called
    n_par = sum(int(r["n_paralyzer"]) for r in cons)
    n_pcl = sum(int(r["n_pcliptools"]) for r in cons)
    assert n_par == len(list(csv.DictReader(open(os.path.join(work, "annot", "siteA_clusters_annotated.tsv")),
                                            delimiter="\t")))
    assert n_pcl == len(list(csv.DictReader(open(os.path.join(work, "annot", "siteA_pcliptools_clusters_annotated.tsv")),
                                            delimiter="\t")))
    bed = open(os.path.join(work, "genome_viewer_files", "siteA_consensus_both.bed")).read().splitlines()
    assert len(bed) == sum(r["called_by"] == "both" for r in cons)
    report = open(os.path.join(work, "final_report.html")).read()
    assert "Quitting from" not in report and "## Error" not in report
    assert "PARalyzer vs PCLIPtools" in report
