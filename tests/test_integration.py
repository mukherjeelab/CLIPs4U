"""End-to-end runs of the workflow on a synthetic PAR-CLIP dataset.

These tests run the real tools (cutadapt, seqtk, fastx_toolkit, bowtie/STAR,
samtools, PARalyzer, faToTwoBit, FastQC) up to the conversion statistics.
The R based steps (annotation, report) are not covered here.

Run with:  pytest -m integration
"""

import csv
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


@pytest.mark.skipif(not (have_tools(*CORE_TOOLS, "bowtie", "bamCoverage", "meme", "bedtools") and _r_packages_available()),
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
