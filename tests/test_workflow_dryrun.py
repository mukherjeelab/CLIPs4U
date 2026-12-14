"""Dry-run tests of the Snakemake DAG (fast, no bioinformatics tools needed)."""

import gzip
import os
import re
import subprocess
import sys

import pytest
import yaml

from conftest import REPO

SNAKEFILE = os.path.join(REPO, "workflow", "Snakefile")


def snakemake(workdir, *args, configfile=None):
    cmd = [sys.executable, "-m", "snakemake", "--snakefile", SNAKEFILE, "--directory", str(workdir),
           "--cores", "4", "--dry-run", "--printshellcmds"]
    cmd += list(args)  # targets must come before --configfile (which takes nargs)
    if configfile:
        cmd += ["--configfile", str(configfile)]
    return subprocess.run(cmd, capture_output=True, text=True)


def job_counts(output: str) -> dict:
    """Parse the 'Job stats' table printed by a dry run."""
    counts = {}
    in_table = False
    for line in output.splitlines():
        if line.startswith("Job stats:"):
            in_table = True
            continue
        if in_table:
            m = re.match(r"^(\S+)\s+(\d+)\s*$", line)
            if m and m.group(1) != "total":
                counts[m.group(1)] = int(m.group(2))
            elif line.strip().startswith("total"):
                break
    return counts


@pytest.fixture
def project(tmp_path):
    """Working directory with two FASTQ files, a fake genome/GTF and a config."""
    work = tmp_path / "work"
    work.mkdir()
    for name in ("s1", "s2.rep1"):
        with gzip.open(work / f"{name}.fq.gz", "wt") as handle:
            handle.write("@r\nACGT\n+\nIIII\n")
    data = tmp_path / "data"
    data.mkdir()
    (data / "genome.fa").write_text(">chr1\nACGT\n")
    (data / "genes.gtf").write_text("")

    def make_config(**kw):
        cfg = {
            "three_prime_adapter": "TCGTATGCCGTCTTCTGCTTG",
            "genome_fasta": str(data / "genome.fa"),
            "gtf": str(data / "genes.gtf"),
            "resources_dir": str(tmp_path / "resources"),
            "threads": 4,
            # pre-Phase-4.5 aligner default (custom genome: extended_reference is off by default anyway)
            "conversion_aware": False,
        }
        cfg.update(kw)
        path = tmp_path / "config.yaml"
        path.write_text(yaml.safe_dump(cfg))
        return path

    return work, make_config


PER_SAMPLE = ["fastqc", "trim_adapters_r1", "collapse_reads", "prepare_paralyzer_ini", "run_paralyzer",
              "sort_paralyzer_reads", "calc_conv_stats", "annotate_groups_and_clusters", "create_bigwigs",
              "motif_enrichment", "motif_input", "small_rna_summary"]


def test_default_dag(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config())
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    for rule in PER_SAMPLE + ["genome_alignment_bowtie"]:
        assert counts.get(rule) == 2, (rule, counts)
    for rule in ["link_user_genome", "link_user_gtf", "faidx_genome", "genome_2bit", "main_annotation_rds",
                 "bowtie_index", "generate_report", "all", "build_trna_table", "build_repeats_table",
                 "check_annotation_categories"]:
        assert counts.get(rule) == 1, (rule, counts)
    assert counts.get("annotation_table_to_rds") == 2
    # custom genome without trna_source / rmsk_source: nothing to download, empty tables + warning
    assert "fetch_annotation_source" not in counts
    assert "no trna / rmsk annotation source" in res.stderr
    for rule in ["trim_adapters_r2", "remove_rep", "star_index", "genome_alignment_star", "download_genome",
                 "extract_rep_index", "move_trimmed_files", "copy_collapsed_files"]:
        assert rule not in counts, (rule, counts)


def test_dry_run_has_no_side_effects(project, tmp_path):
    work, make_config = project
    before = set(os.listdir(work))
    res = snakemake(work, configfile=make_config())
    assert res.returncode == 0, res.stderr
    assert set(os.listdir(work)) - before <= {".snakemake"}
    assert not (tmp_path / "resources").exists()
    # the repository itself is not modified either (old code extracted/deleted rep_idx.tar.gz there)
    assert sorted(os.listdir(os.path.join(REPO, "annotation", "hs"))) == ["annot_categories.txt"]


def test_star_rem_rep_second_trim(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(aligner="STAR", rem_rep=True, cutadapt_params2="-a AAAAAAAA -m 15"))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    for rule in ["genome_alignment_star", "remove_rep", "trim_adapters_r2"]:
        assert counts.get(rule) == 2, (rule, counts)
    for rule in ["star_index", "fetch_dfam", "fetch_rrna45s", "build_rep_library", "rep_star_index"]:
        assert counts.get(rule) == 1, (rule, counts)
    assert "extract_rep_index" not in counts
    # filter library: Dfam families of human (taxon 9606) + RefSeq 45S + GTF rRNA genes
    assert "--taxon 9606" in res.stdout
    assert "id=NR_046235.3" in res.stdout
    assert "--gene-types rRNA,rRNA_pseudogene" in res.stdout
    assert "bowtie_index" not in counts and "genome_alignment_bowtie" not in counts
    assert "--outFileNamePrefix ali/s1." in res.stdout  # -> ali/s1.Log.final.out read by the report


def test_rep_library_sources_configurable(project, tmp_path):
    work, make_config = project
    res = snakemake(work, configfile=make_config(rem_rep=True, organism="mm", dfam_source=str(tmp_path / "lib.fa"),
                                                 rrna45s_source="none", rep_library_gene_types="none"))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert counts.get("fetch_dfam") == 1 and "fetch_rrna45s" not in counts
    assert f"--source '{tmp_path / 'lib.fa'}'" in res.stdout
    res = snakemake(work, configfile=make_config(rem_rep=True, organism="mm"))
    assert "--taxon 10090" in res.stdout and "id=NR_046233.2" in res.stdout
    res = snakemake(work, configfile=make_config(rem_rep=True, rep_idx=str(tmp_path / "myidx")))
    counts = job_counts(res.stdout)
    assert not {"fetch_dfam", "build_rep_library", "rep_star_index"} & set(counts)


def test_user_supplied_indexes_are_not_rebuilt(project, tmp_path):
    work, make_config = project
    (tmp_path / "bt").mkdir()
    res = snakemake(work, configfile=make_config(bowtie_index_dir=str(tmp_path / "bt")))
    assert res.returncode == 0, res.stderr
    counts = job_counts(res.stdout)
    assert "bowtie_index" not in counts
    assert f"-x {tmp_path / 'bt' / 'bwt'}" in res.stdout


def test_samples_are_processed_independently(project):
    # regression: every per-sample rule used to depend on all samples' previous step
    work, make_config = project
    res = snakemake(work, "stats/s1_clusters_conv_stats.tsv", configfile=make_config())
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert counts["calc_conv_stats"] == 1
    assert counts["trim_adapters_r1"] == 1
    assert "fastqc" not in counts
    assert "s2.rep1" not in res.stdout


def test_one_fastqc_job_per_sample(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config())
    fastqc_cmds = [l for l in res.stdout.splitlines() if l.strip().startswith("fastqc --quiet")]
    assert len(fastqc_cmds) == 2
    assert all(l.count(".fq.gz") == 1 for l in fastqc_cmds)


def test_mouse_gencode_download(project):
    work, make_config = project
    cfg = make_config(organism="mm", genome_fasta="", gtf="")
    res = snakemake(work, configfile=cfg)
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert counts.get("download_genome") == 1 and counts.get("download_gtf") == 1
    assert "Gencode_mouse/release_M39/GRCm39.primary_assembly.genome.fa.gz" in res.stdout
    assert "Gencode_human" not in res.stdout
    # tRNA / repeat annotation built from the sources of the matching UCSC assembly
    assert counts.get("fetch_annotation_source") == 3
    for url in ("gtrnadb.ucsc.edu/genomes/eukaryota/Mmusc39/mm39-tRNAs.tar.gz",
                "goldenPath/mm39/database/rmsk.txt.gz", "goldenPath/mm39/bigZips/mm39.chromAlias.txt"):
        assert url in res.stdout
    assert "hg38" not in res.stdout


def test_extended_reference_dag(project, tmp_path):
    """extended_reference: contigs + extended genome + indexes in ext_<set>_<mode>; downstream steps
    (PARalyzer 2bit, conversion statistics, motifs, annotation background) use the extended reference."""
    work, make_config = project
    res = snakemake(work, configfile=make_config(genome_fasta="", gtf="", extended_reference=True,
                                                 genomic_copy_masking="partial", aligner="star"))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    for rule in ("fetch_rrna45s_record", "build_extra_contigs", "build_extended_genome", "faidx_extended_genome",
                 "extended_genome_2bit", "star_index", "build_trna_table", "build_repeats_table",
                 "extended_gtf", "extended_annotation_rds", "check_annotation_categories"):
        assert counts.get(rule) == 1, (rule, counts)
    # the plain genome's 2bit and annotation RDS are not needed
    assert "genome_2bit" not in counts and "main_annotation_rds" not in counts
    gdir = f"{tmp_path}/resources/GRCh38_gencode_50"
    out = res.stdout
    assert "id=NR_046235.3&rettype=gb" in out
    assert "--classes trna,mt_trna,rrna45s,ncrna --organism hs" in out
    assert f"--mode partial --output {gdir}/ext_all_partial/genome.fa" in out
    assert f"--genomeDir {gdir}/ext_all_partial/star_index" in out
    assert f"--genome {gdir}/ext_all_partial/genome.fa" in out  # add_conv_stats
    assert f"{gdir}/ext_all_partial/genome.2bit" in out  # PARalyzer input
    assert f"{gdir}/extra_contigs_all/main_annotation.rds" in out  # annotation + report


def test_conversion_mask_dag(project, tmp_path):
    work, make_config = project
    vcf = tmp_path / "cells.vcf"
    vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\n")
    res = snakemake(work, configfile=make_config(genome_fasta="", gtf="", mask_conversions=True,
                                                 extended_reference=True, snp_vcf=str(vcf)))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    for rule in ("fetch_dbsnp_common", "build_snp_sites", "build_modification_sites"):
        assert counts.get(rule) == 1, (rule, counts)
    assert counts.get("fetch_modomics") == 4 and counts.get("filter_alignments") == 2
    out = res.stdout
    assert "human_9606_b151_GRCh38p7/VCF/00-common_all.vcf.gz" in out
    assert "dbsnp_common_TC.bed.gz" in out and f"--vcf {vcf}" in out
    assert "ali/s1.filtered.sam" in out  # PARalyzer reads the filtered alignments
    assert "build_small_rna_regions" not in counts and "--discard-regions" not in out
    # without the extended reference there are no contigs -> no MODOMICS; snp_source none -> no dbSNP
    res = snakemake(work, configfile=make_config(mask_conversions=True, snp_source="none", snp_vcf=str(vcf)))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert counts.get("filter_alignments") == 2
    assert not {"fetch_dbsnp_common", "build_snp_sites", "fetch_modomics"} & set(counts)
    # off by default
    counts = job_counts(snakemake(work, configfile=make_config()).stdout)
    assert "filter_alignments" not in counts


def test_rem_rep_with_extended_reference(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(genome_fasta="", gtf="", rem_rep=True, extended_reference=True))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert "fetch_rrna45s" not in counts and counts.get("build_rep_library") == 1
    assert "--exclude-contig-rnas" in res.stdout and 'if [ -n "" ]' in res.stdout  # no GTF rRNA genes
    assert "rep_index_no_contig_rnas" in res.stdout
    assert "may be removed before they reach" not in res.stderr
    res = snakemake(work, configfile=make_config(genome_fasta="", gtf="", rem_rep=True, extended_reference=True,
                                                 rep_library_exclude_contig_rnas=False))
    assert "may be removed before they reach the ext_* contigs" in res.stderr


def test_small_rna_options_dag(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(discard_small_rna=True))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert counts.get("build_small_rna_regions") == 1 and counts.get("filter_alignments") == 2
    assert "--discard-regions" in res.stdout and "--mask" not in res.stdout
    # tRNA / rRNA summary for the report and motif input without small RNAs (default)
    assert counts.get("small_rna_summary") == 2 and counts.get("motif_input") == 2
    assert "--exclude-small-rna" in res.stdout
    res = snakemake(work, configfile=make_config(motif_exclude_small_rna=False))
    assert "--exclude-small-rna" not in res.stdout


def test_user_supplied_annotation_sources(project, tmp_path):
    work, make_config = project
    res = snakemake(work, configfile=make_config(trna_source=str(tmp_path / "my-tRNAs.tar.gz"), rmsk_source="none"))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert counts.get("fetch_annotation_source") == 1
    assert str(tmp_path / "my-tRNAs.tar.gz") in res.stdout
    assert "no rmsk annotation source" in res.stderr


def test_threads_are_declared_not_hardcoded(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(threads=3))
    assert res.returncode == 0
    assert "bowtie -v 1 -m 10 --best --strata -S -p 3" in res.stdout


def test_config_autodetected_in_workdir(project):
    work, make_config = project
    cfg = make_config()
    (work / "my_config.yaml").write_text(open(cfg).read())
    res = snakemake(work)
    assert res.returncode == 0, res.stderr
    assert "Using" in res.stderr and "my_config.yaml" in res.stderr


def test_invalid_config_fails_with_clear_message(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(three_prime_adapter="", aligner="bwa"))
    assert res.returncode != 0
    assert "adapter" in (res.stderr + res.stdout)


def test_wrong_aligner_message(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(aligner="bwa"))
    assert res.returncode != 0
    assert "Unknown aligner" in (res.stderr + res.stdout)


def test_lint(project):
    work, make_config = project
    cmd = [sys.executable, "-m", "snakemake", "--snakefile", SNAKEFILE, "--directory", str(work),
           "--configfile", str(make_config()), "--lint"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    # lint warnings are reported but must not crash the parser
    assert "Traceback" not in res.stderr, res.stderr


def test_bowtie2_dag(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(aligner="bowtie2", max_mismatches=2))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert counts.get("genome_alignment_bowtie2") == 2 and counts.get("bowtie2_index") == 1
    for rule in ["bowtie_index", "genome_alignment_bowtie", "star_index", "genome_alignment_star"]:
        assert rule not in counts, (rule, counts)
    assert "bowtie2 --end-to-end" in res.stdout and "--score-min C,-12,0" in res.stdout and "-k 21" in res.stdout
    assert "select_alignments.py --max-mismatches 2 --max-multimappers 10 --report-limit 21" in res.stdout
    assert "--soft-clips reject" in res.stdout


def test_star_output_goes_through_clip_check(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(aligner="star"))
    assert res.returncode == 0, res.stderr + res.stdout
    assert "select_alignments.py --max-mismatches 1000000" in res.stdout and "--soft-clips reject" in res.stdout


def test_soft_clipping_aligner_settings_stop_the_run(project):
    work, make_config = project
    res = snakemake(work, configfile=make_config(aligner="bowtie2", bowtie2_map_params="--local"))
    assert res.returncode != 0 and "soft-clips read ends" in (res.stderr + res.stdout)


@pytest.mark.parametrize("kw,align_rule,index_rule,cmd", [
    ({"aligner": "hisat3n"}, "genome_alignment_hisat3n", "hisat3n_index", "hisat-3n --no-spliced-alignment --base-change T,C --no-softclip"),
    ({"aligner": "ngm"}, "genome_alignment_ngm", "ngm_index", "--slam-seq 2 -e -n 21 --strata"),
    ({"conversion_aware": True}, "genome_alignment_bowtie", "bowtie_index", "--conversion 'T>C' --max-conversions 2"),
])
def test_conversion_aware_dags(project, kw, align_rule, index_rule, cmd):
    work, make_config = project
    res = snakemake(work, configfile=make_config(**kw))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    assert counts.get(align_rule) == 2 and counts.get(index_rule) == 1, counts
    assert cmd in res.stdout
    assert "select_alignments.py" in res.stdout


def test_prefer_contigs_dag(project, tmp_path):
    """multimapper_assignment: prefer_contigs - bowtie -k 101 --best + selection with the contig prefix."""
    work, make_config = project
    res = snakemake(work, configfile=make_config(genome_fasta="", gtf="", extended_reference=True,
                                                 multimapper_assignment="prefer_contigs"))
    assert res.returncode == 0, res.stderr + res.stdout
    assert job_counts(res.stdout).get("genome_alignment_bowtie") == 2
    out = res.stdout
    assert "bowtie -v 1 --best -S -k 101" in out and "--prefer-prefix ext_" in out
    assert "/ext_all_none/bowtie_index/" in out


@pytest.mark.parametrize("caller", ["pcliptools", "both"])
def test_peak_caller_dags(project, caller):
    """Phase 5: PCLIPtools instead of / next to PARalyzer."""
    work, make_config = project
    res = snakemake(work, configfile=make_config(peak_caller=caller))
    assert res.returncode == 0, res.stderr + res.stdout
    counts = job_counts(res.stdout)
    for rule in ["pcliptools_input_bam", "run_pcliptools", "pcliptools_utilized_bam", "calc_conv_stats",
                 "annotate_groups_and_clusters", "create_bigwigs", "small_rna_summary"]:
        assert counts.get(rule) == 2, (rule, counts)
    out = res.stdout
    assert "pcliptools_call.py" in out and "--min-mapq 55" in out and "--fdr 0.05" in out
    if caller == "pcliptools":
        for rule in ["run_paralyzer", "prepare_paralyzer_ini", "sort_paralyzer_reads", "consensus_clusters"]:
            assert rule not in counts, (rule, counts)
        assert "--groups pcliptools/s1.groups" in out
        assert "pcliptools PCLIPtools" in out  # report on the PCLIPtools clusters
    else:
        for rule in ["run_paralyzer", "calc_conv_stats_pcliptools", "annotate_pcliptools", "consensus_clusters"]:
            assert counts.get(rule) == 2, (rule, counts)
        assert "--groups PARalyzer/s1.groups" in out
        assert "PARalyzer PARalyzer" in out
