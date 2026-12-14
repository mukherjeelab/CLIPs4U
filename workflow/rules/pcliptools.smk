# PCLIPtools cluster calling (Phase 5; Polash & Hafner, NAR 2026; Python port in clips4u.pcliptools).
# peak_caller "pcliptools": its clusters go downstream instead of PARalyzer's (PEAK_FILES, paralyzer.smk).
# peak_caller "both": downstream on PARalyzer, plus a separate conversion-stats / annotation chain for
# PCLIPtools (stats/annot/genome_viewer_files <sample>_pcliptools_*) and a consensus table.


rule pcliptools_input_bam:
    input:
        sam=paralyzer_sam,
    output:
        bam=temp("pcliptools/{sample}.input.bam"),
        bai=temp("pcliptools/{sample}.input.bam.bai"),
    log:
        "logs/pcliptools/{sample}_input.log",
    shell:
        """
        samtools view -b -o {output.bam} {input.sam} > {log} 2>&1
        samtools index {output.bam} >> {log} 2>&1
        """


rule run_pcliptools:
    input:
        bam="pcliptools/{sample}.input.bam",
        bai="pcliptools/{sample}.input.bam.bai",
        fasta=REF["ref_fasta"],
        fai=REF["ref_fai"],
        script=os.path.join(workflow.basedir, "scripts", "pcliptools_call.py"),
    output:
        groups="pcliptools/{sample}.groups",
        clusters="pcliptools/{sample}.clusters",
        metrics="pcliptools/{sample}.resulting-metrics.tsv",
        summary="pcliptools/{sample}.summary.json",
    params:
        prefix="pcliptools/{sample}",
        args=(f"--min-depth {P['pcliptools_min_depth']} --min-width {P['pcliptools_min_width']} "
              f"--max-width {P['pcliptools_max_width']} --min-mapq {P['pcliptools_min_mapq']} "
              f"--min-baseq {P['pcliptools_min_baseq']} --fdr {P['pcliptools_fdr']}"),
        conv=P["CONVERSION"],
    log:
        "logs/pcliptools/{sample}.log",
    shell:
        """
        python {input.script} --bam {input.bam} --fasta {input.fasta} --out-prefix {params.prefix} \
            --conversion "{params.conv}" {params.args} > {log} 2>&1
        """


rule pcliptools_utilized_bam:
    # reads PCLIPtools counts mismatches in (primary, MAPQ >= pcliptools_min_mapq); used for conversion
    # statistics, bigWigs, the small-RNA summary and the report as PARalyzer's _Utilized.bam
    input:
        bam="pcliptools/{sample}.input.bam",
        bai="pcliptools/{sample}.input.bam.bai",
    output:
        bam="pcliptools/{sample}_PCLIPtools_Utilized.bam",
        bai="pcliptools/{sample}_PCLIPtools_Utilized.bam.bai",
    params:
        mapq=P["pcliptools_min_mapq"],
    log:
        "logs/pcliptools/{sample}_utilized.log",
    shell:
        """
        samtools view -b -q {params.mapq} -F 260 -o {output.bam} {input.bam} > {log} 2>&1
        samtools index {output.bam} >> {log} 2>&1
        """


if P["peak_caller"] == "both":

    rule calc_conv_stats_pcliptools:
        input:
            bam=peak_file("bam", "pcliptools"),
            bai=peak_file("bam", "pcliptools") + ".bai",
            groups=peak_file("groups", "pcliptools"),
            clusters=peak_file("clusters", "pcliptools"),
            genome=REF["ref_fasta"],
            fai=REF["ref_fai"],
        output:
            groups="stats/{sample}_pcliptools_groups_conv_stats.tsv",
            clusters="stats/{sample}_pcliptools_clusters_conv_stats.tsv",
        params:
            script=os.path.join(workflow.basedir, "scripts", "add_conv_stats.py"),
            conv=P["CONVERSION"],
        threads: THREADS
        log:
            "logs/conv_stats/{sample}_pcliptools.log",
        shell:
            """
            python {params.script} --bamfile {input.bam} --groups {input.groups} --clusters {input.clusters} \
                --genome {input.genome} --threads {threads} --conv "{params.conv}" \
                --out-groups {output.groups} --out-clusters {output.clusters} > {log} 2>&1
            """

    rule annotate_pcliptools:
        input:
            groups="stats/{sample}_pcliptools_groups_conv_stats.tsv",
            clusters="stats/{sample}_pcliptools_clusters_conv_stats.tsv",
            annot_rank=P["annot_rank"],
            main_annot=REF["ref_main_annot"],
            trna_annot=REF["trna_annot"],
            repeats_annot=REF["repeats_annot"],
            fai=REF["ref_fai"],
            script=os.path.join(workflow.basedir, "scripts", "annot_groups_and_clusters.R"),
            categories_check="qc/annotation_categories_check.txt",
        output:
            groups_annot="annot/{sample}_pcliptools_groups_annotated.tsv",
            clust_annot="annot/{sample}_pcliptools_clusters_annotated.tsv",
            clust_filtered_bed="genome_viewer_files/{sample}_pcliptools_clusters_filtered.bed",
            clust_unfiltered_bed="genome_viewer_files/{sample}_pcliptools_clusters_unfiltered.bed",
        params:
            organism=P["organism"],
            cutoff=P["conversion_specificity_cutoff"],
        log:
            "logs/annot/{sample}_pcliptools.log",
        shell:
            """
            mkdir -p annot genome_viewer_files
            Rscript {input.script} "$(pwd)" {input.annot_rank} {input.main_annot} {input.trna_annot} \
                {input.repeats_annot} {input.groups} {input.clusters} {params.organism} \
                {input.fai} {params.cutoff} > {log} 2>&1
            """

    rule consensus_clusters:
        input:
            paralyzer="annot/{sample}_clusters_annotated.tsv",
            pcliptools="annot/{sample}_pcliptools_clusters_annotated.tsv",
            stats="pcliptools/{sample}.resulting-metrics.tsv",
            script=os.path.join(workflow.basedir, "scripts", "consensus_clusters.py"),
        output:
            table="annot/{sample}_consensus_clusters.tsv",
            bed="genome_viewer_files/{sample}_consensus_both.bed",
        log:
            "logs/annot/{sample}_consensus.log",
        shell:
            """
            python {input.script} --paralyzer {input.paralyzer} --pcliptools {input.pcliptools} \
                --pcliptools-stats {input.stats} --out {output.table} --bed {output.bed} > {log} 2>&1
            """
