# tRNA / rRNA summary per sample for the report (Phase 2.6): clusters, reads and conversions per
# tRNA isotype/anticodon and rRNA region; coverage / conversion profiles along the 45S contig and
# along mature tRNAs (meaningful with extended_reference).


rule small_rna_summary:
    input:
        clusters="annot/{sample}_clusters_annotated.tsv",
        stats="stats/{sample}_clusters_conv_stats.tsv",
        bam="PARalyzer/{sample}_PARalyzer_Utilized.bam",
        bai="PARalyzer/{sample}_PARalyzer_Utilized.bam.bai",
        fasta=REF["ref_fasta"],
        fai=REF["ref_fai"],
        script=os.path.join(workflow.basedir, "scripts", "small_rna_summary.py"),
    output:
        trna="small_rna/{sample}_trna_isotypes.tsv",
        rrna="small_rna/{sample}_rrna_regions.tsv",
        trna_profile="small_rna/{sample}_trna_profile.tsv",
        rrna45s_profile="small_rna/{sample}_rrna45s_profile.tsv",
    params:
        conv=P["CONVERSION"],
    log:
        "logs/small_rna/{sample}.log",
    shell:
        """
        python {input.script} --clusters {input.clusters} --stats {input.stats} --bam {input.bam} \
            --fasta {input.fasta} --conversion "{params.conv}" --outdir small_rna --sample {wildcards.sample} > {log} 2>&1
        """
