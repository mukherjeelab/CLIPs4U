rule check_annotation_categories:
    # Warn about GTF gene types that are missing from the rank file: overlaps
    # with them would silently be ignored by the annotation step.
    input:
        gtf=REF["ref_gtf"],
        ranks=P["annot_rank"],
    output:
        "qc/annotation_categories_check.txt",
    script:
        "../scripts/check_gene_types.py"


rule annotate_groups_and_clusters:
    input:
        groups="stats/{sample}_groups_conv_stats.tsv",
        clusters="stats/{sample}_clusters_conv_stats.tsv",
        annot_rank=P["annot_rank"],
        main_annot=REF["ref_main_annot"],
        trna_annot=REF["trna_annot"],
        repeats_annot=REF["repeats_annot"],
        fai=REF["ref_fai"],
        script=os.path.join(workflow.basedir, "scripts", "annot_groups_and_clusters.R"),
        categories_check="qc/annotation_categories_check.txt",
    output:
        stats_groups_annot="stats/{sample}_groups_conv_stats_annotated.tsv",
        groups_annot="annot/{sample}_groups_annotated.tsv",
        stats_clust_annot="stats/{sample}_clusters_conv_stats_annotated.tsv",
        clust_annot="annot/{sample}_clusters_annotated.tsv",
        clust_filtered_bed="genome_viewer_files/{sample}_clusters_filtered.bed",
        clust_unfiltered_bed="genome_viewer_files/{sample}_clusters_unfiltered.bed",
    params:
        organism=P["organism"],
        cutoff=P["conversion_specificity_cutoff"],
    log:
        "logs/annot/{sample}.log",
    shell:
        """
        mkdir -p annot genome_viewer_files
        Rscript {input.script} "$(pwd)" {input.annot_rank} {input.main_annot} {input.trna_annot} \
            {input.repeats_annot} {input.groups} {input.clusters} {params.organism} \
            {input.fai} {params.cutoff} > {log} 2>&1
        """
