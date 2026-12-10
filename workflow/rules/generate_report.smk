rule generate_report:
    input:
        expand("annot/{sample}_clusters_annotated.tsv", sample=SAMPLES),
        expand("motif_enrichment/{sample}_report.txt", sample=SAMPLES),
        expand("genome_viewer_files/{sample}_report.txt", sample=SAMPLES),
        expand("qc/fastqc/{sample}_fastqc.zip", sample=SAMPLES),
        expand("small_rna/{sample}_trna_isotypes.tsv", sample=SAMPLES),
        main_annot=REF["ref_main_annot"],
        script=os.path.join(workflow.basedir, "scripts", "generate_report.R"),
        rmd=os.path.join(workflow.basedir, "scripts", "report.Rmd"),
    output:
        "final_report.html",
    params:
        conv=P["CONVERSION"],
        method=P["motif_enrichment_method"],
    log:
        "logs/report/final_report.log",
    shell:
        """
        Rscript {input.script} "$(pwd)" {input.main_annot} "{params.conv}" {params.method} {input.rmd} > {log} 2>&1
        rm -f gene_types.html datatable_summary.html summary_stats.html
        """
