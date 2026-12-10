rule motif_input:
    # filtered clusters given to the motif search; tRNA / rRNA clusters left out by default
    input:
        bed="genome_viewer_files/{sample}_clusters_filtered.bed",
        clusters="annot/{sample}_clusters_annotated.tsv",
        script=os.path.join(workflow.basedir, "scripts", "motif_input_bed.py"),
    output:
        "motif_enrichment/{sample}_motif_input.bed",
    params:
        exclude="--exclude-small-rna" if P["motif_exclude_small_rna"] else "",
    log:
        "logs/motif_enrichment/{sample}_input.log",
    shell:
        "python {input.script} --bed {input.bed} --clusters {input.clusters} {params.exclude} --output {output} > {log} 2>&1"


rule motif_enrichment:
    input:
        filt_bed="motif_enrichment/{sample}_motif_input.bed",
        genome=REF["ref_fasta"],
        fai=REF["ref_fai"],
    output:
        motif_enr_report="motif_enrichment/{sample}_report.txt",
    params:
        method=P["motif_enrichment_method"],
        extra=P["motif_enrichment_params"],
        fasta="motif_enrichment/{sample}_clusters_filtered.fa",
        outdir="motif_enrichment/{sample}_motif_enr",
    threads: 1
    log:
        "logs/motif_enrichment/{sample}.log",
    shell:
        """
        : > {log}
        if [ -s {input.filt_bed} ]; then
            bedtools getfasta -fi {input.genome} -bed {input.filt_bed} -s -fo {params.fasta} >> {log} 2>&1
            {params.method} {params.fasta} -oc {params.outdir} {params.extra} >> {log} 2>&1
        else
            echo "{input.filt_bed} is empty, motif enrichment skipped" >> {log}
        fi
        cp {log} {output.motif_enr_report}
        """
