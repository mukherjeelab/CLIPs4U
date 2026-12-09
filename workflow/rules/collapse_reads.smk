rule collapse_reads:
    # Identical reads (including UMI, if present) are collapsed first, then the
    # UMI is trimmed. Read names become ">Read<rank>-<count>", which PARalyzer
    # understands in COLLAPSED mode.
    input:
        trimmed_reads,
    output:
        # kept (not temp): the final report counts collapsed reads from it
        "reads/{sample}_trimmed_collapsed.fa",
    params:
        umi=umi_trim_command(P["umi"]),
    log:
        "logs/collapsing_reads/{sample}.err",
    shell:
        """
        (seqtk seq -a {input} | fastx_collapser -i - {params.umi} | sed 's/^>/>Read/') > {output} 2> {log}
        """
