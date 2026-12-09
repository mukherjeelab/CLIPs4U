rule trim_adapters_r1:
    input:
        lambda wc: SAMPLES[wc.sample],
    output:
        temp("reads/{sample}_trimmed1.fq.gz"),
    params:
        adapters=adapter_flags(P["three_prime_adapter"], P["five_prime_adapter"]),
        nextseq=nextseq_flag(P["nextseq"]),
        extra=P["cutadapt_params1"],
    threads: THREADS
    log:
        # stdout (the cutadapt report) is parsed by the final report
        out_log="logs/cutadapt_r1/{sample}.log",
        err_log="logs/cutadapt_r1/{sample}.err",
    shell:
        """
        echo "Command: cutadapt {params.adapters} {params.nextseq} {params.extra} --cores {threads} -o {output} {input}" > {log.out_log}
        cutadapt {params.adapters} {params.nextseq} {params.extra} --cores {threads} \
            -o {output} {input} >> {log.out_log} 2> {log.err_log}
        """


if P["cutadapt_params2"]:

    rule trim_adapters_r2:
        input:
            "reads/{sample}_trimmed1.fq.gz",
        output:
            temp("reads/{sample}_trimmed2.fq.gz"),
        params:
            extra=P["cutadapt_params2"],
        threads: THREADS
        log:
            out_log="logs/cutadapt_r2/{sample}.log",
            err_log="logs/cutadapt_r2/{sample}.err",
        shell:
            """
            echo "Command: cutadapt {params.extra} --cores {threads} -o {output} {input}" > {log.out_log}
            cutadapt {params.extra} --cores {threads} -o {output} {input} >> {log.out_log} 2> {log.err_log}
            """


def trimmed_reads(wildcards):
    """Final trimmed reads: round 2 output if configured, otherwise round 1.

    Replaces the old ``move_trimmed_files`` rule, which ``mv``-ed the round-1
    output away and therefore forced Snakemake to re-run trimming every time.
    """
    round_ = 2 if P["cutadapt_params2"] else 1
    return f"reads/{wildcards.sample}_trimmed{round_}.fq.gz"
