if P["rem_rep"]:

    rule remove_rep:
        # Map collapsed reads to repetitive elements and keep the unmapped ones.
        # (The old rule had its ``group:`` directive outside the rule body.)
        input:
            reads="reads/{sample}_trimmed_collapsed.fa",
            index=rep_index_input,
        output:
            reads=temp("reads/{sample}_rm_rep.fa"),
            bam="ali/{sample}_reps.bam",
        params:
            prefix="ali/{sample}_rm_rep.",
            index=REF["rep_idx"],
            extra=P["star_rem_reps_params"],
        threads: THREADS
        log:
            out_log="logs/rm_reps/{sample}.log",
            err_log="logs/rm_reps/{sample}.err",
        shell:
            """
            STAR {params.extra} --runThreadN {threads} --genomeDir {params.index} \
                --outFileNamePrefix {params.prefix} --readFilesIn {input.reads} > {log.out_log} 2> {log.err_log}
            mv {params.prefix}Unmapped.out.mate1 {output.reads}
            mv {params.prefix}Aligned.out.bam {output.bam}
            """


def reads_for_alignment(wildcards):
    if P["rem_rep"]:
        return f"reads/{wildcards.sample}_rm_rep.fa"
    return f"reads/{wildcards.sample}_trimmed_collapsed.fa"
