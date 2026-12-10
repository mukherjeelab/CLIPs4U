from clips4u.aligners import bowtie2_params, bowtie_params, select_args, star_params

SELECT_SCRIPT = os.path.join(workflow.basedir, "scripts", "select_alignments.py")


if P["aligner"] == "star":

    rule genome_alignment_star:
        input:
            reads=reads_for_alignment,
            index=star_index_input,
        output:
            sam=temp("ali/{sample}.aligned.mapped.sorted.sam"),
            bam=temp("ali/{sample}.Aligned.out.bam"),
        params:
            # trailing dot: STAR writes ali/<sample>.Log.final.out, which is
            # the file the final report reads (previously ali/<sample>Log...)
            prefix="ali/{sample}.",
            index=REF["star_index"],
            extra=star_params(P),
            select=select_args(P, "star"),
            script=SELECT_SCRIPT,
        threads: THREADS
        resources:
            mem_mb=40000,
        log:
            out_log="logs/star_ali/{sample}.log",
            err_log="logs/star_ali/{sample}.err",
            # soft-clip / gap checks (STAR applies the mismatch and multimapper limits itself)
            select="logs/align_select/{sample}.tsv",
        shell:
            """
            STAR {params.extra} --runThreadN {threads} --genomeDir {params.index} \
                --outFileNamePrefix {params.prefix} --readFilesIn {input.reads} > {log.out_log} 2> {log.err_log}
            samtools view -h {output.bam} 2>> {log.err_log} \
                | python {params.script} {params.select} --stats {log.select} 2>> {log.err_log} \
                | samtools sort -@ {threads} -O SAM -T ali/{wildcards.sample}.sorttmp -o {output.sam} - 2>> {log.err_log}
            """

elif P["aligner"] == "bowtie2":

    rule genome_alignment_bowtie2:
        input:
            reads=reads_for_alignment,
            index=bowtie2_index_input,
        output:
            sam=temp("ali/{sample}.aligned.mapped.sorted.sam"),
        params:
            index=os.path.join(REF["bowtie2_index"], "bt2"),
            extra=bowtie2_params(P),
            select=select_args(P, "bowtie2"),
            script=SELECT_SCRIPT,
        threads: THREADS
        log:
            err_log="logs/bowtie2_ali/{sample}.err",
            out_log="logs/bowtie2_ali/{sample}.log",
            # read counts for the report: aligned / unaligned / suppressed multimappers / rejected
            select="logs/align_select/{sample}.tsv",
        shell:
            """
            bowtie2 {params.extra} -p {threads} -x {params.index} -U {input.reads} 2> {log.err_log} \
                | python {params.script} {params.select} --stats {log.select} 2> {log.out_log} \
                | samtools sort -@ {threads} -O SAM -T ali/{wildcards.sample}.sorttmp -o {output.sam} - 2>> {log.out_log}
            """

else:

    rule genome_alignment_bowtie:
        input:
            reads=reads_for_alignment,
            index=bowtie_index_input,
        output:
            sam=temp("ali/{sample}.aligned.mapped.sorted.sam"),
        params:
            index=os.path.join(REF["bowtie_index"], "bwt"),
            extra=bowtie_params(P),
        threads: THREADS
        log:
            # stderr holds the alignment summary parsed by the final report
            out_log="logs/bowtie_ali/{sample}.log",
            err_log="logs/bowtie_ali/{sample}.err",
        shell:
            """
            bowtie {params.extra} -p {threads} -x {params.index} -f {input.reads} 2> {log.err_log} \
                | samtools view -h -F 4 - 2> {log.out_log} \
                | samtools sort -@ {threads} -O SAM -T ali/{wildcards.sample}.sorttmp -o {output.sam} - 2>> {log.out_log}
            """
