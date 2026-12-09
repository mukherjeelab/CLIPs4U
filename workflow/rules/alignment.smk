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
            extra=P["star_map_params"],
        threads: THREADS
        resources:
            mem_mb=40000,
        log:
            out_log="logs/star_ali/{sample}.log",
            err_log="logs/star_ali/{sample}.err",
        shell:
            """
            STAR {params.extra} --runThreadN {threads} --genomeDir {params.index} \
                --outFileNamePrefix {params.prefix} --readFilesIn {input.reads} > {log.out_log} 2> {log.err_log}
            samtools view -F 4 -h {output.bam} 2>> {log.err_log} \
                | samtools sort -@ {threads} -O SAM -T ali/{wildcards.sample}.sorttmp -o {output.sam} - 2>> {log.err_log}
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
            extra=P["bowtie_map_params"],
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
