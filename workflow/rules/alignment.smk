from clips4u.aligners import (bowtie2_params, bowtie_params, conversion_aware, hisat3n_params, ngm_params,
                              select_args, star_params, uses_selection)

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
                | python {params.script} {params.select} --threads $(( {threads} / 2 > 0 ? {threads} / 2 : 1 )) --stats {log.select} 2>> {log.err_log} \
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
                | python {params.script} {params.select} --threads $(( {threads} / 2 > 0 ? {threads} / 2 : 1 )) --stats {log.select} 2> {log.out_log} \
                | samtools sort -@ {threads} -O SAM -T ali/{wildcards.sample}.sorttmp -o {output.sam} - 2>> {log.out_log}
            """

elif P["aligner"] == "hisat3n":

    rule genome_alignment_hisat3n:
        # experimental (Phase 3.3c): three-letter alignment, never soft-clips (--no-softclip)
        input:
            reads=reads_for_alignment,
            index=hisat3n_index_input,
        output:
            sam=temp("ali/{sample}.aligned.mapped.sorted.sam"),
        params:
            index=os.path.join(REF.get("hisat3n_index", ""), "h3n"),
            extra=hisat3n_params(P),
            select=select_args(P),
            script=SELECT_SCRIPT,
        threads: THREADS
        log:
            err_log="logs/hisat3n_ali/{sample}.err",
            out_log="logs/hisat3n_ali/{sample}.log",
            select="logs/align_select/{sample}.tsv",
        shell:
            """
            hisat-3n {params.extra} -p {threads} -x {params.index} -U {input.reads} 2> {log.err_log} \
                | python {params.script} {params.select} --threads $(( {threads} / 2 > 0 ? {threads} / 2 : 1 )) --stats {log.select} 2> {log.out_log} \
                | samtools sort -@ {threads} -O SAM -T ali/{wildcards.sample}.sorttmp -o {output.sam} - 2>> {log.out_log}
            """

elif P["aligner"] == "ngm":

    rule genome_alignment_ngm:
        # experimental (Phase 3.3b): NextGenMap with SLAM-seq (T>C) scoring, end-to-end
        input:
            reads=reads_for_alignment,
            index=ngm_index_input,
            fasta=REF["ref_fasta"],
        output:
            sam=temp("ali/{sample}.aligned.mapped.sorted.sam"),
            raw=temp("ali/{sample}.ngm.sam"),
        params:
            extra=ngm_params(P),
            select=select_args(P),
            script=SELECT_SCRIPT,
        threads: THREADS
        log:
            err_log="logs/ngm_ali/{sample}.err",
            out_log="logs/ngm_ali/{sample}.log",
            select="logs/align_select/{sample}.tsv",
        shell:
            """
            ngm {params.extra} -t {threads} --no-progress -r {input.fasta} -q {input.reads} -o {output.raw} > {log.err_log} 2>&1
            python {params.script} {params.select} --threads {threads} --input {output.raw} --stats {log.select} 2> {log.out_log} \
                | samtools sort -@ {threads} -O SAM -T ali/{wildcards.sample}.sorttmp -o {output.sam} - 2>> {log.out_log}
            """

elif uses_selection(P):

    rule genome_alignment_bowtie:
        # experimental (Phase 3.3a): all alignments with up to max_mismatches + max_conversions
        # mismatches, conversions counted separately by the selection step
        input:
            reads=reads_for_alignment,
            index=bowtie_index_input,
        output:
            sam=temp("ali/{sample}.aligned.mapped.sorted.sam"),
        params:
            index=os.path.join(REF["bowtie_index"], "bwt"),
            extra=bowtie_params(P),
            select=select_args(P),
            script=SELECT_SCRIPT,
        threads: THREADS
        log:
            out_log="logs/bowtie_ali/{sample}.log",
            err_log="logs/bowtie_ali/{sample}.err",
            select="logs/align_select/{sample}.tsv",
        shell:
            """
            bowtie {params.extra} -p {threads} -x {params.index} -f {input.reads} 2> {log.err_log} \
                | python {params.script} {params.select} --threads $(( {threads} / 2 > 0 ? {threads} / 2 : 1 )) --stats {log.select} 2> {log.out_log} \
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
