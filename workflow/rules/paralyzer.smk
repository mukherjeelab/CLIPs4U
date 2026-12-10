from clips4u.paralyzer import ini_config


rule prepare_paralyzer_ini:
    input:
        sam=paralyzer_sam,
        genome_2bit=REF["ref_2bit"],
    output:
        ini="PARalyzer/{sample}.ini",
    params:
        cfg=ini_config(P),
        out_prefix="PARalyzer/{sample}",
    script:
        "../scripts/write_paralyzer_ini.py"


rule run_paralyzer:
    input:
        ini="PARalyzer/{sample}.ini",
        sam=paralyzer_sam,
        genome_2bit=REF["ref_2bit"],
    output:
        distr="PARalyzer/{sample}.distribution",
        groups="PARalyzer/{sample}.groups",
        clusters="PARalyzer/{sample}.clusters",
        sam=temp("PARalyzer/{sample}_PARalyzer_Utilized.sam"),
    params:
        mem=P["paralyzer_memory"] or "4G",
    log:
        out_log="logs/PARalyzer/{sample}.log",
        err_log="logs/PARalyzer/{sample}.err",
    shell:
        "PARalyzer {params.mem} {input.ini} > {log.out_log} 2> {log.err_log}"


rule sort_paralyzer_reads:
    input:
        "PARalyzer/{sample}_PARalyzer_Utilized.sam",
    output:
        bam="PARalyzer/{sample}_PARalyzer_Utilized.bam",
        bai="PARalyzer/{sample}_PARalyzer_Utilized.bam.bai",
    threads: min(4, THREADS)
    log:
        "logs/PARalyzer/{sample}_sort.log",
    shell:
        """
        samtools sort -@ {threads} -T PARalyzer/{wildcards.sample}.sorttmp -o {output.bam} {input} > {log} 2>&1
        samtools index {output.bam} >> {log} 2>&1
        """


rule calc_conv_stats:
    input:
        bam="PARalyzer/{sample}_PARalyzer_Utilized.bam",
        bai="PARalyzer/{sample}_PARalyzer_Utilized.bam.bai",
        groups="PARalyzer/{sample}.groups",
        clusters="PARalyzer/{sample}.clusters",
        genome=REF["ref_fasta"],
        fai=REF["ref_fai"],
    output:
        groups="stats/{sample}_groups_conv_stats.tsv",
        clusters="stats/{sample}_clusters_conv_stats.tsv",
    params:
        script=os.path.join(workflow.basedir, "scripts", "add_conv_stats.py"),
        conv=P["CONVERSION"],
    threads: THREADS
    log:
        "logs/conv_stats/{sample}.log",
    shell:
        """
        python {params.script} --bamfile {input.bam} --groups {input.groups} --clusters {input.clusters} \
            --genome {input.genome} --threads {threads} --conv "{params.conv}" \
            --out-groups {output.groups} --out-clusters {output.clusters} > {log} 2>&1
        """
