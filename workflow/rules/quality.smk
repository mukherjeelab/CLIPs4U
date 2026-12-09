rule fastqc:
    # One FastQC job per sample (previously every job received *all* input
    # files, i.e. N samples -> N^2 FastQC runs).
    input:
        lambda wc: SAMPLES[wc.sample],
    output:
        html="qc/fastqc/{sample}_fastqc.html",
        zip="qc/fastqc/{sample}_fastqc.zip",
    params:
        outdir="qc/fastqc/{sample}_tmp",
    threads: min(2, THREADS)
    log:
        "logs/fastqc/{sample}.log",
    shell:
        """
        rm -rf {params.outdir} && mkdir -p {params.outdir}
        fastqc --quiet -t {threads} --outdir {params.outdir} {input} > {log} 2>&1
        # FastQC names its output after the input file; rename to the sample name
        mv {params.outdir}/*_fastqc.html {output.html}
        mv {params.outdir}/*_fastqc.zip {output.zip}
        rm -rf {params.outdir}
        """
