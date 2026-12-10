# Reference genome, annotation and aligner indexes.
#
# These used to be produced by Python code executed while Snakemake was
# *parsing* the workflow (so even a dry run downloaded the genome and built
# indexes, and failures were only printed). They are now regular rules whose
# outputs live in ``resources_dir`` (default: <CLIPs4U>/resources, git-ignored)
# and are shared between projects.

from clips4u.aligners import HISAT3N_BASE_CHANGE, NGM_KMER, NGM_KMER_SKIP
from clips4u.genome import merge_cli_params

# indexes ignore the FASTA timestamp (ancient); a changed reference content gets a new directory
# (extended reference: EXTREF_VERSION in the directory name, see rules/extended_reference.smk)

GENOME_LOGS = os.path.join(REF["genome_dir"], "logs")


if GENCODE:

    rule download_genome:
        output:
            REF["genome"],
        params:
            url=GENCODE["genome_url"],
            md5=GENCODE["md5_url"],
            script=os.path.join(workflow.basedir, "scripts", "download_reference.py"),
        log:
            os.path.join(GENOME_LOGS, "download_genome.log"),
        retries: 2
        shell:
            "python {params.script} --url {params.url} --md5-url {params.md5} --output {output} > {log} 2>&1"

    rule download_gtf:
        output:
            REF["gtf"],
        params:
            url=GENCODE["gtf_url"],
            md5=GENCODE["md5_url"],
            script=os.path.join(workflow.basedir, "scripts", "download_reference.py"),
        log:
            os.path.join(GENOME_LOGS, "download_gtf.log"),
        retries: 2
        shell:
            "python {params.script} --url {params.url} --md5-url {params.md5} --output {output} > {log} 2>&1"

else:

    rule link_user_genome:
        input:
            fasta=P["genome_fasta"],
        output:
            REF["genome"],
        shell:
            """
            case "{input.fasta}" in
                *.gz) gzip -dc "{input.fasta}" > {output} ;;
                *) ln -sf "$(readlink -f {input.fasta})" {output} ;;
            esac
            """

    rule link_user_gtf:
        input:
            gtf=P["gtf"],
        output:
            REF["gtf"],
        shell:
            """
            case "{input.gtf}" in
                *.gz) gzip -dc "{input.gtf}" > {output} ;;
                *) ln -sf "$(readlink -f {input.gtf})" {output} ;;
            esac
            """


rule faidx_genome:
    input:
        REF["genome"],
    output:
        REF["fai"],
    log:
        os.path.join(GENOME_LOGS, "faidx.log"),
    shell:
        "samtools faidx {input} > {log} 2>&1"


rule genome_2bit:
    input:
        REF["genome"],
    output:
        REF["genome_2bit"],
    log:
        os.path.join(GENOME_LOGS, "fa_to_2bit.log"),
    shell:
        "faToTwoBit {input} {output} > {log} 2>&1"


rule main_annotation_rds:
    input:
        gtf=REF["gtf"],
        script=os.path.join(workflow.basedir, "scripts", "prepareAnnotFilesFromGtf.R"),
    output:
        REF["main_annot"],
    log:
        os.path.join(GENOME_LOGS, "main_annotation_rds.log"),
    shell:
        "Rscript {input.script} {input.gtf} {output} > {log} 2>&1"


if not REF["bowtie_index_user"]:

    rule bowtie_index:
        input:
            fasta=ancient(REF["ref_fasta"]),
        output:
            touch(os.path.join(REF["bowtie_index"], "index.done")),
        params:
            prefix=os.path.join(REF["bowtie_index"], "bwt"),
            extra=P["bowtie_index_params"].replace(",", " "),
        threads: THREADS
        log:
            os.path.join(REF["ref_dir"], "logs", "bowtie_index.log"),
        shell:
            "bowtie-build --threads {threads} {params.extra} -f {input.fasta} {params.prefix} > {log} 2>&1"


if not REF["bowtie2_index_user"]:

    rule bowtie2_index:
        input:
            fasta=ancient(REF["ref_fasta"]),
        output:
            touch(os.path.join(REF["bowtie2_index"], "index.done")),
        params:
            prefix=os.path.join(REF["bowtie2_index"], "bt2"),
            extra=P["bowtie2_index_params"].replace(",", " "),
        threads: THREADS
        log:
            os.path.join(REF["ref_dir"], "logs", "bowtie2_index.log"),
        shell:
            "bowtie2-build --threads {threads} {params.extra} -f {input.fasta} {params.prefix} > {log} 2>&1"


if P["aligner"] == "hisat3n":

    rule hisat3n_index:
        input:
            fasta=ancient(REF["ref_fasta"]),
        output:
            touch(os.path.join(REF["hisat3n_index"], "index.done")),
        params:
            prefix=os.path.join(REF["hisat3n_index"], "h3n"),
            base_change=HISAT3N_BASE_CHANGE[P["CONVERSION"]],
        threads: THREADS
        log:
            os.path.join(REF["ref_dir"], "logs", "hisat3n_index.log"),
        shell:
            "hisat-3n-build --base-change {params.base_change} -p {threads} {input.fasta} {params.prefix} > {log} 2>&1"


if P["aligner"] == "ngm":

    rule ngm_index:
        # NextGenMap writes its index next to the FASTA on the first run; built once here so that
        # parallel samples do not race to create it
        input:
            fasta=ancient(REF["ref_fasta"]),
        output:
            touch(os.path.join(REF["ngm_index"], "index.done")),
        params:
            kmer=f"-k {NGM_KMER} --kmer-skip {NGM_KMER_SKIP}",
            dummy=os.path.join(REF["ngm_index"], "dummy.fa"),
        threads: THREADS
        log:
            os.path.join(REF["ref_dir"], "logs", "ngm_index.log"),
        shell:
            """
            mkdir -p $(dirname {params.dummy})
            printf '>d\nACGTACGTACGTACGTACGT\n' > {params.dummy}
            ngm {params.kmer} -t {threads} --no-progress -r {input.fasta} -q {params.dummy} -o /dev/null > {log} 2>&1
            """


if not REF["star_index_user"]:

    rule star_index:
        input:
            fasta=ancient(REF["ref_fasta"]),
            gtf=ancient(REF["gtf"]),
        output:
            touch(os.path.join(REF["star_index"], "index.done")),
        params:
            outdir=REF["star_index"],
            extra=merge_cli_params(
                "--runMode genomeGenerate --sjdbOverhang 100", P["star_index_params"]
            ),
        threads: THREADS
        resources:
            mem_mb=40000,
        log:
            os.path.join(REF["ref_dir"], "logs", "star_index.log"),
        shell:
            """
            STAR {params.extra} --runThreadN {threads} --genomeDir {params.outdir} \
                --genomeFastaFiles {input.fasta} --sjdbGTFfile {input.gtf} \
                --outFileNamePrefix {params.outdir}/ > {log} 2>&1
            """


def bowtie_index_input(wildcards):
    return [] if REF["bowtie_index_user"] else [os.path.join(REF["bowtie_index"], "index.done")]


def bowtie2_index_input(wildcards):
    return [] if REF["bowtie2_index_user"] else [os.path.join(REF["bowtie2_index"], "index.done")]


def hisat3n_index_input(wildcards):
    return [os.path.join(REF["hisat3n_index"], "index.done")]


def ngm_index_input(wildcards):
    return [os.path.join(REF["ngm_index"], "index.done")]


def star_index_input(wildcards):
    return [] if REF["star_index_user"] else [os.path.join(REF["star_index"], "index.done")]


def rep_index_input(wildcards):
    return [] if REF["rep_idx_user"] else [os.path.join(REF["rep_idx"], "index.done")]
