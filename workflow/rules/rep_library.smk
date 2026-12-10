# Repeat / abundant-RNA filter library and STAR index for the optional rem_rep
# step. Replaces the bundled annotation/{hs,mm}/rep_idx.tar.gz (built from an
# undocumented hg38rep_rRNA.fa); same composition, rebuilt from primary sources
# for the selected organism / GENCODE release:
#   Dfam curated repeat consensus sequences (taxon incl. ancestors),
#   45S pre-rRNA (RefSeq), rRNA + rRNA_pseudogene transcripts of the GTF.

from clips4u.genome import resolve_rep_library_sources

REP_SRC = resolve_rep_library_sources(P)
REP_DIR = REF["rep_library_dir"]

if P["rem_rep"] and REF["extended"] and (REF["rep_idx_user"] or not REP_SRC["exclude_contig_rnas"]):
    print(
        "WARNING: rem_rep is on with the extended reference, but the repeat filter "
        + ("is user-supplied (rep_idx)" if REF["rep_idx_user"] else "includes small RNAs (rep_library_exclude_contig_rnas: False)")
        + ": reads of tRNAs / rRNA / 5S / 7SL / 7SK / Y RNAs / snRNAs may be removed before they reach the ext_* contigs.",
        file=sys.stderr,
    )


def rep_component(name):
    return [] if REP_SRC[name] is None else os.path.join(REP_DIR, f"{name}.fa")


if not REF["rep_idx_user"]:

    if REP_SRC["dfam"] is not None:

        rule fetch_dfam:
            output:
                fasta=os.path.join(REP_DIR, "dfam.fa"),
                version=os.path.join(REP_DIR, "dfam.fa.version"),
            params:
                script=os.path.join(workflow.basedir, "scripts", "fetch_dfam.py"),
                arg=(f"--taxon {REP_SRC['dfam']['taxon']}" if "taxon" in REP_SRC["dfam"]
                     else f"--source '{REP_SRC['dfam'].get('source', '')}'"),
            log:
                os.path.join(GENOME_LOGS, "fetch_dfam.log"),
            retries: 2
            shell:
                "python {params.script} {params.arg} --output {output.fasta} > {log} 2>&1"

    if REP_SRC["rrna45s"] is not None:

        rule fetch_rrna45s:
            output:
                os.path.join(REP_DIR, "rrna45s.fa"),
            params:
                url=REP_SRC["rrna45s"],
                script=os.path.join(workflow.basedir, "scripts", "download_reference.py"),
            log:
                os.path.join(GENOME_LOGS, "fetch_rrna45s.log"),
            retries: 2
            shell:
                "python {params.script} --url '{params.url}' --output {output} > {log} 2>&1"

    rule build_rep_library:
        input:
            dfam=rep_component("dfam"),
            rrna45s=rep_component("rrna45s"),
            gtf=REF["gtf"],
            genome=REF["genome"],
            fai=REF["fai"],
            script=os.path.join(workflow.basedir, "scripts", "build_rep_library.py"),
        output:
            fasta=os.path.join(REP_DIR, "rep_library.fa"),
            summary=os.path.join(REP_DIR, "rep_library_summary.tsv"),
            star_params=os.path.join(REP_DIR, "star_index_params.txt"),
        params:
            dfam=lambda wc, input: f"--dfam {input.dfam}" if input.dfam else "",
            rrna45s=lambda wc, input: f"--rrna45s {input.rrna45s}" if input.rrna45s else "",
            gene_types=REP_SRC["gene_types"],
            exclude="--exclude-contig-rnas" if REP_SRC["exclude_contig_rnas"] else "",
        log:
            os.path.join(GENOME_LOGS, "build_rep_library.log"),
        shell:
            """
            gtf_args=""
            if [ -n "{params.gene_types}" ]; then
                gtf_args="--gtf {input.gtf} --genome {input.genome} --gene-types {params.gene_types}"
            fi
            python {input.script} {params.dfam} {params.rrna45s} $gtf_args {params.exclude} \
                --output {output.fasta} --summary {output.summary} --star-params {output.star_params} > {log} 2>&1
            """

    rule rep_star_index:
        input:
            fasta=os.path.join(REP_DIR, "rep_library.fa"),
            star_params=os.path.join(REP_DIR, "star_index_params.txt"),
        output:
            touch(os.path.join(REF["rep_idx"], "index.done")),
        params:
            outdir=REF["rep_idx"],
        threads: min(8, THREADS)
        log:
            os.path.join(GENOME_LOGS, "rep_star_index.log"),
        shell:
            """
            mkdir -p {params.outdir}
            STAR --runMode genomeGenerate --runThreadN {threads} --genomeDir {params.outdir} \
                --genomeFastaFiles {input.fasta} $(cat {input.star_params}) \
                --outFileNamePrefix {params.outdir}/ > {log} 2>&1
            """
