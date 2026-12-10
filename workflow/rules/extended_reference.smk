# Extended reference: genome (+ optional masking of genomic copies) + contigs of
# mature small RNAs (Phase 2.3; see workflow/lib/clips4u/extref.py).
#
#   extra_contigs_<set>/contigs.fa, contigs.tsv, genomic_copies.bed   (per contig set)
#   ext_<set>_<mode>/genome.fa(.fai), genome.2bit, masked_regions.bed (per masking mode)
#   ext_<set>_<mode>/bowtie_index, star_index                         (rules/genomes_indexes.smk)

from clips4u.genome import resolve_extended_sources

if REF["extended"]:
    EXT_SRC = resolve_extended_sources(P)
    EXT_SOURCES_DIR = os.path.join(REF["genome_dir"], "extended_sources")

    if EXT_SRC["rrna45s"]:

        rule fetch_rrna45s_record:
            output:
                os.path.join(EXT_SOURCES_DIR, "rrna45s.txt"),
            params:
                url=EXT_SRC["rrna45s"],
                script=os.path.join(workflow.basedir, "scripts", "download_reference.py"),
            log:
                os.path.join(GENOME_LOGS, "fetch_rrna45s_record.log"),
            retries: 2
            shell:
                "python {params.script} --url '{params.url}' --output {output} > {log} 2>&1"

    def _ext_inputs(wildcards):
        out = {"genome": REF["genome"], "fai": REF["fai"], "gtf": REF["gtf"]}
        cls = P["extra_contigs"]
        # both tables always exist (empty without a trna_source / rmsk_source)
        if "trna" in cls:
            out["trna_table"] = REF["trna_table"]
        if "rrna45s" in cls:
            out["repeats_table"] = REF["repeats_table"]
        if EXT_SRC["rrna45s"]:
            out["rrna45s"] = os.path.join(EXT_SOURCES_DIR, "rrna45s.txt")
        if P["extra_contigs_fasta"]:
            out["user_fasta"] = P["extra_contigs_fasta"]
        return out

    def _opt(flag, key):
        return lambda wc, input: f"{flag} {input[key]}" if key in input.keys() else ""

    rule build_extra_contigs:
        input:
            unpack(_ext_inputs),
            script=os.path.join(workflow.basedir, "scripts", "build_extra_contigs.py"),
        output:
            fasta=REF["ext_contigs"],
            manifest=REF["ext_manifest"],
            copies=REF["ext_copies"],
            gtf=REF["ext_contigs_gtf"],
        params:
            classes=",".join(P["extra_contigs"]) or "none",
            organism=P["organism"],
            flank=P["genomic_copy_flank"],
            trna=_opt("--trna-table", "trna_table"),
            repeats=_opt("--repeats-table", "repeats_table"),
            rrna45s=_opt("--rrna45s", "rrna45s"),
            user=_opt("--user-fasta", "user_fasta"),
        log:
            os.path.join(REF["ext_contigs_dir"], "build_extra_contigs.log"),
        shell:
            """
            python {input.script} --classes {params.classes} --organism {params.organism} \
                --genome {input.genome} --gtf {input.gtf} {params.trna} {params.repeats} {params.rrna45s} \
                {params.user} --flank {params.flank} \
                --fasta {output.fasta} --manifest {output.manifest} --copies {output.copies} \
                --gtf-out {output.gtf} > {log} 2>&1
            """

    # Expensive steps ignore input timestamps (ancient): identical contigs re-created later must not
    # rebuild the genome and the aligner indexes. Content changes are signalled by EXTREF_VERSION,
    # which is part of the reference directory name (not a param: a new param would invalidate
    # every existing reference once).
    rule build_extended_genome:
        input:
            genome=ancient(REF["genome"]),
            fai=ancient(REF["fai"]),
            contigs=ancient(REF["ext_contigs"]),
            copies=ancient(REF["ext_copies"]),
            script=ancient(os.path.join(workflow.basedir, "scripts", "build_extended_genome.py")),
        output:
            fasta=REF["ref_fasta"],
            masked=REF["ext_masked_bed"],
        params:
            mode=P["genomic_copy_masking"],
        log:
            os.path.join(REF["ext_dir"], "build_extended_genome.log"),
        shell:
            """
            python {input.script} --genome {input.genome} --contigs {input.contigs} --copies {input.copies} \
                --mode {params.mode} --output {output.fasta} --masked-bed {output.masked} > {log} 2>&1
            """

    rule faidx_extended_genome:
        input:
            ancient(REF["ref_fasta"]),
        output:
            REF["ref_fai"],
        shell:
            "samtools faidx {input}"

    rule extended_genome_2bit:
        input:
            ancient(REF["ref_fasta"]),
        output:
            REF["ref_2bit"],
        shell:
            "faToTwoBit {input} {output}"

    rule extended_gtf:
        # GTF of the genome + records of the contigs (annotation, STAR splice junctions, rank check)
        input:
            gtf=REF["gtf"],
            contigs=REF["ext_contigs_gtf"],
        output:
            REF["ref_gtf"],
        shell:
            "cat {input.gtf} {input.contigs} > {output}"

    rule extended_annotation_rds:
        input:
            gtf=REF["ref_gtf"],
            script=os.path.join(workflow.basedir, "scripts", "prepareAnnotFilesFromGtf.R"),
        output:
            REF["ref_main_annot"],
        log:
            os.path.join(REF["ext_contigs_dir"], "main_annotation_rds.log"),
        shell:
            "Rscript {input.script} {input.gtf} {output} > {log} 2>&1"
