# tRNA and repeat annotation built from their primary sources for the selected
# assembly (previously: pre-built RDS files of unknown provenance bundled in
# annotation/{organism}/rds_files):
#   tRNA     - GtRNAdb archive (BED, high-confidence set, name map, mature tRNAs)
#   repeats  - UCSC RepeatMasker table (rmsk.txt.gz)
#   names    - UCSC chromAlias table, to translate UCSC names (chr1_KI270713v1_random)
#              into the genome's names (KI270713.1)

from clips4u.genome import resolve_annotation_sources

ANNOT_SRC = resolve_annotation_sources(P)
ANNOT_SRC_FILES = {"trna": "trna.tar.gz", "rmsk": "rmsk.txt.gz", "chrom_alias": "chrom_alias.txt"}
if not ANNOT_SRC["trna"] or not ANNOT_SRC["rmsk"]:
    print(
        "WARNING: no "
        + " / ".join(k for k in ("trna", "rmsk") if not ANNOT_SRC[k])
        + " annotation source (custom genome or 'none'); set trna_source / rmsk_source "
        "to annotate tRNAs / repeats.",
        file=sys.stderr,
    )


def annotation_source_file(kind):
    if not ANNOT_SRC[kind]:
        return []
    return os.path.join(REF["annot_sources_dir"], ANNOT_SRC_FILES[kind])


rule fetch_annotation_source:
    output:
        os.path.join(REF["annot_sources_dir"], "{srcfile}"),
    wildcard_constraints:
        srcfile="|".join(re.escape(f) for f in ANNOT_SRC_FILES.values()),
    params:
        url=lambda wc: ANNOT_SRC[{v: k for k, v in ANNOT_SRC_FILES.items()}[wc.srcfile]],
        script=os.path.join(workflow.basedir, "scripts", "download_reference.py"),
    log:
        os.path.join(GENOME_LOGS, "fetch_{srcfile}.log"),
    retries: 2
    shell:
        "python {params.script} --url '{params.url}' --output {output} > {log} 2>&1"


rule build_trna_table:
    input:
        archive=annotation_source_file("trna"),
        alias=annotation_source_file("chrom_alias"),
        fai=REF["fai"],
        script=os.path.join(workflow.basedir, "scripts", "build_annotation_table.py"),
    output:
        REF["trna_table"],
    params:
        archive=lambda wc, input: f"--archive {input.archive}" if input.archive else "",
        alias=lambda wc, input: f"--chrom-alias {input.alias}" if input.alias else "",
        extract=os.path.join(REF["annot_sources_dir"], "trna"),
    log:
        os.path.join(GENOME_LOGS, "build_trna_table.log"),
    shell:
        """
        python {input.script} trna {params.archive} {params.alias} --fai {input.fai} \
            --extract-dir {params.extract} --output {output} > {log} 2>&1
        """


rule build_repeats_table:
    input:
        rmsk=annotation_source_file("rmsk"),
        alias=annotation_source_file("chrom_alias"),
        fai=REF["fai"],
        script=os.path.join(workflow.basedir, "scripts", "build_annotation_table.py"),
    output:
        REF["repeats_table"],
    params:
        rmsk=lambda wc, input: f"--rmsk {input.rmsk}" if input.rmsk else "",
        alias=lambda wc, input: f"--chrom-alias {input.alias}" if input.alias else "",
    log:
        os.path.join(GENOME_LOGS, "build_repeats_table.log"),
    shell:
        """
        python {input.script} rmsk {params.rmsk} {params.alias} --fai {input.fai} \
            --output {output} > {log} 2>&1
        """


rule annotation_table_to_rds:
    input:
        table=os.path.join(REF["genome_dir"], "{kind}_annotation.tsv.gz"),
        script=os.path.join(workflow.basedir, "scripts", "annotation_table_to_rds.R"),
    output:
        os.path.join(REF["genome_dir"], "{kind}_annotation.rds"),
    wildcard_constraints:
        kind="trna|repeats",
    log:
        os.path.join(GENOME_LOGS, "{kind}_annotation_rds.log"),
    shell:
        "Rscript {input.script} {input.table} {output} > {log} 2>&1"
