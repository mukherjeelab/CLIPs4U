# Alignments given to PARalyzer (workflow/lib/clips4u/convmask.py):
#   * mask_conversions (Phase 2.5): conversions at probable false-positive sites are reverted
#       resources/<genome>/conversion_mask/dbsnp_common_<TC|GA>.bed.gz   SNVs mimicking the conversion
#       resources/<genome>/extra_contigs_<set>/modification_sites.bed     MODOMICS sites (contigs + tRNA genes)
#   * discard_small_rna (Phase 2.6): sense alignments on tRNA / rRNA genes and contigs are dropped
#       <reference>/small_rna_regions.bed
#   ali/{sample}.filtered.sam (temp), qc/alignment_filter/{sample}.tsv

from clips4u.convmask import modomics_url
from clips4u.genome import resolve_mask_sources

MASK = resolve_mask_sources(P)
FILTER_ALIGNMENTS = MASK["enabled"] or P["discard_small_rna"]
MODOMICS_FILES = {
    "trna_hs": modomics_url("tRNA", "hs"),
    "trna_mm": modomics_url("tRNA", "mm"),
    "rrna_hs": modomics_url("rRNA", "hs"),
    "modifications": modomics_url("modifications"),
}

if P["discard_small_rna"]:

    rule build_small_rna_regions:
        input:
            gtf=REF["gtf"],
            trna=REF["trna_table"],
            repeats=REF["repeats_table"],
            manifest=REF["ext_manifest"] if REF["extended"] else [],
            script=os.path.join(workflow.basedir, "scripts", "build_small_rna_regions.py"),
        output:
            REF["small_rna_regions"],
        params:
            manifest=lambda wc, input: f"--manifest {input.manifest}" if input.manifest else "",
        log:
            REF["small_rna_regions"] + ".log",
        shell:
            """
            python {input.script} --gtf {input.gtf} --trna-table {input.trna} --repeats-table {input.repeats} \
                {params.manifest} --output {output} > {log} 2>&1
            """

if MASK["enabled"]:

    if MASK["snp"]:

        if MASK["snp_default"]:

            rule fetch_dbsnp_common:
                output:
                    REF["dbsnp_vcf"],
                params:
                    url=MASK["snp"],
                    script=os.path.join(workflow.basedir, "scripts", "download_reference.py"),
                log:
                    os.path.join(GENOME_LOGS, "fetch_dbsnp_common.log"),
                retries: 2
                shell:
                    "python {params.script} --url {params.url} --md5-url {params.url}.md5 --output {output} > {log} 2>&1"

            SNP_VCF = REF["dbsnp_vcf"]
            SNP_SITES = REF["dbsnp_sites"]
            SNP_LOG = os.path.join(GENOME_LOGS, "dbsnp_sites.log")
        else:
            SNP_VCF = MASK["snp"]
            SNP_SITES = "mask/snp_sites.bed.gz"
            SNP_LOG = "logs/alignment_filter/snp_sites.log"

        rule build_snp_sites:
            input:
                vcf=SNP_VCF,
                fai=REF["fai"],  # SNPs only concern genome sequences (not the contigs)
                alias=annotation_source_file("chrom_alias"),
                script=os.path.join(workflow.basedir, "scripts", "build_snp_sites.py"),
            output:
                bed=SNP_SITES,
                tbi=SNP_SITES + ".tbi",
            params:
                conv=P["CONVERSION"],
                label="snp:dbSNP" if MASK["snp_default"] else "snp:snp_source",
                alias=lambda wc, input: f"--alias {input.alias}" if input.alias else "",
            log:
                SNP_LOG,
            shell:
                """
                python {input.script} --vcf {input.vcf} --conversion "{params.conv}" --fai {input.fai} \
                    {params.alias} --label {params.label} --output {output.bed} > {log} 2>&1
                """

    if MASK["modomics"]:

        rule fetch_modomics:
            output:
                os.path.join(REF["modomics_dir"], "{name}.json"),
            params:
                url=lambda wc: MODOMICS_FILES[wc.name],
                script=os.path.join(workflow.basedir, "scripts", "download_reference.py"),
            wildcard_constraints:
                name="|".join(MODOMICS_FILES),
            log:
                os.path.join(GENOME_LOGS, "fetch_modomics_{name}.log"),
            retries: 2
            shell:
                "python {params.script} --url '{params.url}' --output {output} > {log} 2>&1"

        rule build_modification_sites:
            input:
                mods=os.path.join(REF["modomics_dir"], "modifications.json"),
                trna=[os.path.join(REF["modomics_dir"], f"trna_{o}.json") for o in ("hs", "mm")],
                rrna=os.path.join(REF["modomics_dir"], "rrna_hs.json"),
                contigs=REF["ext_contigs"],
                copies=REF["ext_copies"],
                script=os.path.join(workflow.basedir, "scripts", "build_modification_sites.py"),
            output:
                bed=REF["modification_sites"],
                summary=REF["modification_sites"].replace(".bed", ".tsv"),
            log:
                os.path.join(REF["ext_contigs_dir"], "build_modification_sites.log"),
            shell:
                """
                python {input.script} --modifications {input.mods} --trna {input.trna} --rrna {input.rrna} \
                    --contigs {input.contigs} --copies {input.copies} \
                    --output {output.bed} --summary {output.summary} > {log} 2>&1
                """

if FILTER_ALIGNMENTS:

    def _mask_inputs(wildcards):
        out = {"sam": f"ali/{wildcards.sample}.aligned.mapped.sorted.sam", "fai": REF["fai"]}
        if P["discard_small_rna"]:
            out["discard"] = REF["small_rna_regions"]
        if MASK["snp"]:
            out["snp"] = SNP_SITES
        if MASK["modomics"]:
            out["mods"] = REF["modification_sites"]
        if MASK["vcf"]:
            out["vcf"] = MASK["vcf"]
            alias = annotation_source_file("chrom_alias")
            if alias:
                out["alias"] = alias
        if MASK["bed"]:
            out["bed"] = MASK["bed"]
        return out

    def _mask_args(wildcards, input):
        args = []
        masks = ([input.snp] if "snp" in input.keys() else []) + (list(input.bed) if "bed" in input.keys() else [])
        if masks:
            args.append("--mask " + " ".join(masks))
        if "mods" in input.keys():
            args.append(f"--modifications {input.mods}")
        if "vcf" in input.keys():
            args.append("--vcf " + " ".join(input.vcf) + f" --fai {input.fai}")
            if "alias" in input.keys():
                args.append(f"--alias {input.alias}")
        if "discard" in input.keys():
            args.append(f"--discard-regions {input.discard}")
        return " ".join(args)

    rule filter_alignments:
        input:
            unpack(_mask_inputs),
            script=os.path.join(workflow.basedir, "scripts", "filter_alignments.py"),
        output:
            sam=temp("ali/{sample}.filtered.sam"),
            stats="qc/alignment_filter/{sample}.tsv",
        params:
            conv=P["CONVERSION"],
            args=_mask_args,
        log:
            "logs/alignment_filter/{sample}.log",
        shell:
            """
            python {input.script} --sam {input.sam} --output {output.sam} --stats {output.stats} \
                --conversion "{params.conv}" {params.args} > {log} 2>&1
            """


def paralyzer_sam(wildcards):
    """Alignments given to PARalyzer: filtered (mask_conversions / discard_small_rna) or as aligned."""
    if FILTER_ALIGNMENTS:
        return f"ali/{wildcards.sample}.filtered.sam"
    return f"ali/{wildcards.sample}.aligned.mapped.sorted.sam"
