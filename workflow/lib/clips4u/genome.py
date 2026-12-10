"""Reference genome / annotation / index locations.

All paths are computed from the configuration at parse time, so the workflow
no longer needs to download anything (or read ``metadata.json``) while the
DAG is being built. The actual work is done by the rules in
``rules/genomes_indexes.smk``.
"""

from __future__ import annotations

import os
from typing import Any, Mapping

GENCODE_BASE = "https://ftp.ebi.ac.uk/pub/databases/gencode"


def gencode_release_info(organism: str, version: str) -> dict:
    """URLs and file names for a GENCODE release.

    ``version`` is a normalised release string ('45' for human, 'M35' for mouse).
    Fixes the previous behaviour where mouse runs silently downloaded the
    human genome (the human URL and file names were hard-coded).
    """
    if organism == "hs":
        number = int(version)
        species_dir = "Gencode_human"
        assembly = "GRCh38"
        gtf_prefix = f"gencode.v{number}"
        has_basic_primary = number >= 42
    elif organism == "mm":
        number = int(version.lstrip("M"))
        species_dir = "Gencode_mouse"
        assembly = "GRCm39" if number >= 26 else "GRCm38"
        gtf_prefix = f"gencode.vM{number}"
        has_basic_primary = number >= 31
    else:
        raise ValueError(f"No GENCODE release for organism {organism!r}")

    genome_file = f"{assembly}.primary_assembly.genome.fa.gz"
    if has_basic_primary:
        gtf_file = f"{gtf_prefix}.primary_assembly.basic.annotation.gtf.gz"
    else:
        gtf_file = f"{gtf_prefix}.primary_assembly.annotation.gtf.gz"
    release_url = f"{GENCODE_BASE}/{species_dir}/release_{version}"
    return {
        "assembly": assembly,
        "release": version,
        "genome_file": genome_file,
        "gtf_file": gtf_file,
        "genome_url": f"{release_url}/{genome_file}",
        "gtf_url": f"{release_url}/{gtf_file}",
        "md5_url": f"{release_url}/MD5SUMS",
    }


# UCSC / GtRNAdb identifiers of the assemblies GENCODE releases are built on
UCSC_ASSEMBLIES = {
    "GRCh38": {"ucsc": "hg38", "gtrnadb": "Hsapi38"},
    "GRCm39": {"ucsc": "mm39", "gtrnadb": "Mmusc39"},
    "GRCm38": {"ucsc": "mm10", "gtrnadb": "Mmusc10"},
}
UCSC_BASE = "https://hgdownload.soe.ucsc.edu/goldenPath"
GTRNADB_BASE = "https://gtrnadb.ucsc.edu/genomes/eukaryota"


def annotation_sources(assembly: str) -> dict:
    """Default download locations of tRNA (GtRNAdb), RepeatMasker (UCSC rmsk)
    and UCSC chromosome alias tables for a GENCODE assembly."""
    ids = UCSC_ASSEMBLIES[assembly]
    ucsc, gt = ids["ucsc"], ids["gtrnadb"]
    return {
        "trna": f"{GTRNADB_BASE}/{gt}/{ucsc}-tRNAs.tar.gz",
        "rmsk": f"{UCSC_BASE}/{ucsc}/database/rmsk.txt.gz",
        "chrom_alias": f"{UCSC_BASE}/{ucsc}/bigZips/{ucsc}.chromAlias.txt",
    }


def resolve_annotation_sources(cfg: Mapping[str, Any]) -> dict:
    """Where to get the tRNA / repeat annotation and the chromosome alias table.

    Config values ``trna_source``, ``rmsk_source`` and ``chrom_alias_source``:
    ``""`` = default for the GENCODE assembly, ``"none"`` = no annotation,
    anything else = URL or local path. For a user-supplied genome there is no
    default (the assembly is unknown), so ``""`` means ``"none"``.
    """
    defaults = {}
    if not cfg["genome_fasta"]:
        info = gencode_release_info(cfg["organism"], cfg["genome_version"])
        defaults = annotation_sources(info["assembly"])
    resolved = {}
    for key in ("trna", "rmsk", "chrom_alias"):
        value = str(cfg.get(f"{key}_source") or "").strip()
        if value.lower() == "none":
            resolved[key] = None
        elif value:
            resolved[key] = value
        else:
            resolved[key] = defaults.get(key)
    return resolved


def resolve_rep_library_sources(cfg: Mapping[str, Any]) -> dict:
    """Sources of the repeat / abundant-RNA filter library (``rem_rep`` step).

    ``dfam_source``: ``""`` = Dfam API for the organism's taxon, ``"none"``, or a FASTA path/URL.
    ``rrna45s_source``: ``""`` = RefSeq 45S pre-rRNA of the organism (NCBI efetch), ``"none"``, or FASTA path/URL.
    Both do not depend on the assembly, so they also apply to user-supplied genomes.
    """
    from clips4u.replib import DFAM_TAXA, RRNA_45S, efetch_fasta_url

    out = {}
    dfam = str(cfg.get("dfam_source") or "").strip()
    if dfam.lower() == "none":
        out["dfam"] = None
    elif dfam:
        out["dfam"] = {"source": dfam}
    else:
        out["dfam"] = {"taxon": DFAM_TAXA[cfg["organism"]]}
    rrna = str(cfg.get("rrna45s_source") or "").strip()
    if rrna.lower() == "none":
        out["rrna45s"] = None
    else:
        out["rrna45s"] = rrna or efetch_fasta_url(RRNA_45S[cfg["organism"]])
    types = str(cfg.get("rep_library_gene_types") if cfg.get("rep_library_gene_types") is not None else "rRNA,rRNA_pseudogene")
    out["gene_types"] = "" if types.strip().lower() == "none" else types.replace(" ", "")
    # with the extended reference the 45S, rRNA genes and Dfam small-RNA families stay out of the
    # filter, so their reads reach the contigs (rep_library_exclude_contig_rnas)
    out["exclude_contig_rnas"] = bool(cfg.get("rep_library_exclude_contig_rnas"))
    if out["exclude_contig_rnas"]:
        out["rrna45s"] = None
        out["gene_types"] = ""
    return out


def resolve_extended_sources(cfg: Mapping[str, Any]) -> dict:
    """45S source for the extended reference: GenBank record of the RefSeq 45S (sub-features kept),
    a user path/URL from ``rrna45s_source`` (FASTA or GenBank), or None."""
    from clips4u.extref import default_45s_genbank

    rrna = str(cfg.get("rrna45s_source") or "").strip()
    if "rrna45s" not in cfg.get("extra_contigs", []) or rrna.lower() == "none":
        return {"rrna45s": None}
    return {"rrna45s": rrna or default_45s_genbank(cfg["organism"])}


def resolve_mask_sources(cfg: Mapping[str, Any]) -> dict:
    """Sources of the conversion mask (``mask_conversions``).

    ``snp_source``: ``""`` = dbSNP common variants for GRCh38 (NCBI b151; none for other assemblies),
    ``"none"``, or a VCF path/URL. ``modification_source``: ``""`` = MODOMICS (only with the extended
    reference's tRNA / 45S contigs), ``"none"``. ``snp_vcf`` / ``mask_bed``: lists of user files.
    """
    from clips4u.convmask import DBSNP_COMMON

    if not cfg.get("mask_conversions"):
        return {"enabled": False, "snp": None, "snp_default": False, "modomics": False, "vcf": [], "bed": []}
    snp = str(cfg.get("snp_source") or "").strip()
    default = False
    if snp.lower() == "none":
        snp = None
    elif not snp:
        snp = None
        if not cfg.get("genome_fasta"):
            assembly = gencode_release_info(cfg["organism"], cfg["genome_version"])["assembly"]
            snp = DBSNP_COMMON.get(assembly)
            default = snp is not None
    mod = str(cfg.get("modification_source") or "").strip().lower()
    modomics = (mod != "none" and bool(cfg.get("extended_reference"))
                and bool({"trna", "rrna45s"} & set(cfg.get("extra_contigs", []))))
    return {"enabled": True, "snp": snp, "snp_default": default, "modomics": modomics,
            "vcf": list(cfg.get("snp_vcf") or []), "bed": list(cfg.get("mask_bed") or [])}


def merge_cli_params(base: str, override: str) -> str:
    """Merge two ``--key value [value ...]`` command-line strings.

    Options present in ``override`` replace the same options in ``base``
    (STAR refuses duplicated options). Commas are treated as whitespace for
    backwards compatibility with the old config format.
    """

    def parse(text: str) -> "dict[str, list[str]]":
        tokens = (text or "").replace(",", " ").split()
        parsed: dict[str, list[str]] = {}
        key = None
        for token in tokens:
            if token.startswith("--"):
                key = token
                parsed[key] = []
            elif key is None:
                raise ValueError(f"Value {token!r} without a preceding --option in {text!r}")
            else:
                parsed[key].append(token)
        return parsed

    merged = parse(base)
    merged.update(parse(override))
    return " ".join(" ".join([k] + v) for k, v in merged.items())


def genome_id(cfg: Mapping[str, Any]) -> str:
    """Identifier of the reference used as the resources sub-directory name."""
    if cfg["genome_fasta"]:
        stem = os.path.basename(cfg["genome_fasta"])
        for ext in (".gz", ".fasta", ".fa", ".fna"):
            if stem.endswith(ext):
                stem = stem[: -len(ext)]
        return f"custom_{stem}"
    info = gencode_release_info(cfg["organism"], cfg["genome_version"])
    return f"{info['assembly']}_gencode_{info['release']}"


def _rep_suffix(cfg) -> str:
    """Filter library without the contig RNAs is built separately (rep_library_exclude_contig_rnas)."""
    return "_no_contig_rnas" if cfg.get("rep_library_exclude_contig_rnas") else ""


def resource_paths(cfg: Mapping[str, Any], repo_dir: str) -> dict:
    """All reference/derived file paths used by the workflow."""
    gdir = os.path.join(cfg["resources_dir"], genome_id(cfg))
    organism = cfg["organism"]
    paths = {
        "genome_dir": gdir,
        "genome": os.path.join(gdir, "genome.fa"),
        "fai": os.path.join(gdir, "genome.fa.fai"),
        "genome_2bit": os.path.join(gdir, "genome.2bit"),
        "gtf": os.path.join(gdir, "annotation.gtf"),
        "main_annot": os.path.join(gdir, "main_annotation.rds"),
        # built from GtRNAdb / UCSC RepeatMasker by rules/annotation_resources.smk
        "annot_sources_dir": os.path.join(gdir, "annotation_sources"),
        "trna_table": os.path.join(gdir, "trna_annotation.tsv.gz"),
        "repeats_table": os.path.join(gdir, "repeats_annotation.tsv.gz"),
        "trna_annot": os.path.join(gdir, "trna_annotation.rds"),
        "repeats_annot": os.path.join(gdir, "repeats_annotation.rds"),
        # repeat / abundant-RNA filter library and its STAR index (rules/rep_library.smk)
        "rep_library_dir": os.path.join(gdir, "rep_library" + _rep_suffix(cfg)),
    }
    # mapping reference: the genome, or genome + mature small-RNA contigs (rules/extended_reference.smk)
    if cfg.get("extended_reference"):
        from clips4u.extref import EXTREF_VERSION, contig_set_tag

        tag = contig_set_tag(cfg["extra_contigs"], bool(cfg.get("extra_contigs_fasta")))
        cdir = os.path.join(gdir, f"extra_contigs_{tag}")
        # version suffix from v2 on: a bumped EXTREF_VERSION gives a new directory -> rebuild
        vsuffix = "" if EXTREF_VERSION == "1" else f"_v{EXTREF_VERSION}"
        rdir = os.path.join(gdir, f"ext_{tag}_{cfg['genomic_copy_masking']}{vsuffix}")
        paths.update({
            "extended": True,
            "ext_contigs_dir": cdir,
            "ext_contigs": os.path.join(cdir, "contigs.fa"),
            "ext_manifest": os.path.join(cdir, "contigs.tsv"),
            "ext_copies": os.path.join(cdir, "genomic_copies.bed"),
            "ext_contigs_gtf": os.path.join(cdir, "contigs.gtf"),
            "ref_gtf": os.path.join(cdir, "annotation.gtf"),
            "ref_main_annot": os.path.join(cdir, "main_annotation.rds"),
            "ext_dir": rdir,
            "ext_masked_bed": os.path.join(rdir, "masked_regions.bed"),
            "ref_dir": rdir,
            "ref_fasta": os.path.join(rdir, "genome.fa"),
            "ref_fai": os.path.join(rdir, "genome.fa.fai"),
            "ref_2bit": os.path.join(rdir, "genome.2bit"),
        })
    else:
        paths.update({"extended": False, "ref_dir": gdir, "ref_fasta": paths["genome"], "ref_fai": paths["fai"],
                      "ref_2bit": paths["genome_2bit"], "ref_gtf": paths["gtf"],
                      "ref_main_annot": paths["main_annot"]})
    conv = "TC" if cfg.get("CONVERSION", "T>C") == "T>C" else "GA"
    paths.update({
        "mask_dir": os.path.join(gdir, "conversion_mask"),
        "dbsnp_vcf": os.path.join(gdir, "conversion_mask", "dbsnp_common.vcf.gz"),
        "dbsnp_sites": os.path.join(gdir, "conversion_mask", f"dbsnp_common_{conv}.bed.gz"),
        "modomics_dir": os.path.join(gdir, "extended_sources", "modomics"),
    })
    if paths["extended"]:
        paths["modification_sites"] = os.path.join(paths["ext_contigs_dir"], "modification_sites.bed")
        paths["small_rna_regions"] = os.path.join(paths["ext_contigs_dir"], "small_rna_regions.bed")
    else:
        paths["small_rna_regions"] = os.path.join(gdir, "small_rna_regions.bed")
    if cfg["bowtie_index_dir"]:
        paths["bowtie_index"] = cfg["bowtie_index_dir"]
        paths["bowtie_index_user"] = True
    else:
        paths["bowtie_index"] = os.path.join(paths["ref_dir"], "bowtie_index")
        paths["bowtie_index_user"] = False
    if cfg.get("bowtie2_index_dir"):
        paths["bowtie2_index"] = cfg["bowtie2_index_dir"]
        paths["bowtie2_index_user"] = True
    else:
        paths["bowtie2_index"] = os.path.join(paths["ref_dir"], "bowtie2_index")
        paths["bowtie2_index_user"] = False
    from clips4u.aligners import hisat3n_index_name, ngm_index_name

    if cfg.get("CONVERSION") in ("T>C", "G>A"):
        paths["hisat3n_index"] = os.path.join(paths["ref_dir"], hisat3n_index_name(cfg))
    paths["ngm_index"] = os.path.join(paths["ref_dir"], ngm_index_name())
    if cfg["star_index_dir"]:
        paths["star_index"] = cfg["star_index_dir"]
        paths["star_index_user"] = True
    else:
        paths["star_index"] = os.path.join(paths["ref_dir"], "star_index")
        paths["star_index_user"] = False
    if cfg["rep_idx"]:
        paths["rep_idx"] = cfg["rep_idx"]
        paths["rep_idx_user"] = True
    else:
        paths["rep_idx"] = os.path.join(gdir, "rep_index" + _rep_suffix(cfg))
        paths["rep_idx_user"] = False
    return paths
