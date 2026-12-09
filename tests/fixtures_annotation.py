"""Small GtRNAdb / RepeatMasker / chromAlias fixtures in the original file formats."""

import gzip
import io
import os
import tarfile

# two tRNAs: one high-confidence with an intron (chr1, + strand), one pseudogene on a
# UCSC-named scaffold that maps to a GenBank-named sequence in the genome
BED = (
    "chr1\t99\t185\ttRNA-Arg-TCT-1-1\t1000\t+\t99\t185\t0\t2\t37,36,\t0,50,\n"
    "chr1_KI270713v1_random\t9\t81\ttRNA-Gly-CCC-9-1\t1000\t-\t9\t81\t0\t1\t72,\t0,\n"
    "chr5_alt_only\t9\t81\ttRNA-Ala-AGC-2-1\t1000\t+\t9\t81\t0\t1\t72,\t0,\n"
)
NAME_MAP = (
    "tRNAscan-SE_id\tGtRNAdb_id\n"
    "chr1.trna9\ttRNA-Arg-TCT-1-1\n"
    "chr1_KI270713v1_random.trna2\ttRNA-Gly-CCC-9-1\n"
    "chr5_alt_only.trna1\ttRNA-Ala-AGC-2-1\n"
)
HEADER = (
    "Sequence\t\ttRNA\tBounds\ttRNA\tAnti\tIntron Bounds\tInf\tHMM\t2'Str\tHit\tIsotype\tIsotype\tType\t\n"
    "Name\ttRNA#\tBegin\tEnd\tType\tCodon\tBegin\tEnd\tScore\tScore\tScore\tOrigin\tCM\tScore\t\tNote\n"
    "--------\t------\t-----\t------\t----\t-----\t-----\t----\t------\t-----\t-----\t------\t-------\t-------\t\t------\n"
)
CONFIDENCE = HEADER + "chr1 \t9\t100\t185\tArg\tTCT\t137\t150\t71.1\t51.2\t19.9\tInf\tArg\t103.0\tcytosolic\thigh confidence set\n"
DETAILED = CONFIDENCE + (
    "chr1_KI270713v1_random\t2\t81\t10\tGly\tCCC\t0\t0\t30.1\t20.0\t10.1\tInf\tGly\t50.0\tcytosolic\tpseudo\n"
)
# rmsk.txt columns: bin swScore milliDiv milliDel milliIns genoName genoStart genoEnd genoLeft
#                   strand repName repClass repFamily repStart repEnd repLeft id
RMSK = (
    "585\t463\t13\t6\t17\tchr1\t300\t400\t-1\t+\t(TAACCC)n\tSimple_repeat\tSimple_repeat\t1\t471\t0\t1\n"
    "585\t3612\t114\t215\t13\tchr1_KI270713v1_random\t20\t60\t-1\t-\tAluY\tSINE\tAlu\t-399\t1712\t483\t2\n"
    "585\t484\t251\t132\t0\tchr7_KI270803v1_alt\t11504\t11675\t-1\t-\tL1MC5a\tLINE\tL1\t-2382\t395\t199\t3\n"
    "585\t484\t251\t132\t0\tchr1\t500\t572\t-1\t+\ttRNA-Glu-GAA\ttRNA\ttRNA\t1\t72\t0\t4\n"
)
CHROM_ALIAS = (
    "# sequenceName\talias names\tUCSC database: hg38\n"
    "chr1\t1\tCM000663.2\tNC_000001.11\n"
    "chr1_KI270713v1_random\tKI270713.1\tHSCHR1_RANDOM_CTG30\tNT_187368.1\n"
    "chr7_KI270803v1_alt\tKI270803.1\tHSCHR7_1_CTG4_4\tNT_187562.1\n"
)
GENOME_NAMES = ["chr1", "KI270713.1"]


def write_gtrnadb_archive(path, prefix="hg38"):
    files = {
        f"{prefix}-tRNAs.bed": BED,
        f"{prefix}-tRNAs_name_map.txt": NAME_MAP,
        f"{prefix}-tRNAs-confidence-set.out": CONFIDENCE,
        f"{prefix}-tRNAs-detailed.out": DETAILED,
        f"{prefix}-mature-tRNAs.fa": ">Homo_sapiens_tRNA-Arg-TCT-1-1\nGGCUCCGUGGCGCAAUGGAUAGCGCAUUGGACUUCUAGCCA\n",
    }
    with tarfile.open(path, "w:gz") as tar:
        for name, text in files.items():
            data = text.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return str(path)


def write_rmsk(path):
    with gzip.open(path, "wt") as handle:
        handle.write(RMSK)
    return str(path)


def write_chrom_alias(path):
    with open(path, "w") as handle:
        handle.write(CHROM_ALIAS)
    return str(path)


def write_fai(path, names=GENOME_NAMES):
    with open(path, "w") as handle:
        for name in names:
            handle.write(f"{name}\t1000\t0\t60\t61\n")
    return str(path)
