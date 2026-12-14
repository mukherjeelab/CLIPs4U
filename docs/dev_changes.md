# Changes on the `dev` branch

This document lists what was changed relative to `main` (commit `57d8140`), why, and how
each change is tested. Test files are in `tests/`; see [testing.md](testing.md).

## 1. Correctness bugs fixed

| # | Problem on `main` | Fix | Test |
|---|---|---|---|
| 1 | **Mouse runs downloaded the human genome.** File names and the `Gencode_human` URL were hard-coded. | `clips4u.genome.gencode_release_info()` builds URLs per organism/release (GRCm38 for M2–M25, GRCm39 from M26; `primary_assembly.basic` GTF from human v42 / mouse M31, checked against the GENCODE FTP). | `test_genome.py`, `test_workflow_dryrun.py::test_mouse_gencode_download` |
| 2 | **Off-by-one in conversion statistics and BED files.** PARalyzer writes 1-based inclusive coordinates (verified: `ClusterSequence` equals genome `[start-1, end)` 0-based). `add_conv_stats.py` treated them as 0-based, so every window was shifted one base upstream (counted one base outside the cluster, missed the last one). The BED files used the PARalyzer start as a BED (0-based) start. | `paralyzer_interval()` converts to 0-based half-open; R script writes `start - 1` to BED. | `test_conv_stats.py::test_paralyzer_*`, integration tests check `ClusterSequence` against the genome |
| 3 | `signal_extension: ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL` produced the ini line `=2` instead of `ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL=2`. | ini generation moved to Python (`clips4u.paralyzer.render_ini`). | `test_paralyzer_ini.py` |
| 4 | Config merge used truthiness: `False` / `0` in the user config could never override a default. | `merge_config()` only treats `None`/`""` as "use default". | `test_config.py::test_merge_keeps_false_and_zero` |
| 5 | `config["cutadapt_params2"]`, `config["rem_rep"]` read the *raw* user config → `KeyError` if the key was missing. | All rules read the merged and validated config `P`. | dry-run tests use minimal configs |
| 6 | STAR output prefix `ali/<sample>` → `ali/<sample>Log.final.out`, but the report reads `ali/<sample>.Log.final.out`, so the mapping statistics were broken with STAR. | Prefix `ali/<sample>.` | `test_star_rem_rep_second_trim`, `test_star_end_to_end` |
| 7 | `move_trimmed_files` `mv`-ed the round-1 output away → every invocation re-ran trimming and everything downstream. | Removed; the next step takes the round-1 or round-2 file via an input function, intermediates are `temp()`. | `test_integration.py::test_rerun_is_noop` |
| 8 | Sample name = file name up to the first dot (`s1.rep1.fq.gz` and `s1.rep2.fq.gz` → both `s1`). Directory scan used *every* non-YAML file as input. | Only the FASTQ extension is stripped; duplicates are an error; directory scan only picks FASTQ files. | `test_config.py` sample tests |
| 9 | Rules mixed absolute `{cwd}` paths with hard-coded relative paths and `$(pwd)` (outputs written outside the declared outputs, e.g. PARalyzer files). | All paths relative to the Snakemake working directory (`--directory`). | dry-run + integration tests |
| 10 | Random background for the enrichment plots used the hg38 / mm10 BSgenome packages (wrong for the default mouse assembly GRCm39 and for custom genomes). | Background drawn from the standard chromosomes of the genome actually used (from its `.fai`); BSgenome dependency removed. | manual R run (see §6) |
| 11 | Non-conversion column hard-coded as `NonT2CConversionCount` in the R script → G>A (6SG) runs would fail in annotation. | Column detected; original name kept in outputs. | `test_cli_ga_column_name` (Python side); R side manual |
| 12 | Error handling: failures of genome download/indexing were only printed and the run continued; exit-status checks in rules were dead code (`status=$?` after other commands). | Everything is a Snakemake rule (bash strict mode); download retries and raises. | `test_download.py::test_download_md5_mismatch` |
| 13 | Annotation crashed with current Bioconductor: `plyranges::filter`/`plyranges::mutate` are no longer exported. | Use the dplyr verbs (plyranges provides the GRanges methods). | full-workflow test |
| 14 | `keepSeqlevels` was only available because the BSgenome packages happened to attach GenomeInfoDb. | `library(GenomeInfoDb)`; added to `env.yml`. | full-workflow test |
| 15 | `summarise(n = n())` failed when `plyr` (attached by a dependency) masked `dplyr::summarise`. | Calls qualified as `dplyr::summarise` / `dplyr::n` (annotation and report). | full-workflow test |
| 16 | `RCAS::queryGff` errors when no region overlaps the annotation – happened for random background sets with few clusters. | Overlaps checked first; empty result handled. | full-workflow test |
| 17 | Report crashed when MEME found no motif (it printed "0 enriched motifs" and then still tried to plot). | Plot only when motifs exist. | full-workflow test |
| 18 | Report parsed bowtie statistics by fixed line numbers (`sed -n '3p'`); a missing or extra line made the summary table fail. | Parsed by pattern. | full-workflow test |

## 2. Workflow structure

* **Nothing runs while the DAG is built.** Genome/GTF download, `faidx`, 2bit, `main_annotation.rds`,
  bowtie/STAR indexes and the repeat index extraction are now regular rules
  (`rules/genomes_indexes.smk`). Before, a dry run (`-n`) downloaded the genome and built indexes, and
  the Snakefile extracted `rep_idx.tar.gz` into the repository and **deleted the tarball**.
  Test: `test_dry_run_has_no_side_effects`.
* **References are stored in `resources_dir`** (new key, default `<CLIPs4U>/resources`, git-ignored) under
  `<assembly>_gencode_<release>/` or `custom_<name>/` and are reused across projects
  (`test_resources_are_reused_by_other_projects`). User-supplied indexes are used as-is.
* **Samples run independently.** Every per-sample rule used to list `expand(... all samples)` as input,
  making every step wait for all samples. (`test_samples_are_processed_independently`)
* **One FastQC job per sample** (before: every job got all files → N² FastQC runs).
* **`threads:` directives** instead of passing the core count in `params` (Snakemake could not schedule,
  jobs oversubscribed the CPU). `cutadapt -j 0` (all cores) replaced by `--cores {threads}`.
* **Temporary files**: trimmed reads, SAM files and the PARalyzer SAM are `temp()`.
* `metadata.json` and `helper_functions.py` / `genomic_files_and_indexes.py` removed; paths are computed
  from the config (`workflow/lib/clips4u/genome.py`).
* `final_config.json` now contains the resolved config, the sample → FASTQ mapping and all reference paths;
  it is written in `onstart` (so not on dry runs).
* `--effectiveGenomeSize` removed from `bamCoverage` (only used for RPGC normalisation, not CPM, and it
  blocked custom genomes).
* Snakemake >= 8 required (`min_version`); tested with Snakemake 9.27.

## 3. Code organisation

```
workflow/
  Snakefile                    # thin: loads config, samples, paths, includes rules
  lib/clips4u/                 # importable, unit-tested helpers
    config.py                  #   merge / validate / samples / shell fragments
    genome.py                  #   GENCODE URLs, resource paths, CLI param merge
    paralyzer.py               #   PARalyzer ini rendering
  rules/*.smk
  scripts/
    add_conv_stats.py          # rewritten on pysam (see below)
    download_reference.py      # new: streaming download + MD5 + gunzip
    write_paralyzer_ini.py     # new: Snakemake script wrapper
    prepareAnnotFilesFromGtf.R # now: <gtf> <output.rds>
    annot_groups_and_clusters.R, report.Rmd, generate_report.R
tests/
```

### `add_conv_stats.py`
Rewritten without `pysamstats` (unmaintained). Same counting rules as before (ignores unmapped,
secondary, QC-fail and duplicate reads; no base-quality filter; Ns count as mismatches; deletions
counted separately). For the same genomic window the counts are identical to the original implementation on random data
(`test_matches_legacy_pysamstats_implementation`); the only intended difference is the window itself (§1.2). In addition:

* BAM/FASTA opened once per worker (before: once per line), process pool instead of threads;
* no hidden 8000× depth cap (pysamstats `max_depth` default) – deep PAR-CLIP clusters were truncated;
* columns addressed by name; explicit output paths.

## 4. Configuration

* Validation with clear messages for: aligner, organism, conversion, signal extension, motif method,
  threads, UMI, GENCODE release, genome/GTF given together, at least one adapter
  (before: both adapters were required although the trimming rule supports either one).
* Unknown keys produce a warning (typos).
* New keys: `samplesheet` (TSV/CSV with `sample`, `fastq`), `resources_dir`, `conversion_specificity_cutoff`
  (was hard-coded 0.6).
* `aligner` accepts `bowtie`/`star` (old aliases `S`, `s`, `STAR` still work).
* Mouse `genome_version` accepts `M35` or `35`; default for mouse is now M35 (README already said so;
  code used human v45 for both).
* Default `cutadapt_params1` no longer contains the adapters of the ZFP36 test library.

## 5. Environment, container, repository hygiene

* `env.yml` rewritten: lower-bounded versions on conda-forge/bioconda (Python 3.11, Snakemake ≥ 8, …)
  instead of a 600-line, build-pinned Python 3.9 / Snakemake 7 export that no longer resolves. The old
  `env.yml` and `env_ubuntu22_04.yml` were removed (available in git history).
* `report.Rmd` no longer installs `fastqcr` from GitHub at run time (now `r-fastqcr` from conda).
* `Dockerfile`: builds from the local checkout (before: cloned GitHub `main`, so the image did not match
  the code), uses Miniforge (Mambaforge is deprecated); `.dockerignore` added.
* `.gitignore` added; `.idea/` and `__pycache__/` removed from the repository.
* README / config README updated (Snakemake 8 command line, `--cores`, resources, sample sheet, testing).

## 6. Verification performed

* `pytest` (default): 113 unit and dry-run tests, ~10 s.
* `pytest -m integration`: 8 end-to-end tests on the synthetic dataset:
  bowtie, STAR, repeat removal with the bundled human repeat index, and the **complete workflow** (annotation,
  bigWigs, MEME, HTML report).
* Two environments were used:
  * `env.yml` built from scratch (Python 3.11, Snakemake 9.27, R 4.5.2, plyranges 1.30, RCAS 1.36):
    118 passed, 3 skipped (the legacy-comparison tests need `pysamstats`, which is no longer a dependency);
  * a lean dev env with `pysamstats` but without R: 120 passed, 1 skipped (full-workflow test).
  Together all 121 tests pass.
* The full run on the synthetic data recovered every planted binding site on the correct strand,
  annotated all clusters to the planted genes, produced the bigWigs and a report without errors, and a
  second invocation reported *Nothing to be done*.

### Real-data validation: ZFP36 PAR-CLIP (2026-12-09)

Data: GSE53185 / GSM1286117 / **SRR1046759** from ENA (6,361,864 × 36 nt, MD5 verified). The git-lfs copy
of `test_data/ZFP36.fq.gz` could not be downloaded (LFS is disabled on the GitHub repository).
Genome: GENCODE v45 GRCh38 (downloaded by the workflow; the first download failed the MD5 check and was
retried automatically). Config: `test_data/ZFP36.yaml`, 14 cores.

* **Adapter mismatch:** with the adapters from `ZFP36.yaml` only 0.21 % of reads aligned (25 clusters).
  78 % of the SRA reads contain the Illumina small-RNA 3' adapter `TCGTATGCCGTCTTCTGCTTG`, whereas the
  configured adapters occur in < 0.1 %. So the LFS test file was not the raw SRA file. With the Illumina adapter:

| | old pipeline (`test_out/`) | `dev` branch, SRR1046759 |
|---|---|---|
| PARalyzer groups / clusters | 19,685 / 2,922 | 19,281 / 2,997 |
| clusters overlapping a cluster of the other run | – | 81.3 % (1,749 identical coordinates) |
| clusters with conversion specificity > 0.6 | 2,331 | 2,382 |
| median conversion specificity | 2.32 | 2.32 |
| protein coding / lncRNA / unannotated | 1,946 / 269 / 480 | 1,994 / 290 / 471 |
| 3'UTR / intron / CDS clusters | 1,563 / 238 / 54 | 1,607 / 237 / 58 |
| protein-coding target genes (shared) | 1,424 | 1,460 (1,277 shared) |
| MEME AU-rich motif | `HWWWWWWHWTATTTAT`, E = 3.6e-97 | `WWWWWWWWWWWWHWTATTTATT`, E = 2.3e-115 |

  Expected differences: a different input file, the 1-based coordinate fix (§1.2), current tool versions.
  The biology is reproduced: 3'UTR-dominated binding and the UAUUUAU ARE motif of ZFP36.
* **Run time** (14 cores, peak RSS 8.4 GB): one-off references ≈ 47 min (genome download 5 min, bowtie
  index 42 min); analysis 42 min, of which **MEME took 35 min**, conversion stats 2 min, annotation 0.5 min,
  bigWigs and report < 2 min.

## Phase 1 – reference update, annotation from primary sources, test data

### GENCODE v50 / M39 as defaults
* Defaults raised from human v45 / mouse M35 to the latest releases **v50 / M39** (they include the
  v47 annotation overhaul). The basic primary-assembly GTF grows from 63,241 to 78,941 genes and from
  118,011 to 347,669 transcripts (lncRNA genes 19,370 → 35,020). All v50 gene types are ranked in
  `annotation/hs/annot_categories.txt`.
* New rule `check_annotation_categories` writes `qc/annotation_categories_check.txt` and warns about GTF
  gene types missing from the rank file (their overlaps would silently be ignored).
  Tests: `test_annotation_check.py`.

### tRNA and repeat annotation built from scratch (bundled RDS files removed)
The pre-built `annotation/{hs,mm}/rds_files/{trna,repeats}.rds` (unknown provenance; ~90 MB) were removed.
New rules (`rules/annotation_resources.smk`) build both for the selected assembly:

| | source | processing |
|---|---|---|
| tRNA | GtRNAdb archive (`Hsapi38/hg38`, `Mmusc39/mm39`, `Mmusc10/mm10`) | BED + name map + high-confidence set + detailed output → `gene_type` `tRNA` (high-confidence, 432 human) or `Pseudo_tRNA` (187), isotype, introns kept; mature tRNA FASTA extracted for Phase 2 |
| repeats | UCSC RepeatMasker `rmsk.txt.gz` | `gene_type` `repeat`, repeat class / name / family |
| names | UCSC `chromAlias.txt` | UCSC names (`chr1_KI270713v1_random`) translated to the genome's names (`KI270713.1`; Ensembl-style `1` also works); features on sequences absent from the genome (alt/fix contigs) are dropped and reported |

* Sources are configurable: `trna_source`, `rmsk_source`, `chrom_alias_source` (`""` = default for the
  GENCODE assembly, `"none"` = off, otherwise URL or local path). For a user-supplied genome there is no
  default; without sources empty tables are used and a warning is printed.
* The downloader accepts local paths and rejects non-gzip / HTML content (GtRNAdb answers `http://` with an
  HTML redirect page, which was saved as `*.tar.gz`), sends a generic `CLIPs4U-workflow` User-Agent
  (GtRNAdb returns 403 to Python's default agent) and backs off between retries (15 s, 30 s, 45 s) –
  the EBI FTP server repeatedly refused connections for minutes during testing.
* hg38 check: 619 tRNA loci (432 high confidence; intron coordinates identical to tRNAscan-SE output);
  5,330,895 repeats kept, 352,795 dropped on 518 alt/fix contigs (old RDS: 5,317,291).
* Bug fixed on the way: the old mouse tRNA RDS used the isotype as `gene_type` (`Glu_tRNA`, ...), which had
  no rank, so **mouse tRNA overlaps were dropped** from the annotation. The annotation script now also
  normalises such types.
* Tests: parsers, name translation, CLI, unsafe archives, source resolution (`test_annotation_check.py`);
  dry-run tests for GENCODE / custom / user-supplied sources; integration tests: a synthetic GtRNAdb archive,
  rmsk table and chromAlias (with a UCSC-named scaffold) – the cluster on a planted high-confidence tRNA is
  annotated `tRNA` (ranked above the overlapping protein-coding gene); and a run without any sources.

### Test data
* `test_data/ZFP36.fq.gz` (git-lfs, not downloadable: LFS is disabled on GitHub) replaced by
  `test_data/download_test_data.py`, which fetches SRR1046759 from ENA and checks the MD5.
* `test_data/ZFP36.yaml`: adapter corrected to the Illumina small-RNA 3' adapter `TCGTATGCCGTCTTCTGCTTG`
  found in the public reads (the previous adapters matched < 0.1 % of reads → 0.21 % mapped).
* Without inputs and without the downloaded test file, the workflow stops with a hint to run the script.

### ZFP36 on GENCODE v50 with the rebuilt annotation (Phase 1 validation)
Same data / config as the v45 run (SRR1046759, Illumina 3' adapter), 14 cores: 1 h 33 min in total
(bowtie index ≈ 50 min, MEME 35 min, annotation 4 min instead of 0.5 min because of 3× more transcripts),
peak RSS 14.8 GB (8.4 GB with v45). Clusters and conversion statistics are identical to v45 (the genome
sequence did not change); only the annotation differs:

| | old pipeline | dev v45 | dev v50 |
|---|---|---|---|
| clusters / conversion specificity > 0.6 | 2,922 / 2,331 | 2,997 / 2,382 | 2,997 / 2,382 |
| protein coding / lncRNA | 1,946 / 269 | 1,994 / 290 | 2,036 / 427 |
| unannotated | 480 | 471 | **199** |
| repeat | 133 | 141 | 234 |
| 3'UTR / CDS / intron | 1,563 / 54 / 238 | 1,607 / 58 / 237 | 1,671 / 69 / 214 |
| protein-coding target genes | 1,424 | 1,460 | 1,482 (1,445 shared with v45) |

* 134 formerly unannotated clusters are lncRNA in v50, 35 protein coding (larger annotation).
* **103 formerly unannotated clusters are rRNA repeats (LSU 71, SSU 32) on the unplaced scaffolds GL000220.1,
  KI270733.1 and KI270442.1** (rDNA fragments). The old repeat RDS only covered the 25 primary chromosomes;
  the chromAlias translation now includes scaffolds. ~3.4 % of the ZFP36 clusters thus come from rRNA reads –
  a direct motivation for the 45S contig of Phase 2.
* The rebuilt tRNA annotation gives the same tRNA cluster count (37).
* `test_out/` was refreshed with this run (paths in `final_config.json` replaced by placeholders; its `rep_idx`
  value predates Phase 2.1 and was unused, `rem_rep: false`). `metadata.json` is no longer produced.

## Phase 2 – mature small-RNA reference and false-conversion masking

### 2.1 Repeat / abundant-RNA filter library rebuilt from primary sources
The bundled `annotation/{hs,mm}/rep_idx.tar.gz` (STAR indexes of an undocumented `hg38rep_rRNA.fa`,
STAR 2.7.4a) were inspected and removed. The human index contained 1,822 sequences (1.74 Mb):
~1,250 RepeatMasker/Dfam-style repeat-family consensus sequences (incl. RNA families LSU/SSU rRNA, 5S, 7SL,
7SK, U1, U2, tRNA), the 45S pre-rRNA NR_046235.3, and 568 GENCODE `rRNA` / `rRNA_pseudogene` transcripts
(5S / 5.8S genes and pseudogenes).

New rules (`rules/rep_library.smk`) rebuild the same composition for the selected organism / release in
`resources_dir/<genome>/rep_library` and index it with STAR (`--genomeSAindexNbases` /
`--genomeChrBinNbits` computed from the library size):

| component | source | config |
|---|---|---|
| repeat-family consensus | Dfam API, curated families of taxon 9606 / 10090 incl. ancestors (version recorded in `dfam.fa.version`) | `dfam_source` |
| 45S pre-rRNA | RefSeq NR_046235.3 (human) / NR_046233.2 (mouse) via NCBI efetch | `rrna45s_source` |
| rRNA genes / pseudogenes | GTF of the selected release, spliced from the genome | `rep_library_gene_types` |

Validation (human, Dfam 4.0 / GENCODE v50): 1,954 sequences, 1.87 Mb (1,403 Dfam families, 1,111 names shared
with the old library; the 142 old-only names are RepBase aggregate entries such as `Alu`, `HERVH-full`),
STAR SAindex 9 as before. On the ZFP36 collapsed reads, 22.4 % vs 22.8 % (old) of distinct reads hit the
library, 422,711 reads are removed by both (~90 % of each set), 1.417 M vs 1.433 M raw reads (−1.1 %); the top
targets are the same (45S ≈ 118 k collapsed reads, then LSU / SSU rRNA).

The library is assembly independent except for the GTF part, so repeat removal now also works for mouse
GRCm38 and for user-supplied genomes. Tests: `test_replib.py` (Dfam paging, FASTA/GTF parsing, minus-strand
multi-exon transcripts, STAR parameters, CLI, source resolution), dry-run tests (rules and default sources for
human / mouse, overrides, user index), integration test with a synthetic repeat family and 45S that are
absent from the genome (≥ 90 % of their distinct reads land in the repeat BAM, binding sites still recovered).

### 2.2 How PARalyzer 1.5 actually reads alignments (probe, `tests/test_paralyzer_behaviour.py`)
Synthetic genome + contig, reads aligned with bowtie, PARalyzer run on variants of the same SAM/2bit:

| probe | result | consequence |
|---|---|---|
| MD tags removed | **no clusters at all** | conversions are read from `MD`; every aligner path must emit MD (bowtie, STAR `--outSAMattributes All`, bowtie2 do) |
| converted T set to N in the 2bit (N block) | identical clusters and counts; sequence still shows T | masking via the PARalyzer 2bit is impossible → mask by editing alignments or in the statistics |
| soft-masked (lower-case) 2bit | identical | – |
| cluster ending at the last base of a 73 nt contig, padding 0/10/30/100 N | called identically for every padding; with padding the first reported base becomes `N` | contigs need no N padding |
| 3 nt soft clip + recomputed MD | conversion events 32 → 12 at that site | soft clips are mis-counted |
| same as hard clip | full count | bowtie2 `--local` must be hard-clipped before PARalyzer (Phase 3) |

### 2.3 Extended reference: genome + mature small-RNA contigs
`extended_reference: True` maps reads to the genome plus extra sequences ("contigs", `ext_*`) for
RNAs whose mature form is not in the genome (`workflow/lib/clips4u/extref.py`,
`rules/extended_reference.smk`, `scripts/build_extra_contigs.py`, `scripts/build_extended_genome.py`).

| class (`extra_contigs`) | source | processing |
|---|---|---|
| `trna` | tRNA table built from GtRNAdb (high-confidence set) + genome | exons joined (introns removed), `CCA` added, `G` at -1 of tRNA-His; identical mature sequences merged, contig named after the first isodecoder |
| `mt_trna` | `Mt_tRNA` genes of the GTF | `CCA` added |
| `rrna45s` | RefSeq GenBank record (NR_046235.3 / NR_046233.2), `rrna45s_source` | 18S/5.8S/28S coordinates kept (mouse: mapped from BK000964.3, the RefSeq record has none) |
| `ncrna` | GTF genes by name (5S, U1, U2, U4, U5, U6, U7, U11, U12, U4atac, U6atac, 7SL, Y RNAs, 7SK, vault RNAs, RPPH1, RMRP) | identical sequences merged; every GTF transcript with an identical sequence counts as a genomic copy |
| user | `extra_contigs_fasta` | as given |

* Genome-derived mature tRNAs were checked against GtRNAdb's own `hg38-mature-tRNAs.fa`: all 432 identical
  (29 with introns), so the contigs come from our tRNA table + genome (consistent naming, any GtRNAdb build).
* Genomic copies are recorded per contig (`genomic_copies.bed`: body / intron / flank) and hard-masked
  according to `genomic_copy_masking`: `none`, `partial` (mature body → N; leader, trailer and intron kept),
  `full` (tRNA body + intron + `genomic_copy_flank` nt → N; other classes body only). 45S copies in the
  assembly = RepeatMasker LSU/SSU-rRNA elements + GTF 5.8S genes (GENCODE has no 18S/28S genes).
* Layout: `resources/<genome>/extra_contigs_<set>/` (contigs.fa, contigs.tsv manifest, genomic_copies.bed)
  and `resources/<genome>/ext_<set>_<mode>/` (genome.fa/.fai/.2bit, masked_regions.bed, bowtie/STAR index).
  All downstream steps that need the sequence (PARalyzer 2bit, `add_conv_stats.py`, MEME, annotation
  background) now use the mapping reference (`REF["ref_*"]`); with `extended_reference: False` nothing changes.
* Not combinable with user-supplied `bowtie_index_dir` / `star_index_dir` (config error).

GENCODE v50, all classes: 309 contigs, 39 kb –
260 tRNA contigs from 432 genes (60 merged, largest: tRNA-Asp-GTC-2, 11 identical genes), 22 mt-tRNAs,
45S (13,357 nt), 26 ncRNA contigs from 56 genes (e.g. all 16 RNA5S genes, RNU1-1..4 + identical variants).
RNY5 has no gene in GENCODE v50 (→ `extra_contigs_fasta`). Masked: `partial` 194.6 kb, `full` 238.3 kb.
Building the contigs takes ~40 s, the extended FASTA ~10 s (mode none) – the aligner index dominates.

Mouse (GENCODE M39 names checked): U2 is `Rnu2-10`; U4, U5A and U6atac are not annotated; `Rmrp` has
gene type `lncRNA` (looked up as well).

Tests: `tests/test_extref.py` (mature tRNA rules, merging, intron/flank regions, masking modes, GenBank
parsing, GTF-derived contigs, CLI, config/paths), `test_workflow_dryrun.py::test_extended_reference_dag`,
and integration tests on a synthetic project with a 12-copy tRNA family (more than bowtie `-m 10`), an
intron-containing tRNA and a 45S absent from the genome, run in all three masking modes:
clusters on the contigs reproduce the contig sequence and reach the CCA end; in `none` the internal reads
of the 12-copy family are suppressed by `-m 10`, in `partial`/`full` they map to the contig and no read
is left on the genomic tRNA copies; partial keeps the intron, full masks intron and flanks.

### 2.4 Annotation of the contigs
* `build_extra_contigs.py --gtf-out` writes GTF records (gene/transcript/exon, + strand) for every contig;
  `extended_gtf` = genome GTF + contig records → `extended_annotation_rds` (used by the annotation and the
  report) and `check_annotation_categories`. The STAR index keeps the genome GTF (contigs have no junctions).
* Gene types: `tRNA_mature` (with `transcript_type` = isotype, `anticodon`, `members` = genes merged into the
  contig), `Mt_tRNA_mature`, `rRNA_45S` – one gene per region 5'ETS/18S/ITS1/5.8S/ITS2/28S/3'ETS
  (`gene_name` 45S_18S, ...; a 45S without coordinates is a single `45S` region), `user_contig`;
  ncRNA contigs keep the gene type of their gene (snRNA, rRNA, misc_RNA, vault_RNA, ribozyme).
* Mouse NR_046233.2 has no sub-features in RefSeq: 18S 4008-5877, 5.8S 6878-7034 and 28S 8123-12849 were
  mapped from BK000964.3 by exact sequence matching (1-7034 identical; 3 nt indel in 28S).
* Ranks: `rRNA_45S` after rRNA, `tRNA_mature` after tRNA, `Mt_tRNA_mature` after Mt_tRNA, `user_contig`
  before TEC (both organisms). No change was needed in the R annotation: clusters on contigs only
  overlap the contig records; the random background stays on the main chromosomes.
* Index logs moved to `<reference dir>/logs/` (different masking modes no longer share a log file).

Tests: `test_extref.py::test_45s_regions`, `::test_contig_gtf_records`, `::test_contig_gene_types_are_ranked`;
`test_integration.py::test_full_workflow_with_extended_reference` (rule all incl. R annotation, MEME and
report: Ala/Tyr contig clusters → `tRNA_mature` + isodecoder name, 45S → `rRNA_45S`; clusters left on
genomic copies in mode `none` keep their genomic `tRNA` label).

### 2.5 Masking of false-positive conversion sites
`mask_conversions: True` (default off until Phase 4) collects positions where a T>C mismatch is probably
not a crosslink and **reverts those conversions in the alignments before PARalyzer** – PARalyzer reads
conversions from the MD tag (2.2), so masking the 2bit would do nothing. Read base → reference base,
MD and NM (and STAR `nM`) recomputed; checked against `samtools calmd` on random reads with mismatches,
indels and soft clips. Code: `workflow/lib/clips4u/convmask.py`, `rules/alignment_filter.smk`,
`scripts/build_snp_sites.py`, `scripts/build_modification_sites.py`, `scripts/filter_alignments.py`.

| source | config | what is masked |
|---|---|---|
| dbSNP common variants (NCBI b151, GRCh38) | `snp_source` ("" = dbSNP for human GENCODE, `none`, VCF path/URL) | REF T/ALT C → + strand, REF A/ALT G → - strand (T>C); G>A analogous |
| VCF of the studied cells | `snp_vcf` | same rule |
| any positions (e.g. no-4SU control T>C sites) | `mask_bed` | BED; no strand = both strands |
| RNA modifications | `modification_source` ("" = MODOMICS, needs `extended_reference`) | modified U (T>C) / G (G>A) on tRNA contigs, the genomic genes they represent, and the 45S |

* MODOMICS (API, `sequences` + `modifications`): each tRNA contig is aligned (Biopython global alignment)
  to the best MODOMICS record of its isotype (human + mouse records); ≥95 % identity and the same
  anticodon = `observed`, otherwise `inferred` (≥75 %). rRNA records (18S, 5.8S, 28S) are aligned
  locally to the 45S. Positions are projected from the mature tRNA onto every genomic gene of the contig
  (introns, CCA and His G-1 handled). Labels: `mod:<name>:<observed|inferred>`.
* Chromosome names of VCFs are translated with UCSC chromAlias (dbSNP uses 1..22, X, Y, MT).
* Per sample: `qc/alignment_filter/<sample>.tsv` (alignments changed, conversions reverted per source).
* `download_reference.py`: an MD5 listing with a single entry is used whatever file name it names
  (dbSNP's `.md5` refers to `common_all_20180418.vcf.gz`).

GENCODE v50 human: dbSNP common → **9,916,880** conversion-like positions (both strands; 62 MB bgzip,
download + parsing 5.5 min). MODOMICS → tRNA contigs with sites: **210 of 260**; modified U: 326
observed + 477 inferred on contigs, 1,371 on genomic tRNA genes; 45S: 218 sites (146 U: mostly Ψ, Um).
ZFP36 (HEK293) with the dbSNP mask: 1 of 4,542 alignments in clusters changed (1 conversion) – common
SNPs hardly matter there; a cell-line VCF (`snp_vcf`) and modification masking are the relevant parts.
Loading the full dbSNP mask takes ~40 s and ~0.6 GB per sample.

Tests: `tests/test_convmask.py` (VCF rules, mask lookup, MD recomputation vs. samtools calmd, MODOMICS
decoding / alignment / genomic projection, CLIs), `test_workflow_dryrun.py::test_conversion_mask_dag`,
`test_integration.py::test_conversion_mask_removes_snp_cluster` (a homozygous T/C "SNP" pair produces a
PARalyzer cluster; with `snp_vcf` it disappears, real binding sites stay).

### 2.6 tRNA / rRNA: optional discarding, report section, motif input
* `discard_small_rna: False` (default: keep). When True, `filter_alignments` drops alignments that overlap
  a tRNA / rRNA region on the same strand (`small_rna_regions.bed`: GtRNAdb high-confidence tRNA genes,
  GTF Mt_tRNA / rRNA / Mt_rRNA / rRNA_pseudogene genes, RepeatMasker rRNA copies and – with the extended
  reference – the tRNA, mt-tRNA and 45S contigs). Antisense reads are kept. Masking and discarding run
  in the same step (`ali/<sample>.filtered.sam`, temp).
* Report section "tRNA and rRNA" (`rules/small_rna.smk`, `scripts/small_rna_summary.py`): reads / clusters /
  conversions per tRNA isotype-anticodon (contig vs. genomic gene) and rRNA region (45S regions, 5S,
  5.8S, LSU/SSU copies), coverage + conversion profile along the 45S, and a metaprofile along mature tRNAs
  (100 bins incl. CCA); the alignment-filter statistics are shown as well.
* Motif search on clusters outside tRNAs / rRNAs by default (`motif_exclude_small_rna: True`;
  `rule motif_input` writes `motif_enrichment/<sample>_motif_input.bed`).

Tests: `tests/test_small_rna.py` (regions, strand-aware discarding, summary tables, profiles, motif input),
`test_workflow_dryrun.py::test_small_rna_options_dag`, `test_integration.py::test_discard_small_rna`, and
the full-workflow test with the extended reference now checks the summary, the report section and that
no tRNA / rRNA cluster reaches MEME.

### 2.7 Repeat filter (`rem_rep`) vs. extended-reference contigs
With both on, the filter library would remove tRNA / rRNA / snRNA reads before genome mapping, so they
could never reach the contigs. New `rep_library_exclude_contig_rnas` ("" = follows `extended_reference`):
the filter library is then built without the 45S, without GTF rRNA genes and without the Dfam families of
the contig RNAs (`tRNA-*`, LSU/SSU-rRNA, 5S, 7SLRNA, 7SK, HY1-5, U1-U7; snoRNA families such as U3/U8/U13
and BC200 stay), in its own directory (`rep_library_no_contig_rnas/`, `rep_index_no_contig_rnas/`).
A warning is printed when `rem_rep` + `extended_reference` are combined with a user `rep_idx` or with the
exclusion switched off. The contigs therefore keep their reads by default; the filter stays opt-in.
Tests: `test_replib.py::test_contig_rna_families_excluded`, `::test_rep_sources_follow_extended_reference`,
`test_workflow_dryrun.py::test_rem_rep_with_extended_reference`.

### Reference rebuilds are no longer triggered by timestamps alone
Re-creating identical contigs (e.g. after adding an output to `build_extra_contigs`) gave them a newer
mtime, and Snakemake rebuilt the extended genome and the ~50 min bowtie index. The expensive reference
steps (`build_extended_genome`, its `.fai`/2bit, `bowtie_index`, `star_index`) now take their inputs as
`ancient()`. Real content changes are signalled by `EXTREF_VERSION` (`workflow/lib/clips4u/extref.py`):
from version 2 on it is part of the reference directory name (`ext_<set>_<mode>_v2`), so a bump builds a
new reference next to the old one. (A first version passed it as a rule param; adding or removing a param
counts as a params change in Snakemake and invalidated every existing reference once, so it was moved
into the path.) Contig set and masking mode are already part of the paths.
`prepare_paralyzer_ini` likewise received the whole config as params, so any config change (e.g. the
MEME settings) re-ran PARalyzer and, the alignment SAM being temporary, the alignment; it now gets only
the ini keys (`clips4u.paralyzer.ini_config`).
Tests: `test_integration.py::test_identical_contigs_with_new_timestamp_do_not_rebuild_indexes`,
`test_paralyzer_ini.py::test_ini_config_is_sufficient_and_ignores_other_keys`.

### 2.8 Validation on real data
**ZFP36 (SRR1046759), GENCODE v50, `extended_reference: True`, mode `none`** vs. the genome-only v50 run
(44 min, peak 15.6 GB; the extended bowtie index took 48 min once):

| | genome only | extended (none) |
|---|---|---|
| reads aligned / suppressed by `-m 10` | 40.82 % / 11.74 % | 40.85 % / 12.08 % |
| clusters / filtered (> 0.6) | 2,997 / 2,382 | 2,979 / 2,367 |
| protein-coding genes with clusters | 1,482 | 1,479 (all shared) |
| 3'UTR clusters | 1,671 | 1,671 |
| clusters on contigs | – | 64 (49 × 45S, 7 mt-tRNA, 7 tRNA, 1 snRNA; 49k reads) |
| rRNA-repeat clusters (genomic rDNA copies) | 204 (129k reads) | 180 (93k reads) |
| MEME top motifs | GC-rich (3.5e-204), ARE (2.3e-115) | GC-rich (2.0e-181), ARE (4.2e-111) |

The mRNA-level result is unchanged. Of the 170 genomic clusters that disappear, 82 "lncRNA" clusters lie on
rDNA copies (chr21 p-arm, GL000220.1, KI270733.1 – lncRNA genes overlapping rDNA) and 49 are rRNA repeats:
their reads now go to the 45S contig. In mode `none` reads that match both the contig and many genomic
copies are partly lost to `-m 10` (+0.34 % suppressed) – the reason for the masking modes. 25 tRNA/rRNA
clusters were kept out of MEME (most rRNA clusters have specificity < 0.6 anyway).

**La/SSB (SRR5312298, RNase T1, Gogakos et al. 2017), GENCODE v50, extended reference, all masking
modes** (192 M reads, 9.0 M distinct after collapsing; 14 cores, peak 15.7 GB; extended bowtie index
~45 min per masking mode, `partial_mask` reuses the `partial` index). MEME was capped at 3 motifs
(`-nmotifs 3`): with `-evt 0.05` the `none` run was still finding motifs at E < 1e-60 after 11 motifs /
100 min.

| | none | partial | full | partial + mask |
|---|---|---|---|---|
| distinct reads aligned / suppressed by `-m 10` | 29.68 % / 4.99 % | 23.89 % / 3.81 % | 23.68 % / 3.81 % | 23.89 % / 3.81 % |
| clusters | 13,810 | 13,228 | 12,990 | 13,165 |
| tRNA reads on mature contigs | 4.29 M (284 cl.) | 14.60 M (282) | 14.60 M (282) | 14.59 M (281) |
| tRNA reads on genomic tRNA genes | 68.56 M (708 cl.) | 2.39 M (191) | 2.38 M (177) | 2.39 M (191) |
| 5S rRNA reads (genome / contig) | 0.83 M / – | 17.21 M / 0.46 M | 17.21 M / 0.46 M | 17.21 M / 0.46 M |
| 18S reads on the 45S contig | 63 k | 1.05 M | 1.05 M | 0.82 M |
| wall time | 3 h 07 (MEME uncapped, stopped) | 1 h 46 | 1 h 48 | 56 min |

Findings:
* **La reads at tRNA genes are mostly pre-tRNAs.** Of the reads at high-confidence genomic tRNA genes in
  mode `none` (67.3 M, read-weighted), 73.3 % extend into the 3' trailer, 13.7 % into the 5' leader,
  10.4 % lie in the body and 2.6 % in the flanks only – as expected for La, which binds the 3' UUU of
  nascent Pol III transcripts.
* **Masking the genomic copies destroys this signal.** `partial` masks the tRNA bodies: reads spanning
  body + trailer/leader no longer align anywhere (the contigs end in CCA), 0.52 M distinct reads become
  unaligned (29.7 → 23.9 %), and only flank-only reads (1.75 M) stay at the genomic loci. `full` (body +
  intron + flank) additionally removes those; otherwise it is identical to `partial`. The mature contigs
  gain 4.3 → 14.6 M reads (reads that in `none` went to a random genomic copy).
* **5S rRNA: masking unmasks pseudogene assignment.** In `none` 5S reads hit the identical RNA5S copies
  (> 10) and are suppressed by `-m 10`. With the copies masked they are kept, but are distributed at
  random between the 5S contig (0.46 M) and unmasked partial 5S copies / pseudogenes (RepeatMasker "5S",
  non-identical RNA5S genes): one chr6 fragment matching the 3' half of 5S collects 8.6 M reads,
  RNA5S9 4.0 M. Copy masking only covers identical copies of the contig sequence.
* **Conversion mask (`partial_mask`, MODOMICS + dbSNP common).** 24,796 of 1.81 M alignments (1.4 %)
  changed: 21,641 conversions reverted at modification sites, 3,155 at dbSNP T/C sites. T>C events on
  the tRNA contigs drop by 27 % (6.93 → 5.05 M), 18S reads in clusters 1.05 → 0.82 M; clusters 13,228 →
  13,165. mRNA/lncRNA clusters are essentially unchanged.
* **Motifs** (non-tRNA/rRNA clusters, ~11.2–11.4 k sequences; `none` top 3: Alu 7.5e-217, Alu 1.0e-190,
  Alu 1.7e-168 – identical to the first three of the uncapped run): Alu (CCTGGGCAACATRGYGARACCC,
  TGGCTCACGCCTGTAATCCCAG) dominates in all modes, consistent with La binding Pol III-transcribed Alu RNAs;
  5S rRNA sequence (CTAAGCAGGGTCGGGCCTGGTTAGTACTTGG) and tRNA D/T-arm motifs appear because 5S/tRNA
  fragments inside lncRNA / protein-coding genes are annotated with the gene (higher rank), not as repeat,
  and so are not excluded by `motif_exclude_small_rna`.

Consequences (for Phase 4): genomic-copy masking must not be the default – for precursor-binding
proteins it removes most of the biology. Mode `none` keeps pre-tRNA reads; what is missing is a
contig-preferring assignment among equally good hits (instead of masking) and an exclusion/handling of
5S and other partial pseudogene copies. The conversion mask is cheap (+1.4 % alignments touched) and
removes modification-driven T>C on tRNAs/rRNAs without affecting mRNA clusters.

## Phase 3 – Aligner options

### 3.1 bowtie2 and the alignment selection step
`aligner: bowtie2` (aliases `bt2`, `b2`). bowtie2 has no `-m`, so it reports up to `2M+1` alignments
(`-k`, M = `max_multimappers`) with a constant score threshold (`--mp 6,6 --np 6 --score-min C,-6·N,0`,
gaps priced out with `--rdg/--rfg 1000,1000` unless `allow_indels`), and
`workflow/scripts/select_alignments.py` (`clips4u.alnselect`) reduces them to what PARalyzer got from
bowtie `-v N -m M --best --strata`: best stratum by mismatches (from MD), reads with > M best hits (or with
a full `-k` list) suppressed, one alignment kept – chosen by a hash of the read name, so ties are not
resolved by reference order (bowtie2 lists hits in index order; the `ext_` contigs come last) – NH:i set.
Unaligned reads stay in the stream so the step can count them; its TSV is what the report reads.
Seed settings for 15–50 nt reads: `--end-to-end -N 0 -L 10 -i S,1,0.5 -D 20 -R 3`. On a probe
(random 200 kb genome, 6,000 reads of 15–40 nt with 0–2 mismatches and 0–3 T>C) bowtie2 with these
settings + selection gives exactly the bowtie `-v 1 -m 10 --best --strata` result (1,577 of 1,579 expected
reads correct, the same two 15/16-nt misses); `--very-sensitive` (-L 20) misses one more 15-nt read.
**At human scale bowtie2 is not identical to bowtie** (3.3 benchmark below): bowtie2 `-k` returns valid
hits in no particular order, so a full hit list (`-k 2M+1` reached) must be treated as possibly
incomplete and the read is suppressed; bowtie `-k --best` lists hits best-first, which allows an exact
completeness check (`--best-first`). bowtie2 is therefore more conservative: 45.4 % correct / 10.2 %
wrong vs. bowtie 48.7 % / 16.1 % on the simulated set.

**Soft clips.** The selection step rejects soft-clipped alignments (`soft_clipping: reject`, default) or
converts them to hard clips (`hard_clip`: SEQ/QUAL trimmed; MD and NM describe aligned bases only and stay
valid – the 2.2 probe showed PARalyzer counts hard-clipped reads correctly). Local alignment (bowtie2
`--local` presets, STAR without `--alignEndsType EndToEnd`, whose default is Local) stops the run at
config validation unless `hard_clip` is set; STAR output now also goes through the step (clip / gap check
only). On the synthetic project bowtie2 `--local` + `hard_clip` aligned 842 of 1,230 reads (end-to-end:
1,230), hard-clipped 112 alignments and found 193 instead of 593 conversion events: local alignment clips
mismatching ends, including terminal T>C. End-to-end stays the default and is recommended.

### 3.2 Common alignment settings
`max_mismatches`, `max_multimappers`, `allow_indels`, `soft_clipping` (`clips4u.aligners`): translated to
bowtie `-v/-m`, STAR `--outFilterMismatchNmax` (+ `--outFilterMismatchNoverReadLmax 1`) /
`--outFilterMultimapNmax` (+ `--outSAMmultNmax 1 --outMultimapperOrder Random` when > 1, so PARalyzer never
sees a read twice) / gap-open penalties, and the bowtie2 options + selection arguments. Empty values keep
`bowtie_map_params` / `star_map_params` exactly as before (no rerun of existing bowtie projects). bowtie2
options that the workflow sets (`-k`, `--score-min`, `--mp`, ...) are refused in `bowtie2_map_params`;
`allow_indels` with bowtie (1) is an error. Map params are split on whitespace only (commas are part of
bowtie2 values such as `-i S,1,0.5`).
Tests: `test_alnselect.py`, `test_aligners.py`, dry-run DAG tests, integration
`test_bowtie2_end_to_end`, `test_bowtie2_local_only_with_hard_clips`.

### 3.3 Conversion-aware alignment (experimental)
Options: `conversion_aware: True` (bowtie: `-v N+K -k 2M+1 --best`, bowtie2: score threshold for N+K
mismatches), `aligner: ngm` (NextGenMap `--slam-seq 2 -e`), `aligner: hisat3n` (`--base-change T,C
--no-softclip`), `max_conversions` (default bowtie 3-N, others 4), and `mismatch_length_budget`
(`15:0,20:2,26:3`: reads whose best alignment has more mismatches incl. conversions than allowed for
their length are discarded). All go through the selection step: best stratum = fewest non-conversion
mismatches, then fewest conversions; conversions counted from MD in read orientation (HISAT-3N writes MD
against the original reference, NM without conversions). With bowtie the full `-k` list is checked
exactly: unlisted hits have at least as many mismatches as the worst listed one, so the best stratum is
complete when that worst hit exceeds o*+c* and o*-1+K.

**Benchmark** (`benchmark/alignment/`): 200,000 simulated sense reads from GENCODE v50 protein-coding /
lncRNA exons (single exon), lengths as the collapsed ZFP36 reads (15–33 nt + 36 nt), balanced classes
of 0–4 T>C (read orientation) × 0–1 other mismatches, truth in the read name. Correct = true locus and
strand, equivalent = identical reference sequence elsewhere, wrong = elsewhere. Weighted for a plausible
PAR-CLIP mix (T>C 0/1/2/3/4: 45/30/15/7/3 %, other mismatch 0/1: 85/15 %; `weighted.py`):

| approach | correct | wrong | equivalent | precision | time (200k, 6–8 thr.) |
|---|---|---|---|---|---|
| bowtie `-v 1 -m 10` (current default) | 48.7 % | 16.1 % | 5.9 % | 75.1 % | 5 s |
| bowtie + budget `15:0,20:1` | 46.3 % | 9.6 % | 5.6 % | 82.8 % | – |
| bowtie2 end-to-end (3.1 default) | 45.4 % | 10.2 % | 2.7 % | 81.7 % | 1.5 min |
| (a) bowtie conversion-aware (1 + 2 T>C) | 60.5 % | 13.7 % | 6.9 % | 81.5 % | 1.9 min |
| (a) + budget `15:0,20:2,26:3` | 55.6 % | 9.6 % | 6.2 % | 85.2 % | – |
| bowtie2 conversion-aware (1 + 4) | 26.4 % | 0.5 % | 1.2 % | 98.2 % | 1.3 min |
| (b) NextGenMap SLAM-seq e2e | 57.1 % | 20.7 % | 6.2 % | 73.4 % | 59 min, 14.8 GB |
| (b) + budget | 51.1 % | 10.0 % | 5.4 % | 83.7 % | – |
| (c) HISAT-3N (3-letter) | 51.9 % | 5.4 % | 3.4 % | 90.6 % | 20 s |
| (c) + budget `15:0,20:2,26:3` | 46.1 % | 2.0 % | 2.9 % | 95.9 % | – |

Per read length (correct / wrong %):
* **The current default misplaces short reads with mismatches**: bowtie `-v 1`, 15–19 nt, one T>C:
  19 / 48; one other mismatch: 17 / 50. Reads ≥ 20 nt with ≥ 2 mismatches can never be placed correctly
  and 9–15 % of them go to a wrong locus.
* (a) bowtie conversion-aware rescues 2 T>C at ≥ 20 nt (20–25 nt: 0 → 79 / 7; > 25 nt: 0 → 91 / 3), but
  reads beyond the budget (3–4 T>C) are misplaced more often (20–25 nt: 12 → 37 % wrong) and reads with
  one real mismatch lose to loci that differ only by T>C (m1c0 57 → 48 % correct).
* (c) HISAT-3N: recall independent of the conversion count (m0: 62/57/56/54/53 % for 0–4 T>C; > 25 nt:
  90–91 %, ≤ 2 % wrong); weak for 15–19 nt (perfect reads 20 % correct – the 3-letter alphabet makes them
  multimappers) and for reads with an additional mismatch (10–17 %; 20–25 nt: ~27 % wrong).
* bowtie2 conversion-aware with `-k 21`: unordered hit lists fill up with 5-mismatch hits, 91k reads
  suppressed – not usable in this form. NextGenMap: best raw recall but lowest precision, slow; its
  hash table overflows a 32-bit counter with `--kmer-skip 0` on GRCh38 (reported, results still sane).

Outlook for Phase 4: a hybrid (4-letter bowtie for short reads / reads without conversions, HISAT-3N for
≥ 20 nt conversion-rich reads) and the length budget are the most promising; real-data comparison below.

**Real data: ZFP36** (SRR1046759, 2,065,673 collapsed reads, genome-only GENCODE v50, otherwise default
config; `/DATA/CLIPs4U_runs/align_real`, `benchmark/alignment/compare_runs.py`, reference run = bowtie;
filtered = conversion specificity > 0.6; adapter = clusters containing the RA5 5' adapter
`[CT]T[AG][CT]AG[CT][CT][CT]GA[CT]GA[CT][CT]`):

| run | kept reads | multimapper-suppressed | clusters | filtered | pc genes (shared / new / lost) | 3'UTR clusters (shared / new / lost) | T>C events | ARE motif (MEME) | adapter clusters (reads) | wall time |
|---|---|---|---|---|---|---|---|---|---|---|
| bowtie `-v 1 -m 10` (default) | 600,770 | 242,524 | 2,997 | 2,382 | 1,458 | 1,643 | 36,663 | 1.5e-112 | 1 (9) | 26 min |
| bowtie + budget `15:0,20:1` | 421,238 | 242,524 | 2,733 | 2,173 | 1,369 (1,368 / 1 / 90) | 1,532 (1,531 / 1 / 112) | 30,660 | 3.3e-091 | 0 | 19 min |
| (a) bowtie conversion-aware | 714,364 | 405,887 | 11,012 | 10,030 | 3,502 (1,427 / 2,075 / 31) | 3,232 (1,585 / 1,647 / 58) | 480,691 | 3.4e-423 | 8 (16,128) | 50 min |
| (a) + budget `15:0,20:2,26:3` | 510,774 | 160,360 | 5,952 | 5,146 | 2,430 (1,393 / 1,037 / 65) | 2,710 (1,529 / 1,181 / 114) | 149,256 | 1.9e-216 | 1 (34) | 44 min |
| (c) HISAT-3N | 404,406 | 23,198 | 11,772 | 11,234 | 3,380 (1,253 / 2,127 / 205) | 2,270 (1,288 / 982 / 355) | 728,185 | 5.1e-622 | 21 (1,393) | 49 min |
| (c) + budget `15:0,20:2,26:3` | 218,244 | 20,221 | 4,337 | 3,804 | 1,871 (1,198 / 673 / 260) | 1,919 (1,242 / 677 / 401) | 111,238 | 3.1e-243 | 0 | 31 min |

(b) NextGenMap was not run on real data (59 min for 200k simulated reads, lowest precision).

* **Conversion-aware alignment recovers real binding sites.** (a) keeps 98 % of the default's protein-coding
  genes, adds 2,075 and makes the ARE (UAUUUAU) motif much stronger (E 1.5e-112 → 3.4e-423); T>C
  events increase 13×. HISAT-3N gives the strongest ARE (5.1e-622) but loses 205 default genes / 355
  3'UTR clusters (3-letter multimappers, short reads; consistent with the simulation).
* **5' adapter artefact.** Reads that still contain the RA5 5' adapter (`GTTCAGAGTTCTACAGTCCGACGATC`) align
  to genomic adapter look-alikes where adapter C sits on genome T, counted as T>C: with (a) 8 clusters /
  16,128 reads, an extra MEME motif `CTACAGTCYGAYGATC` (E 2.0e-094). The length budget removes them
  (1 cluster / 34 reads); HISAT-3N has 21 small ones. **Recommendation: set `five_prime_adapter` whenever
  conversion-aware alignment is used.**
* **The length budget trades sites for precision.** It halves (a) (11,012 → 5,952 clusters) and cuts
  HISAT-3N's 126k reads with ≥ 3 conversions to 1.4k. On the default bowtie it removes 30 % of kept reads
  but only 9 % of clusters (90 genes lost, nothing new). Whether the removed sites are false cannot be
  decided from ZFP36 alone - to be measured in Phase 4 (simulation per read class + La/SSB).
* Multimapper suppression rises with (a) (with up to 3 mismatches more reads have > 10 equally good hits); HISAT-3N
  suppresses few reads but rejects 316k for too many mismatches / conversions.
* Default unchanged (bowtie `-v 1 -m 10`); all approaches remain opt-in. Candidate default for Phase 4:
  (a) + budget, or the bowtie / HISAT-3N hybrid.

**Real data: La/SSB** (SSB_T1, extended reference, masking `none`, same collapsed reads as 2.8;
(a) + budget `15:0,20:2,26:3`, 2 h 04, peak 15.5 GB; values from the cluster tables, read-weighted):

| | bowtie `-v 1 -m 10` (2.8 `none`) | (a) + budget |
|---|---|---|
| distinct reads kept / multimapper-suppressed / budget-rejected | 2.23 M / 0.45 M / – | 3.28 M / 0.52 M / 1.15 M |
| clusters (filtered) | 13,810 (12,438) | 23,070 (20,470) |
| pc genes (shared / new / lost) | 3,051 | 4,573 (2,819 / 1,754 / 232) |
| tRNA reads in clusters: genomic genes / mature contigs | 68.6 M / 4.29 M | 81.2 M / 4.21 M |
| T>C per read: genomic tRNA / tRNA contigs / protein-coding | 0.75 / 0.46 / 0.26 | 0.86 / 0.60 / 0.43 |
| 5S reads in clusters (genome) | 0.83 M | 1.05 M |
| adapter clusters | 0 | 1 (17 reads) |
| top motifs | Alu 7.5e-217 / 1.0e-190 / 1.7e-168 | Alu 1.2e-222 / 4.4e-190 / 3.3e-189 |

* +47 % distinct reads and +67 % clusters; the largest gain is at genomic tRNA genes, where 2.8 showed reads are mostly pre-tRNAs
  (+12.6 M; leader/trailer split not recomputed). Motifs unchanged.
* Mature tRNA contigs gain conversions per read (0.46 → 0.60) but no reads. Part of this is probably
  modification-driven mismatches now accepted as conversions (the 2.8 conversion mask removed 27 % of the
  contig T>C events). **Combine conversion-aware alignment with `mask_conversions` for tRNA/rRNA work.**
* 232 pc genes lost (7.6 %), more than on ZFP36. Reads that the default kept with 1 mismatch can now lose
  to a better T>C-only locus or fall to the budget.

## Phase 4 – Reference / aligner experiment

### 4.1 Contig-preferring multimapper assignment
`multimapper_assignment: prefer_contigs` (requires `extended_reference`; not STAR): when the best stratum
of a read contains alignments to `ext_` contigs, only those are kept - the genomic copies neither count
as multimappers nor receive the read. Reads matching only a genomic locus (pre-tRNAs with leader /
trailer) stay there; reads whose best hit is genomic (fewer mismatches) are not pulled to a contig.
bowtie switches to `-v N --best -k 101` + selection step (tRNA genes have up to ~30 identical copies;
the contig hit must be in the list). A full best-first list still assigns to a listed contig hit when no
unlisted hit can be better (`no_better_unlisted`: t_max >= o*+c* and, for o* > 0, t_max > o*-1+K);
aligners without best-first order (bowtie2, HISAT-3N) keep suppressing full lists. Count in the
selection stats: `assigned_to_contig`.

### 4.2 Small-RNA simulator
`benchmark/smallrna/simulate_smallrna.py`: 20,000 reads per class, lengths as collapsed La/SSB reads
(15–40 nt), sense, end-to-end: mature tRNA (contigs incl. CCA; 5' / 3' / internal fragments, nuclear +
mt), pre-tRNA (genomic tRNA genes; >= 3 nt of 15-nt leader or of the trailer up to the first T4
terminator), 45S (mature 18S / 5.8S / 28S vs spacer), other contig RNAs (5S, snRNAs, 7SL, 7SK, Y,
vault, RPPH1, RMRP), mRNA background. Balanced 0–2 T>C × 0–1 other mismatch × 0–1 modification-like
mismatch (tRNA classes; at m1A / m1G / m2,2G / m3C / I / m1I / acp3U / m3U sites from
`modification_sites.bed`; I -> G, else random). All reads verified against their truth sequence.
`evaluate_smallrna.py`: contig-derived reads -> contig / genomic copy of the source contig
(`genomic_copies.bed`) / other contig / identical sequence elsewhere / wrong; genome-derived reads ->
correct / contig / equivalent / wrong.

### 4.3 Grid on simulated reads (bowtie)
`/DATA/CLIPs4U_runs/smallrna_sim`; % of reads of each class (rest: not aligned, equivalent);
wrong = all classes pooled (140k reads):

| reference / approach | tRNA contig / copy / other contig | pre-tRNA leader / trailer correct | ncRNA contig / copy | 45S mature contig / copy | 45S spacer contig / identical elsewhere | mRNA correct | wrong |
|---|---|---|---|---|---|---|---|
| genome, bowtie -v1 | 0 / 10 / 0 | 28 / 27 | 0 / 21 | 0 / 42 | 0 / 44 | 40 | 10.4 % |
| genome, bowtie -v2 | 0 / 20 / 0 | 52 / 52 | 0 / 33 | 0 / 66 | 0 / 66 | 62 | 16.2 % |
| genome, conv.-aware + budget | 0 / 20 / 0 | 54 / 55 | 0 / 37 | 0 / 73 | 0 / 76 | 70 | 9.3 % |
| none, bowtie -v1 | 13 / 5 / 6 | 28 / 27 | 13 / 10 | 5 / 35 | 5 / 38 | 40 | 9.8 % |
| none, conv.-aware + budget | 23 / 9 / 10 | 54 / 54 | 20 / 20 | 8 / 61 | 10 / 66 | 70 | 8.1 % |
| **none + prefer, bowtie -v1** | 21 / 0 / 14 | 28 / 27 | 40 / 0 | 49 / 1 | 49 / 0 | 40 | 9.2 % |
| none + prefer, bowtie -v2 | 38 / 0 / 26 | 51 / 52 | 60 / 0 | 78 / 1 | 76 / 0 | 62 | 12.8 % |
| **none + prefer, conv.-aware + budget** | 37 / 0 / 22 | 54 / 54 | 61 / 0 | 80 / 1 | 80 / 0 | 71 | 8.4 % |
| partial, bowtie -v1 | 18 / 0 / 11 | 0 / 0 | 22 / 0 | 45 / 0 | 6 / 38 | 40 | 10.1 % |
| partial, conv.-aware + budget | 34 / 0 / 20 | 0 / 1 | 38 / 0 | 79 / 0 | 12 / 65 | 70 | 8.7 % |
| full (= partial for all classes) | | | | | | | |

* **prefer_contigs replaces masking.** It puts contig-derived reads on the contigs at least as well as
  copy masking (mature tRNA 37 vs 34 %, 45S mature 80 vs 79 %) and much better where masking only covers
  identical copies (ncRNA 61 vs 38 %: functional copies that differ slightly from the contig and
  pseudogenes stay unmasked; 45S spacer 80 vs 12 %: rDNA fragments outside `genomic_copies.bed`) - while
  pre-tRNA reads keep their genomic locus (54 % correct vs 0–1 % with masking, where 80–94 % become
  unaligned). mRNA background and the overall wrong rate are unchanged.
* **Other contig** for mature tRNA reads (14–26 %) is a related tRNA: 99 % same amino acid, 80 % same
  anticodon (isodecoders differ by few nt; a read with a mismatch can match a sibling better). Fine for
  isotype / anticodon-level summaries, not for isodecoder resolution.
* **Conversion-aware + budget** is the best aligner setting for every class: recall of -v2 with the
  wrong rate of -v1 (mRNA 70 % correct / 7.7 % wrong vs -v1 40 / 11.0, -v2 62 / 15.6).
* `full` masking adds nothing over `partial` for these classes (flank / intron masking matters only for
  reads that would otherwise land in the flanks).
* ncRNA reads are wrong in ~17 % in every setting. With none + prefer + conv.-aware + budget (3,646 reads):
  mostly RNY3/4/1, RNU6-1/-7 and 5S reads on degenerate pseudo-copies annotated snRNA (1,147),
  misc_RNA (1,059), inside protein-coding / lncRNA genes (1,499, retrocopies) or rRNA pseudogenes (155).
  The simulated mismatch makes the read match a copy better than its source. Idea for 4.5: prefer a
  contig hit up to one mismatch worse than the best hit (risk: pulls genuine copy-derived reads).
* **`contig_mismatch_slack: 1`** (experimental, opt-in; with `prefer_contigs`): a contig hit with one
  more mismatch (incl. conversions) than the best genomic hits wins, if its stratum is fully listed
  (bowtie `-k 101 --best`: the worst listed hit has more mismatches). Simulated reads, reference `none`
  (% of class, contig / other contig / wrong / not aligned):

  | class | prefer | prefer + slack 1 | conv.-aware + budget + prefer | ... + slack 1 |
  |---|---|---|---|---|
  | mature tRNA | 20.6 / 13.5 / 6.8 / 59.0 | 21.0 / 14.0 / 5.9 / 59.1 | 37.3 / 22.0 / 6.7 / 33.9 | 38.3 / 23.2 / **3.3** / 35.1 |
  | ncRNA | 39.7 / 4.7 / 16.3 / 39.3 | 43.1 / 5.1 / 12.5 / 39.2 | 60.7 / 6.0 / 18.2 / 15.1 | **70.0** / 7.9 / **4.7** / 17.4 |
  | 45S mature | 48.7 / 0.0 / 5.8 / 44.8 | 49.5 / 0.1 / 5.2 / 44.8 | 79.5 / 0.0 / 3.5 / 15.6 | 81.3 / 0.0 / 2.1 / 16.5 |
  | 45S spacer | 48.7 / 0.0 / 7.8 / 43.5 | 49.7 / 0.0 / 6.8 / 43.5 | 80.3 / 0.0 / 5.8 / 13.9 | 82.1 / 0.0 / 2.7 / 15.2 |

  mRNA and pre-tRNA (leader / trailer) reads are identical with and without slack (correct 70.5 %,
  54.1 / 54.3 % with conv.-aware + budget), so in the simulation the slack takes nothing from genomic
  RNAs. Reads switched: 1,145 (prefer) / 5,179 (conv.-aware + budget). "Not aligned" rises by ~1 point
  with the budget: the contig hit has one mismatch more and can exceed the length budget (fixed in d96140e:
  the read then stays on its genomic hit). The
  simulation has no transcribed pseudo-copies, so the risk named above must be checked on real data.

### 4.3b Other aligners on simulated reads (bowtie2, HISAT-3N, STAR)
Extended indexes for `ext_all_none` (built once, 14 cores; `/DATA/CLIPs4U_runs/ext_indexes`):

| index | time | peak RAM | size |
|---|---|---|---|
| bowtie (existing) | 48 min | – | 3.0 GB |
| bowtie2 | 1 h 28 | 7.4 GB | 3.9 GB |
| HISAT-3N (T>C) | 1 h 33 | 6.4 GB | 8.5 GB |
| STAR (`--sjdbOverhang 100`, needs `--limitGenomeGenerateRAM 45000000000`) | 1 h 03 | 39.5 GB | 29 GB |
| STAR genome only (same parameters) | 57 min | 39.8 GB | 29 GB |

Same 100k simulated reads as 4.3 (`/DATA/CLIPs4U_runs/smallrna_sim/eval_aligners.tsv`), % of class:
contig-derived classes = reads on the source contig (+ other contig for mature tRNA) / wrong; genome-derived =
correct / wrong. No read was rejected for soft clips in any run (STAR runs EndToEnd).

| run | mature tRNA: contig+other / wrong | ncRNA | 45S mature | mRNA: correct / wrong | pre-tRNA leader |
|---|---|---|---|---|---|
| genome, bowtie -v1 | – (copy 10.4) / 10.6 | – (copy 21.4) / 18.0 | – (copy 42.2) / 6.4 | 40.0 / 11.0 | 28.0 / 6.3 |
| genome, bowtie2 | – (copy 10.2) / 9.0 | – (copy 21.0) / 12.6 | – (copy 42.2) / 4.3 | 39.0 / 7.8 | 27.7 / 5.3 |
| genome, HISAT-3N + budget | – (copy 14.2) / 7.4 | – (copy 26.4) / 11.1 | – (copy 54.4) / 0.6 | 49.8 / 3.3 | 35.2 / 1.5 |
| genome, STAR | – (copy 9.3) / 9.8 | – (copy 19.5) / 18.9 | – (copy 38.7) / 6.9 | 34.6 / 11.1 | 25.1 / 5.7 |
| genome, STAR 2 mm | – (copy 14.8) / 18.2 | – (copy 25.5) / 27.0 | – (copy 52.0) / 11.5 | 44.5 / 17.0 | 37.8 / 10.6 |
| none, bowtie2 (random) | 17.5 / 6.8 | 12.1 / 12.0 | 4.4 / 4.3 | 39.0 / 7.9 | 27.8 / 5.2 |
| none, bowtie2 + prefer | 33.9 / 6.2 | 42.0 / 14.5 | 48.3 / 5.0 | 39.5 / 9.2 | 27.7 / 5.7 |
| none, HISAT-3N + prefer | 36.5 / 9.4 | 45.8 / 18.5 | 57.7 / 3.8 | 52.0 / 8.2 | 36.6 / 5.4 |
| none, HISAT-3N + budget + prefer | 34.9 / 4.1 | 44.4 / 13.2 | 55.5 / 0.8 | 50.2 / 3.7 | 35.1 / 1.5 |
| none, STAR | 16.5 / 8.1 | 11.0 / 18.7 | 4.0 / 6.9 | 34.7 / 11.1 | 24.8 / 5.7 |
| none, bowtie + prefer (4.3) | 34.1 / 6.8 | 44.4 / 16.3 | 48.7 / 5.8 | 39.9 / 11.1 | 27.8 / 6.3 |
| none, bowtie conv.-aware + budget + prefer (4.3) | **59.3** / 6.7 | **66.7** / 18.2 | **79.5** / 3.5 | **70.5** / 8.7 | **54.1** / 4.4 |
| ... + `contig_mismatch_slack: 1` | **61.5** / **3.3** | **77.9** / **4.7** | **81.3** / 2.1 | **70.5** / 8.7 | **54.1** / 4.4 |

* **bowtie2** (end-to-end, `--score-min` = 1 mismatch) behaves like bowtie `-v 1` (same recall, slightly fewer
  wrong reads) and gains nothing for small RNAs; it takes longer to index and align. prefer_contigs works with
  it as with bowtie.
* **HISAT-3N + budget** is the most precise aligner: wrong rates of 0.8–4 % for every class (mRNA 3.7 % vs
  8.7 % with conv.-aware bowtie), but it aligns fewer reads (mRNA 50 vs 70 % correct; pre-tRNA 35 vs 54 %),
  consistent with 3.3 (short reads with conversions are three-letter multimappers).
* **STAR** is the weakest: lowest recall at 1 mismatch, highest wrong rates at 2 mismatches, and it reports one
  hit per read, so contig preference is not possible (contigs get only 4–17 % on `none`). Not recommended
  for small-RNA / PAR-CLIP reads; it remains available for compatibility.
* Highest recall stays with **bowtie conv.-aware + budget + prefer_contigs**, and `contig_mismatch_slack: 1`
  brings its small-RNA wrong rates down to the level of HISAT-3N without costing genomic RNAs. The remaining
  gap is mRNA precision (8.7 vs 3.7 % wrong); a bowtie / HISAT-3N hybrid (3.3 outlook) is not pursued for the
  default.

### 4.4 La/SSB with prefer_contigs
SSB_T1, extended reference `none`, bowtie `-v 1` + `prefer_contigs` (1 h 27; alignment selection is
single-threaded python and was the slowest part of the alignment). Read counts in clusters:

| | none (2.8) | partial (2.8) | **none + prefer** | none, conv.-aware + budget (3.3) | **none, conv.-aware + budget + prefer** |
|---|---|---|---|---|---|
| distinct reads kept / suppressed | 2.23 M / 0.45 M | 1.81 M / 0.34 M | 2.36 M / 0.31 M (0.43 M assigned to a contig) | 3.28 M / 0.52 M | 3.62 M / 0.20 M (0.82 M assigned to a contig) |
| clusters (filtered) | 13,810 (12,438) | 13,228 (12,114) | 13,169 (12,165) | 23,070 (20,470) | 24,205 (21,644) |
| tRNA reads: mature contigs / genomic genes | 4.29 M / 68.56 M | 14.59 M / 2.39 M | **19.26 M / 63.79 M** | 4.21 M / 81.18 M | **19.21 M / 75.82 M** |
| 5S reads: contig / genome (pseudogenes, partial copies) | – / 0.83 M | 0.46 M / 17.21 M | **2.86 M / 0.85 M** | – / 1.04 M | **2.72 M / 1.22 M** |
| 45S contig reads | 0.11 M | 1.42 M | 1.47 M | 0.14 M | 1.32 M |
| T>C per read, tRNA contigs / genomic tRNA | 0.46 / 0.75 | 0.47 / 0.62 | 0.48 / 0.77 | 0.60 / 0.86 | 0.60 / 0.88 |

* prefer_contigs gives the contigs more reads than masking (tRNA 19.3 vs 14.6 M, 45S equal) **and**
  keeps 93 % of the genomic tRNA (pre-tRNA) reads of `none`.
* 5S: masking pushed 17 M reads onto partial 5S copies / pseudogenes (2.8); with prefer_contigs the
  identical copies are not masked, so these reads tie with the contig and go there (2.86 M); only
  0.85 M stay on the genome, as in `none`.
* mRNA level: pc genes 3,042 (2,787 shared with `none` / 255 new / 264 lost); bowtie `-m 10` vs the
  selection step choose different random copies for the 0.85 M multimapping reads, which probably
  explains most of the turnover (not verified).
* **Candidate default (conv.-aware + budget + prefer_contigs, last column)**: the effects add up.
  Contigs get as many reads as with prefer_contigs alone (tRNA 19.2 M, 5S 2.7 M, 45S 1.3 M), genomic
  tRNA keeps 93 % of the conv.-aware run, and clusters (24,205), pc genes (4,758: 2,819 shared with
  `none` / 1,939 new / 232 lost) and UTR clusters (1,662) go slightly above conv.-aware + budget alone
  (23,070 / 4,573 / 1,640). Reads suppressed as multimappers drop from 0.52 to 0.20 M, because a tie
  between a contig and its genomic copies is no longer a multimapper. Selection log: 1.21 M reads
  rejected by the length budget, 1.48 M by mismatches, no soft clips or indels.
* Run time 3 h 33 (max RSS 15 GB). The run started before the selection speed-up (aecbd4e), so
  `-k 101` alignments (154 M rejected) went through single-threaded selection; with the current code
  the selection step should be roughly 5x faster.
* bowtie2 / HISAT-3N on the extended reference are still to be run.
* **`contig_mismatch_slack: 1` on top of the candidate** (run with the pre-fix slack code, before d96140e:
  short reads whose contig hit failed the budget were dropped, +16 k reads rejected by the budget):
  130 k reads switched to a contig. tRNA contigs 19.21 → 20.54 M, 5S contig 2.72 → 3.66 M, 45S unchanged
  (1.32 / 1.33 M); genomic tRNA 75.82 → 75.02 M. But reads in pc-gene clusters drop 1.59 → 1.11 M and
  lncRNA 1.69 → 1.22 M (reads from 5S / tRNA-like repeat copies inside genes now go to the contigs),
  clusters 24,205 → 22,966, pc genes 4,758 → 4,646 (5 new / 117 lost), UTR clusters 1,662 → 1,646.
  The slack moves more 5S / tRNA reads onto contigs, at the cost of about 2 % of pc genes. This agrees
  with ZFP36 (4.4b), so the default stays 0.

### 4.4b ZFP36 mRNA control
ZFP36 (SRR1046759, 3'UTR / ARE binder) on the extended reference `none`, same settings as 4.4
(`/DATA/CLIPs4U_runs/zfp36_ext`; pc genes / 3'UTR clusters as shared / new / lost vs `none`):

| | genome only, bowtie -v1 (3.3) | none | none + prefer | genome only, conv.-aware + budget (3.3) | none, conv.-aware + budget | **none, conv.-aware + budget + prefer** |
|---|---|---|---|---|---|---|
| kept / suppressed reads | 600,770 / 242,524 | 594,204 / 249,567 | 624,737 / 219,034 | 510,774 / 160,360 | 505,464 / 166,176 | 556,219 / 115,822 |
| clusters (filtered) | 2,997 (2,382) | 2,979 (2,367) | 2,634 (2,407) | 5,952 (5,146) | 5,957 (5,149) | **6,074 (5,649)** |
| pc genes | 1,458 | 1,457 | 1,452 (1,296 / 156 / 161) | 2,430 | 2,426 (1,392 / 1,034 / 65) | **2,579 (1,397 / 1,182 / 60)** |
| 3'UTR clusters | 1,643 | 1,643 | 1,667 (1,429 / 238 / 214) | 2,710 | 2,710 | **2,842** (1,533 / 1,309 / 110) |
| ARE motif (MEME E) | 1.5e-112 | 4.2e-111 | 5.5e-096 | 1.9e-216 | 2.3e-193 | 1.2e-200 |
| reads on 45S contig / lncRNA / repeat clusters | – / – / – | 48k / 280k / 94k | 731k / 5k / 9k | – | 52k / 252k / 172k | 682k / 19k / 25k |
| wall time (MEME share) | 26 min | 45 min | 42 min | 44 min | 2 h 17 (~1 h 50) | 4 h 55 (~4 h) |

* **The extended reference does not change mRNA results**: `none` vs genome only is identical at the gene /
  3'UTR level for both aligner settings.
* **prefer_contigs moves rRNA, not mRNA**: ~0.7 M reads that sat in "lncRNA" / repeat clusters on genomic rDNA
  copies (chr21 p-arm, unplaced scaffolds) and in intronic 28S fragments of pc genes (SLCO5A1, GCNT1, HFM1:
  ~15k reads) go to the 45S contig. That is the whole drop in clusters (2,979 → 2,634) and the pc-read loss;
  filtered clusters rise. The pc-gene turnover with plain bowtie (156 / 161) is small genes near the cut-off.
* **Candidate default (last column)**: most sites of all runs (2,579 pc genes, 2,842 3'UTR clusters, only 60 /
  110 lost vs `none`), ARE as strong as conv.-aware + budget alone. Fewer reads are suppressed (116k vs 166k):
  contig ties are no longer multimappers and `-k 101` (instead of `-k 21`) lets the selection prove more best
  strata complete (likely the main source of the extra 150 genes; not verified). No soft-clipped reads.
* **`contig_mismatch_slack: 1` on top** (15,291 reads switched to a contig): 5,943 clusters, 2,555 pc genes
  (0 new / **24 lost**), 2,841 3'UTR clusters, ARE 8.0e-176. The lost genes are small clusters (5–105 reads) in
  introns / 5' UTRs; about half are rRNA / tRNA-like fragments (e.g. CD74: 18S 5' end, GRID2 / CPXM2: tRNA),
  the others (CD96, BASP1, LASP1, ...) look like genuine sites whose reads also match the 45S with one
  mismatch. 45S contig +18k reads, repeat clusters -7k. Real data thus shows the risk the simulation could not:
  slack stays opt-in (Phase 4.5). This run predates the budget fix of the slack (d96140e: short reads whose
  1-mismatch contig hit exceeds the length budget were dropped instead of staying on the genome).
* **MEME is now the slowest step**: on conv.-aware runs (5–5.5k filtered clusters, 2–3x the default) it takes
  2–4 h single-threaded, longer than the alignment (fixed in Phase 6.0: STREME default). To do for Phase 5: cap the MEME input (e.g. top N clusters
  by read count) or use STREME (`motif_enrichment_method: streme`).

### 4.5 Default strategy (decision)
**New defaults** (dbfde41; empty config values resolve to them, `config/README.md`):

| key | default | resolved when empty |
|---|---|---|
| `extended_reference` | `""` | on for the built-in genomes (hs / mm GENCODE); off with `genome_fasta` or user-supplied `*_index_dir` |
| `genomic_copy_masking` | `none` | – |
| `multimapper_assignment` | `""` | `prefer_contigs` with the extended reference (not STAR), else `random` |
| `conversion_aware` | `""` | on for bowtie (`-v 3 -k 101 --best` + selection: ≤ 1 other mismatch + ≤ 2 conversions), off for bowtie2 / STAR |
| `mismatch_length_budget` | `""` | `15:0,20:2,26:3` with conversion-aware alignment (incl. HISAT-3N / NGM); `off` disables |
| `contig_mismatch_slack` | `""` | 0 (opt-in) |

The pre-4.5 behaviour is `extended_reference: False`, `conversion_aware: False` (bowtie `-v 1 -m 10` on the
genome). Revert the defaults with `git revert dbfde41`.

**Evidence** (4.3, 4.3b, 4.4, 4.4b):
* Simulated small-RNA / mRNA reads: the default has the highest recall of every class (mRNA 70.5 % correct vs
  40 % for the old default, pre-tRNA 54 vs 28 %, mature tRNA on a contig 59 %, 45S 80 %) at the old default's
  wrong rate (mRNA 8.7 vs 11.0 %).
* La/SSB: 19.2 M tRNA reads on mature contigs plus 93 % of the genomic (pre-)tRNA reads, 5S off pseudogenes,
  24,205 clusters (old default 13,810); no soft-clipped reads.
* ZFP36 (mRNA control): 2,579 pc genes (old default 1,457; 60 of these lost), 2,842 3'UTR clusters, ARE motif
  E 1.2e-200 (old 4.2e-111); rRNA reads leave rDNA copies / introns for the 45S contig. The extended reference
  itself changes nothing at the mRNA level.

**Alternatives kept (documented, opt-in):**
* `genomic_copy_masking: partial / full` – masking instead of contig preference; needed only for STAR (one hit
  per read) or other non-selecting setups. Loses pre-tRNA reads, `partial` moves 5S reads onto pseudogenes.
* `aligner: hisat3n` (+ default budget) – highest precision (wrong rates 1–4 % in every class) at ~70 % of the
  recall; for analyses where false sites cost more than missed ones. Index: 1 h 33, 8.5 GB.
* `aligner: bowtie2` – no gain over bowtie for these reads; useful when indels or local alignment (with
  `soft_clipping: hard_clip`) are wanted.
* `aligner: star` – lowest recall / highest wrong rates for small RNAs; no contig preference or conversion-aware
  mode. Kept for compatibility; not recommended for PAR-CLIP.
* `contig_mismatch_slack: 1` – fewer misplaced snRNA / Y RNA / 5S reads (simulation), but takes small sites from
  ~1 % of pc genes (ZFP36) and ~2 % on La/SSB (4.4: +1.3 M tRNA / +0.9 M 5S contig reads, -0.5 M pc-gene
  reads). Worth it only when the small RNAs themselves are the question.

**Costs / caveats:** first run builds the extended genome and bowtie index (~1 h, 3 GB); conversion-aware
runs produce 2x the clusters, and MEME on them takes 2–4 h single-threaded (Phase 5: cap the MEME input or use
STREME). Set `five_prime_adapter` (adapter remnants give false T>C with conversion-aware alignment, 3.3).

## Phase 5 – PCLIPtools integration
Polash & Hafner, NAR 2026 (gkag062); upstream `pcliptools-cluster` v0.7.3
(github.com/paulahsan/pcliptools @ c0dd53a, CC0, Bash + R).

### 5.1 Caller (`workflow/lib/clips4u/pcliptools.py`, `workflow/scripts/pcliptools_call.py`)
Python reimplementation instead of wrapping the upstream scripts, because upstream on CLIPs4U data:
* annotation needs Ensembl `gene_biotype` (GENCODE has `gene_type`: the awk step exits);
* the reverse strand is handled with `tr "ATCG," "TAGC."` on whole mpileup lines, which also rewrites
  chromosome names (`ext_tRNA-Ala-AGC-1`, `chrUn_GL…`), so their minus-strand groups lose their statistics;
* "confident" clusters also require a unique Ensembl gene (intergenic, contig and multigenic groups are dropped).

Method, as upstream: per strand, mpileup-equivalent counts over primary alignments with MAPQ >= 55 and base
quality >= 20 (depth also counts deletions and spliced gaps, as mpileup); read groups from `bedtools
genomecov` coverage of all primary alignments (deletions do not cover) >= 3, cut into 50 nt windows from the
region start, >= 11 nt kept, windows without T>C dropped; error rate = genome-wide non-T>C mismatches /
depth / 11, replaced by the windows' own non-T>C rate when smaller; one-sided Poisson test
`P(X >= T>C | coverage x rate)`, p rounded to 3 decimals, BH FDR <= 0.05. Upstream naming kept
(`forward_rg_N` / `reverse_rg_N`, numbered over all windows incl. untested ones).

Verified: on two synthetic BAMs (both strands, T>C, background mismatches, low base qualities, deletions,
MAPQ-1 multimappers, secondary alignments, > 50 nt regions) every window, name, count, Poisson
probability, p-value and FDR equals upstream's `readgroup-stat.tsv` (`tests/test_pcliptools.py`,
`PCLIPTOOLS_UPSTREAM=<upstream bin/> pytest -m integration`). Differences on purpose: chromosome names are
not complemented, `loc_T2C` counts positions (upstream counts digit runs, so 101 counts twice), `N` reference
positions have no mismatches (upstream reuses the previous line's counts), conversion configurable
(`G>A`). Reads count once per alignment (collapsed reads, as upstream); collapsed copy numbers only go into
the PARalyzer-compatible `ReadCount`. Speed: 3.6 M La/SSB alignments in 4 min, 110 MB.

Outputs: `pcliptools/<sample>.resulting-metrics.tsv` (upstream columns, all tested groups),
PARalyzer-format `.groups` (all tested groups) / `.clusters` (FDR <= 0.05; 1-based inclusive, minus-strand
sequence reverse-complemented, ModeLocation = position with most T>C), `.summary.json` (error rates).

### 5.2 MAPQ from NH
The selection step sets MAPQ as STAR (255 unique, 3 for 2 hits, 1 for 3–4, 0 above), so PCLIPtools'
MAPQ >= 55 keeps its unique-reads semantics; reads assigned to a single contig by `prefer_contigs` are
unique. PARalyzer ignores MAPQ (ZFP36: byte-identical clusters with all MAPQ 255 vs 0). Legacy bowtie
(`-m`, no selection step) still writes 255 for every reported read.

### 5.3 / 5.4 Workflow
`peak_caller: paralyzer | pcliptools | both` (+ `pcliptools_*` parameters). `PEAK_FILES` / `peak_file()`
(`rules/paralyzer.smk`) choose the groups / clusters / utilized BAM for conversion statistics, annotation,
bigWigs, small-RNA summary and the report (`report.Rmd` takes `peak_dir` / `peak_label`). `pcliptools`:
PARalyzer is not run. `both`: downstream on PARalyzer; PCLIPtools gets its own conversion statistics and
annotation (`stats|annot|genome_viewer_files/<sample>_pcliptools_*`) and `consensus_clusters.py` merges both
(chains of same-strand overlaps) into `annot/<sample>_consensus_clusters.tsv` (called_by, annotation from
the PARalyzer member with most reads, both callers' statistics) and `<sample>_consensus_both.bed`; report
section "PARalyzer vs PCLIPtools". Tests: config, dry-run DAGs for both modes, consensus unit tests,
end-to-end `pcliptools` (planted sites, contig clusters, utilized reads unique) and full `both` run with
report.

### 5.5 PARalyzer vs PCLIPtools (ZFP36, La/SSB)
`peak_caller: both` on the Phase 4.5 default setup (extended reference, conversion-aware bowtie, length
budget, `prefer_contigs`); `benchmark/peak_callers/compare_callers.py` (k-mer fraction in clusters ± 10 nt,
background = same windows shifted 300 nt downstream in transcript orientation). Runtime to the consensus
table (no MEME): ZFP36 26 min (16 GB RSS), La/SSB 1 h 37 min.

ZFP36 (ARE `TATTTAT`; PCLIPtools error rate 0.00145 vs T>C rate 0.026, 9,218 of 10,374 tested groups significant):

| set | clusters | pc genes | 3'UTR | TATTTAT (shift) | ATTTA (shift) |
|---|---|---|---|---|---|
| PARalyzer | 6,074 | 2,618 | 2,885 | 0.204 (0.014) | 0.428 (0.099) |
| PCLIPtools | 9,218 | 3,603 | 3,986 | 0.188 (0.012) | 0.389 (0.092) |
| both | 4,618 | 2,287 | 2,612 | 0.219 (0.014) | 0.461 (0.102) |
| PARalyzer only | 1,421 | 485 | 261 | 0.158 (0.014) | 0.326 (0.095) |
| PCLIPtools only | 4,499 | 2,093 | 1,369 | 0.163 (0.011) | 0.331 (0.090) |

pc genes shared / PARalyzer only / PCLIPtools only: 2,354 / 264 / 1,249. PCLIPtools-only clusters are as
ARE-enriched over local background (~15x) as PARalyzer-only ones: the extra clusters look real.

La/SSB (PCLIPtools error rate 0.0018 vs T>C 0.031, 29,077 of 37,119 tested groups significant):

| set | clusters | pc genes | 3'UTR | median width | TTTT (shift) |
|---|---|---|---|---|---|
| PARalyzer | 24,205 | 5,139 | 1,773 | 29 | 0.254 (0.288) |
| PCLIPtools | 29,077 | 6,129 | 2,469 | 23 | 0.218 (0.255) |
| both | 17,004 | 4,173 | 1,317 | 31 | 0.269 (0.298) |
| PARalyzer only | 6,933 | 1,917 | 438 | 25 | 0.228 (0.274) |
| PCLIPtools only | 10,191 | 3,554 | 1,067 | 21 | 0.184 (0.234) |

pc genes shared / PARalyzer only / PCLIPtools only: 4,408 / 731 / 1,721. No k-mer signal (La binds the
3' oligo-U of Pol III transcripts, not an internal motif), so the La comparison rests on the small RNAs:
* PARalyzer covers 260 tRNA contigs (19.2 M collapsed reads in clusters), PCLIPtools 234 (7.5 M): tRNA
  isodecoder reads are multimappers (MAPQ < 55) and PCLIPtools drops them by design.
* PARalyzer gives one cluster per small RNA (RNA5S1, VTRNA1, RNY, U6, 7SK…); PCLIPtools cuts the same
  RNAs into 50 nt windows (e.g. 3 RNA5S1, 6 VTRNA1, 7 RN7SK clusters), which is less convenient for
  per-RNA summaries.

Conclusions:
* PCLIPtools' test is weakly selective (non-T>C error /11 is ~18x below the T>C rate, so 78–89 % of tested
  groups pass); in practice it calls "windows with enough reads and some T>C". On mRNA (ZFP36) this gives
  ~50 % more clusters / ~40 % more genes with the same motif enrichment.
* For small-RNA binders (La) the unique-reads requirement loses multi-copy tRNAs; PARalyzer (which uses
  all assigned reads) is better suited.
* Default stays `peak_caller: paralyzer` (unchanged results, small-RNA friendly); `both` is recommended when
  the consensus or the extra mRNA sites are wanted (the `both` clusters are the most motif-rich set).
  Revisit in Phase 6 with the PCLIPtools datasets (MATR3, DHX36, HNRNPK).

## Phase 6 – Benchmark

### 6.0 Motif search: STREME default, input cap
MEME took 2–4 h per run on all filtered clusters, too slow for the benchmark (~20 datasets x callers).
ZFP36 (`peak_caller: both` run, 5,520 filtered clusters outside tRNA / rRNA):

| method | input | time | top motifs |
|---|---|---|---|
| STREME `--rna --minw 4 --maxw 12` | all 5,520 | 8 s | 1: HHHHUAUUUAU, 2: CHAAUA |
| STREME | top 1,000 by reads | 4 s | 1: UAUUUAUK, 2: UUUUAAAKUAA |
| MEME `-dna -mod anr -evt 0.05 -minw 3` | top 1,000 | 575 s | 1: GRTGATSATSATS… (repeat), 2: GC-rich, 3: …TATTTATD |

* `motif_enrichment_method` default `streme` (was `meme`); `--rna` = given strand only, the clusters are
  extracted strand-specifically (`bedtools getfasta -s`).
* `motif_enrichment_params` empty = per-method defaults (`DEFAULT_MOTIF_PARAMS`); before, the MEME
  parameters were the default for every method.
* The rule used MEME's command line for all methods (`<tool> <fasta> -oc <dir>`), so `streme` / `dreme` failed;
  now `streme --p … --oc …`, `dreme -p … -oc …`.
* `motif_max_clusters`: motif search on the N clusters with most reads (`motif_input_bed.py --max-clusters`);
  empty = 1000 for MEME, all for STREME / DREME.

## 7. Known limitations / next steps

* R steps are covered only by the end-to-end test (no unit tests); `annot_groups_and_clusters.R` and `report.Rmd` still rely on column positions and parse tool logs with shell commands.
* With no annotation overlap at all for the *clusters* themselves (not the random background), the annotation script would still fail; unrealistic for real genomes but not handled.
* Per-rule conda environments / containers (`conda:` directives) not yet introduced – one environment
  for the whole workflow.
* No CI yet (GitHub Actions planned).
* `test_data/ZFP36.yaml` adapters do not match the public SRA reads (see real-data validation); the ZFP36 test FASTQ is a git-lfs object that cannot be downloaded from GitHub; a small synthetic test dataset is now generated by
  `tests/make_synthetic_project.py`.
* Scientific extensions discussed in the review (conversion-aware alignment, replicate handling,
  background models, alternative peak callers) are not part of this branch yet.
* Genomic-copy masking removes pre-tRNA (leader/trailer) reads and moves 5S reads onto partial
  pseudogene copies (La/SSB, 2.8); the default is now contig preference without masking (Phase 4.5).
* MEME takes 2–4 h on conversion-aware runs (2x the clusters); cap its input or default to STREME (Phase 7).
* `motif_exclude_small_rna` uses the cluster's best annotation: tRNA/5S fragments inside genes are not
  excluded (could use overlap with `small_rna_regions.bed`).
