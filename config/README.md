Most of the parameters for CLIPs4U run have to be set up in your custom [YAML](https://en.wikipedia.org/wiki/YAML) file (for example `config.yaml`). 
You can edit `config.yaml`, which is an empty config file in any text editor and set all parameters.

**NOTE:** at least one adapter sequence (3' or 5') is required. All other parameters have defaults.

**NOTE:** the configuration is validated when the workflow starts; misspelled keys produce a warning and invalid values (e.g. an unknown aligner or conversion) stop the run with a clear message.

New keys on the `dev` branch:
* `samplesheet` - TSV/CSV file with columns `sample` and `fastq`; alternative to `input_files`
* `resources_dir` - where downloaded genomes/annotations and aligner indexes are stored and reused (default `CLIPs4U/resources`)
* `conversion_specificity_cutoff` - threshold used for the `*_filtered` cluster files and bigWigs (default `0.6`)
* `peak_caller` - `paralyzer` (default), `pcliptools` or `both` (Phase 5, see below)

**NOTE:** when you do not provide path to your input file(s), CLIPs4U uses all FASTQ files (`.fq`, `.fq.gz`, `.fastq`, `.fastq.gz`) in the working directory; if there are none, it runs with the test dataset (ZFP36.fq.gz) and prints a warning. Sample names are the file names without the FASTQ extension.

The configuration file contains seven main sections:
* exec and input paths and hardware settings
* genome file and genomic annotations
* adapter trimming and reads collapsing
* removing repetitive elements
* genome alignment
* PARalyzer params
* motif enrichment params
  
Default configuration file is stored in `config/default_config.yaml`

Exec and input paths and hardware settings section contains two fields; the `input_files` field where you specify path(s) to input fastq.gz file(s). When you have more than one input, separate paths by comma. In the `threads` field you specify maximum naumber of processors used by the rules within workflow. 

Section from default config is shown below.
```
{
    #exec and input paths and hardware settings
    'input_files': "", #(REQUIRED)absolute path(s) must be provided by user in config file, if > 1, comma separated
    'threads': 4,
```

Genome file and genomic annotations contains five fields. The first one specify organism. Right now you can choose human or mouse (`"hs"` or `"mm"`). If you want to run your analysis with data from other organism(s) open an issue and|or write an e-mail to marcin.sajek@gmail.com and we will prepare the data and|or modify scripts.
`genome_fasta` and `gtf` fields contain paths to genome sequence and gtf files. When empty (`""`) both genome and its annotation will be downloaded from gencode. Gencode version of genome and gtf is specified in the `genome_version` field. The default version for human genome is 50 (GRCh38), and for mouse M39 (GRCm39; `39` is accepted as well). Mouse releases M2-M25 use GRCm38.

**NOTE:** human GENCODE releases must be >= 20 (GRCh38)

`annot_rank` field contains path to annotation ranking file. If empty, default annot rank file will be used. This file contain categories from `gene_type` field of gtf file, and if the peak is mapping to region with multiple annotations, lowest rank is chosen. The most abundant RNA types have highest ranks.

Section from default config is shown below.
```  #genome file and genomic annotations
    'organism' : "hs", #(OPTIONAL) allowed values are "hs" for human and "mm" for mouse
    'genome_fasta' : "", #(OPTIONAL) you can specify your own genome file, if not specified GRCh38/GRCm39 primary assembly from GENCODE (human v50 / mouse M39 by default) will be automatically downloaded
    'gtf' : "", #(OPTIONAL) you can specify your own gtf file (compatible with genome), if not specified basic annotation for GRCh38/GRCm39 primary assembly from GENCODE (human v50 / mouse M39 by default) will be automatically downloaded
    'genome_version' : "", #(OPTIONAL) you can specify your own genome/gtf version; default: GRCh38/GRCm39 primary assembly from GENCODE v50/M39
    'annot_rank' : "", #(OPTIONAL) you can specify your own annotation rank file, suggesed when using your own genome; default: CLIPs4U/annotation/{organism}/annot_ranks.txt
```

Adapter trimming and reads collapsing section contain adapter trimming parameters. Please familiarize yourself with [cutadapt](https://cutadapt.readthedocs.io/en/stable/guide.html) before filling this section. For some analyses it may be better to split adapter trimming into two rounds. If you want to do it in one step fill `cutadapt_params1` field and leave `cutadapt_params2` field with empty quotes ```cutadapt_params2 : ""```, which is a default setting. If yor sequencing was performed on NextSeq or NovaSeq machine consider setting `nextseq` to `True`, to remove a ‘dark cycle’ encoded as string of Gs. If you have UMIs in your read set the length of UMI in `umi` field. If your UMIs are in the 5' end of the read use positive integer, if at the 3' end, negative integer.

Section from default config is shown below.
```
    #adapter trimming and reads collapsing
    'three_prime_adapter' : "", #(REQUIRED!!!) put your 3'adapter sequence
    'five_prime_adapter' : "", #(REQUIRED!!!) your 5'adapter sequence
    'nextseq' : False, #(OPTIONAL) put True or 1 if your sequencing run was on NextSeq machine
    'cutadapt_params1' : "-b CGTACGCGGGTTTAAACGA -b CTCATCTTGGTCGTACGCGGAATAGTTTAAACTGT -n 3 -j 0 -m 15 -M 50 --max-n 1", #(OPTIONAL) - additional cutadapt parameters
    'cutadapt_params2' : "", #(OPTIONAL) leave empty to ommit this step, if you want to perform second trimming put all cutadapt parameters for 2nd trimming here (including adapters)
    'umi' : "", #(OPTIONAL) leave empty if you don't have UMIs, for 5' UMIs positive integer equal UMI length, if 3'UMIs - negative integer equal UMI length
```

**TIP:** ```-j 0 ``` in cutadapt determined automatically numbers of available threads.

**TIP:** Reads that are to long can cause further issues with PARalyzer (e.g. reported [here](https://github.com/ohlerlab/PARpipe/issues/6)). Consider setting a max read length parameter, e.g. `-M 50`.

Removing repetitive elements section is skipped with default settings. User can perform removing repetitive element before genome alignent by setting `rem_rep` to `True`. CLIPs4U is using [STAR](https://raw.githubusercontent.com/alexdobin/STAR/master/doc/STARmanual.pdf) for this task. If `rep_idx` is empty, the filter library and its STAR index are built automatically in `resources_dir` for the selected organism / GENCODE release from: Dfam curated repeat-family consensus sequences (incl. RNA-derived families such as LSU/SSU rRNA, 5S, 7SL, 7SK, U1/U2/U6 and tRNA families; `dfam_source`), the 45S pre-rRNA (RefSeq NR_046235.3 / NR_046233.2; `rrna45s_source`) and the `rRNA` / `rRNA_pseudogene` transcripts of the GTF (`rep_library_gene_types`). A summary is written to `rep_library/rep_library_summary.tsv`. Default STAR parameters are used if `star_rem_reps_params` is empty.

Section from default config is shown below.
```
    #removing repetitive elements
    'rem_rep' : "",  #(OPTIONAL) leave empty to omit this step, put True or 1 if you want to remove repetitive elements
    'rep_idx' : "", #(OPTIONAL) default: built automatically in resources_dir
    'dfam_source' : "", #(OPTIONAL) "" = Dfam curated families of the organism, "none", or a FASTA path/URL
    'rrna45s_source' : "", #(OPTIONAL) "" = RefSeq 45S pre-rRNA of the organism, "none", or a FASTA path/URL
    'rep_library_gene_types' : "rRNA,rRNA_pseudogene", #(OPTIONAL) GTF gene types added to the library
    'rep_library_exclude_contig_rnas' : "", #(OPTIONAL) "" = same as extended_reference: keep tRNA/rRNA/5S/7SL/7SK/Y/U1-U7 out of the filter so their reads reach the contigs
    'star_rem_reps_params' : "--runMode alignReads --genomeLoad NoSharedMemory --alignEndsType EndToEnd --outSAMunmapped Within --outFilterMultimapNmax 30 --outFilterMultimapScoreRange 1 --outSAMtype BAM Unsorted --outFilterType BySJout --outBAMcompression 10 --outReadsUnmapped Fastx --outFilterScoreMin 10 --outSAMattrRGline ID:foo --outSAMattributes All --outSAMmode Full", #(OPTIONAL)
```

**Extended reference (mature small RNAs).** Default since Phase 4.5 for the built-in genomes (`extended_reference: ""`; off with a custom `genome_fasta` or user-supplied `*_index_dir`, whose indexes would lack the contigs). With the extended reference reads are mapped to the genome plus extra sequences ("contigs", names starting with `ext_`) for RNAs whose mature form is not in the genome: mature nuclear tRNAs (GtRNAdb high-confidence set, introns removed, 3' CCA added, extra G at -1 of tRNA-His, identical sequences merged), mitochondrial tRNAs (+CCA), the 45S pre-rRNA (RefSeq; `rrna45s_source`) and abundant ncRNAs with many genomic copies (5S, U1-U12 snRNAs, 7SL, Y RNAs, 7SK, vault RNAs, RPPH1, RMRP). `extra_contigs` selects the classes, `extra_contigs_fasta` adds your own sequences. `genomic_copy_masking` decides what happens to the genomic copies of these RNAs: `none` (unchanged), `partial` (mature body set to N; tRNA leader, trailer and intron stay mappable, e.g. for pre-tRNA reads) or `full` (tRNA body, intron and `genomic_copy_flank` nt on each side set to N). The combined FASTA, 2bit and aligner indexes are built once per contig set and masking mode in `resources_dir/<genome>/ext_<set>_<mode>/`; `extra_contigs_<set>/contigs.tsv` lists every contig with the genes it represents.

```
    #extended reference
    'extended_reference' : "", #(OPTIONAL) map to genome + mature small-RNA contigs; "" = on for built-in genomes, off with genome_fasta / user indexes
    'extra_contigs' : "all", #(OPTIONAL) subset of trna,mt_trna,rrna45s,ncrna
    'genomic_copy_masking' : "none", #(OPTIONAL) none / partial / full
    'genomic_copy_flank' : 50, #(OPTIONAL) nt masked around tRNA genes in full mode
    'extra_contigs_fasta' : "", #(OPTIONAL) additional sequences
```

**Masking false-positive conversions.** A T>C mismatch is not always a crosslink: the cells may carry a T/C SNP, or a modified U in a tRNA/rRNA can make the reverse transcriptase misread it. With `mask_conversions: True` such positions are collected in a mask and the conversions at them are reverted in the alignments before PARalyzer (PARalyzer reads conversions from the MD tag, so masking the genome sequence would have no effect). Sources: `snp_source` (default: dbSNP common variants for human GRCh38, NCBI b151; `none`; or a VCF), `snp_vcf` (VCF of the studied cells), `mask_bed` (any positions, e.g. T>C sites of a no-4SU control library) and `modification_source` (default: modified nucleotides from MODOMICS mapped onto the tRNA / 45S contigs and the genomic tRNA genes; needs `extended_reference`). For T>C only variants REF T/ALT C (+ strand) and REF A/ALT G (- strand), and only modified uridines, are used. A per-sample summary is written to `qc/conversion_mask/<sample>.tsv`.

```
    #conversion mask
    'mask_conversions' : False, #(OPTIONAL)
    'snp_source' : "", #(OPTIONAL) "" = dbSNP common (human), "none", or VCF path/URL
    'snp_vcf' : "", #(OPTIONAL) VCF(s) of the studied samples
    'mask_bed' : "", #(OPTIONAL) BED file(s) of positions to mask
    'modification_source' : "", #(OPTIONAL) "" = MODOMICS (with extended_reference), "none"
```

**tRNA / rRNA reads** are kept by default and summarised in their own report section (reads, clusters and conversions per tRNA isotype/anticodon and rRNA region; coverage along the 45S and mature tRNAs). Set `discard_small_rna: True` to drop sense alignments on tRNA / rRNA genes (and contigs) before PARalyzer. Motif enrichment uses clusters outside tRNAs / rRNAs unless `motif_exclude_small_rna: False`, capped at the `motif_max_clusters` clusters with most reads (default: 1000 for meme, all for streme / dreme; 0 = all).

**Genome alignment.** `aligner` selects [bowtie](https://bowtie-bio.sourceforge.net/index.shtml) (default; `bowtie`, `b`), [bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/) (`bowtie2`, `bt2`) or [STAR](https://raw.githubusercontent.com/alexdobin/STAR/master/doc/STARmanual.pdf) (`star`, `s`). Indexes are built automatically in `resources_dir` unless `*_index_dir` points to an existing one.

Common settings, translated for each aligner (empty = the aligner's own parameters, the behaviour before these keys existed):

| key | bowtie | bowtie2 | STAR |
|---|---|---|---|
| `max_mismatches` | `-v` (default 1) | selection step (default 1) | `--outFilterMismatchNmax` (+ `NoverReadLmax 1`) |
| `max_multimappers` | `-m` (default 10) | selection step (default 10) | `--outFilterMultimapNmax` (default 1); one random alignment per read |
| `allow_indels` | not possible | default no | default: `star_map_params` |
| `soft_clipping` | – | `reject` / `hard_clip` | `reject` / `hard_clip` |

bowtie2 reports up to `2 x max_multimappers + 1` alignments per read (`-k`) with a constant score threshold (`max_mismatches` x 6, no gaps unless `allow_indels`); `workflow/scripts/select_alignments.py` then keeps the best stratum (fewest mismatches), discards reads with more than `max_multimappers` best hits and keeps one of them, chosen reproducibly at random - the equivalent of bowtie `-v 1 -m 10 --best --strata`. Its counts (`logs/align_select/<sample>.tsv`) are used in the report. `bowtie2_map_params` holds only the seed settings; `-k` and the scoring options are set by the workflow.

**Default alignment strategy (Phase 4.5).** Unless set otherwise, bowtie runs conversion-aware (`-v 3 -k 101 --best`; up to 1 other mismatch + 2 conversions), reads whose best alignment has more mismatches than the length budget allows are dropped (`15:0,20:2,26:3`: no mismatch below 20 nt, 2 up to 25 nt, 3 from 26 nt), and with the extended reference multimappers tied between a contig and its genomic copies go to the contig (`contig_mismatch_slack: 1` additionally lets a contig hit with one more mismatch win: fewer misplaced snRNA / Y RNA reads in simulations, but it took small sites from 24 protein-coding genes on ZFP36, so it is opt-in). Simulated small-RNA and mRNA reads and ZFP36 / La-SSB data are in `docs/dev_changes.md` (Phase 4). The pre-4.5 behaviour (bowtie `-v 1 -m 10` on the genome) is `extended_reference: False`, `conversion_aware: False`. Set `five_prime_adapter` with conversion-aware alignment: 5' adapter remnants align to genomic look-alikes and give false T>C. STAR supports neither conversion-aware alignment nor contig preference (one hit per read) and is not recommended for small-RNA / PAR-CLIP reads.

**Multimapper assignment.** With `extended_reference: True` and `genomic_copy_masking: none`, reads of tRNAs, 5S, snRNAs etc. match both the contig and every genomic copy and are suppressed as multimappers or placed on a random copy. `multimapper_assignment: prefer_contigs` assigns them to the contig when a contig is among the best alignments; the genomic copies then do not count as multimappers. Reads that match only a genomic locus (pre-tRNAs with leader / trailer) stay there - unlike copy masking, which removes them. Requires a selecting aligner (bowtie switches to `-k 101 --best` + selection step; not STAR).

**Soft clipping.** PARalyzer 1.5 mis-counts conversions in soft-clipped reads, so soft-clipped alignments never reach it: with `soft_clipping: reject` (default) they are discarded, with `hard_clip` the clipped bases are removed (MD/NM stay valid). Local alignment (bowtie2 `--local`, STAR without `--alignEndsType EndToEnd`) is refused unless `soft_clipping: hard_clip` is set. End-to-end alignment is strongly recommended: local alignment clips mismatching read ends, and T>C conversions near the ends are lost with them (synthetic test data: 67 % fewer conversion events, 32 % fewer aligned reads with bowtie2 `--local`).

Section from default config is shown below.
```
    #genome alignment
    'aligner' : "",  #(OPTIONAL) "bowtie" (default), "bowtie2" or "star"
    'max_mismatches' : "", #(OPTIONAL)
    'max_multimappers' : "", #(OPTIONAL)
    'allow_indels' : "", #(OPTIONAL)
    'soft_clipping' : "reject", #(OPTIONAL) "reject" or "hard_clip"
    'conversion_aware' : "", #(OPTIONAL) "" = True for bowtie, False for bowtie2 / STAR
    'max_conversions' : "", #(OPTIONAL) "" = bowtie: 3 - max_mismatches
    'mismatch_length_budget' : "", #(OPTIONAL) "" = 15:0,20:2,26:3 with conversion-aware alignment; "off"
    'multimapper_assignment' : "", #(OPTIONAL) "random" or "prefer_contigs"; "" = prefer_contigs with extended_reference (not STAR)
    'contig_mismatch_slack' : "", #(OPTIONAL) with prefer_contigs: extra mismatches allowed for a contig hit to win; "" = 0 (opt-in)
    'bowtie_index_dir' : "", #(OPTIONAL) default - will be created automatically in your working dir if aligner will be set to bowtie
    'bowtie_index_params' : "", #(OPTIONAL)
    'bowtie_map_params' : "-v 1 -m 10 --best --strata -S", #(OPTIONAL)
    'bowtie2_index_dir' : "", #(OPTIONAL)
    'bowtie2_index_params' : "", #(OPTIONAL)
    'bowtie2_map_params' : "--end-to-end -N 0 -L 10 -i S,1,0.5 -D 20 -R 3", #(OPTIONAL) seed settings only
    'star_index_dir' : "", #(OPTIONAL) default - will be created automatically in your working dir if aligner will be set to STAR
    'star_index_params' : "--runMode genomeGenerate --sjdbOverhang 100", #(OPTIONAL)
    'star_map_params' : "--runMode alignReads --genomeLoad NoSharedMemory --alignEndsType EndToEnd --outSAMunmapped Within --outFilterMultimapNmax 1 --outFilterMultimapScoreRange 1 --outSAMattributes All --outSAMtype BAM Unsorted --outFilterType BySJout --outFilterMismatchNoverReadLmax 0.05 --outSAMattrRGline ID:foo --outStd Log --outBAMcompression 10 --outSAMmode Full", #(OPTIONAL)
```

The PARalyzer parameters section is directly used to create .ini file for PARalyzer run and setup memory limit for PARalyzer (`paralyzer_memory` field). To properly fill all fields please read PARalyzer [manual](https://ohlerlab.mdc-berlin.de/files/duke/PARalyzer/README.txt). Field `ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL` is required only if `signal_extension : ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL`. In other cases it will be skipped. If your library does not contain UMIs you may consider switching `use_pcr_duplicates` to `True`. Then PARalyzer will take into account all reads without PCR duplicates discrimination.

Section from default config is shown below.
```
    #PARalyzer params
    'paralyzer_memory' : "4G", #(OPTIONAL)
    'BANDWIDTH' : 3, #(OPTIONAL)
    'CONVERSION' : "T>C", #(OPTIONAL), possible choices "T>C", "G>A"
    'MINIMUM_READ_COUNT_PER_GROUP' : 5, #(OPTIONAL),
    'MINIMUM_READ_COUNT_PER_CLUSTER' : 2, #(OPTIONAL)
    'MINIMUM_READ_COUNT_FOR_KDE' : 3, #(OPTIONAL)
    'MINIMUM_CLUSTER_SIZE' : 11, #(OPTIONAL)
    'MINIMUM_CONVERSION_LOCATIONS_FOR_CLUSTER' : 2, #(OPTIONAL)
    'MINIMUM_CONVERSION_COUNT_FOR_CLUSTER' : 2, #(OPTIONAL)
    'MINIMUM_READ_COUNT_FOR_CLUSTER_INCLUSION' : 1, #(OPTIONAL)
    'MINIMUM_READ_LENGTH' : 15, #(OPTIONAL)
    'MAXIMUM_NUMBER_OF_NON_CONVERSION_MISMATCHES' : 1, #(OPTIONAL)
    'signal_extension' : "EXTEND_BY_READ", ##(OPTIONAL) one of 'EXTEND_BY_READ', 'HAFNER_APPROACH', 'ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL'
    'ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL' : 2, #only valid when signal_extension : 'ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL'
    'use_pcr_duplicates' : False, #(OPTIONAL) change to True to force PARalyzer to treat pcr duplicates as individual reads (will increase number of clusters, but also false positives)
```
**Peak caller (Phase 5).** `peak_caller` selects how clusters are called from the aligned reads:
`paralyzer` (default), `pcliptools` or `both`. `pcliptools` is a Python port of the PCLIPtools method
(Polash & Hafner, NAR 2026; `pcliptools-cluster` v0.7.3, gives identical statistics): regions covered by at
least `pcliptools_min_depth` reads are cut into `pcliptools_min_width`–`pcliptools_max_width` nt read groups,
and each group's T>C count is tested (one-sided Poisson) against the sample's non-T>C mismatch rate;
groups with Benjamini-Hochberg FDR <= `pcliptools_fdr` are clusters. Mismatches are counted only in reads
with MAPQ >= `pcliptools_min_mapq` (the selection step gives unique reads MAPQ 255 and multimappers 3 / 1 / 0
as STAR does, so by default only unique reads count, including reads assigned to a single contig).
With `pcliptools` its clusters go through the usual downstream steps (`pcliptools/<sample>.clusters`,
PARalyzer-compatible); with `both` the downstream steps use PARalyzer and the PCLIPtools clusters are
annotated separately (`annot/<sample>_pcliptools_clusters_annotated.tsv`) and merged with PARalyzer's
into `annot/<sample>_consensus_clusters.tsv` (clusters overlapping on the same strand; column `called_by`:
`both` / `paralyzer` / `pcliptools`, statistics of both callers) and
`genome_viewer_files/<sample>_consensus_both.bed`. The report then has a "PARalyzer vs PCLIPtools" section.
```
    'peak_caller' : "paralyzer", #(OPTIONAL) "paralyzer", "pcliptools" or "both"
    'pcliptools_min_depth' : 3, #(OPTIONAL)
    'pcliptools_min_width' : 11, #(OPTIONAL)
    'pcliptools_max_width' : 50, #(OPTIONAL)
    'pcliptools_min_mapq' : 55, #(OPTIONAL)
    'pcliptools_min_baseq' : 20, #(OPTIONAL)
    'pcliptools_fdr' : 0.05, #(OPTIONAL)
```

The last section contains motif enrichment parameters. Motif enrichmantis performed by one of the tools from [MEME](https://meme-suite.org/meme/). Default value for `motif_enrichment_method` is [streme](https://meme-suite.org/meme/doc/streme-tutorial.html) (seconds instead of hours; on ZFP36 it ranks UAUUUAU first, MEME third), user can also choose [meme](https://meme-suite.org/meme/tools/meme) or [dreme](https://meme-suite.org/meme/doc/dreme-tutorial.html). `motif_enrichment_params` is method-specific; left empty it defaults to `--rna --minw 4 --maxw 12` (streme), `-dna -mod anr -evt 0.05 -minw 3` (meme) or `-dna -norc` (dreme).

**NOTE:** For motif enrichment analysis keep alphabet as `-dna`. Do not switch it to `-rna`. Final motifs will be changed to RNA alphabet automatically in the next steps.

Section from default config is shown below.
```
    #motif enrichment params
    'motif_enrichment_method' : "streme", #(OPTIONAL), possible choices "streme", "meme", "dreme"
    'motif_enrichment_params' : "", #(OPTIONAL); method-specific, empty = defaults per method
}
```
