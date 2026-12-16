# CLIPs4U development roadmap

Status as of 2026-12-14. Work happens on the local `dev` branch (not pushed yet).
Each phase ends with tests (`pytest`, `pytest -m integration`) and an entry in
[dev_changes.md](dev_changes.md).

Legend: ☐ to do · ◐ in progress · ☑ done

---

## Phase 0 – Refactoring, bug fixes, tests ☑
Done; see [dev_changes.md](dev_changes.md). Validated on synthetic data and on the ZFP36 PAR-CLIP
(SRR1046759): 2,997 clusters vs 2,922 with the old pipeline, 81 % overlap, ARE motif recovered.

## Phase 1 – Reference update, annotation sources, test data ☑
1. ☑ Default GENCODE release → **human v50 / mouse M39** (latest; include the v47 annotation update).
   * check every `gene_type` of the new GTFs against `annotation/{hs,mm}/annot_categories.txt`
     (unranked types are silently reported as unannotated) and add a check that warns about them;
   * check that the bundled repeat / tRNA RDS files still match chromosome names;
   * update tests and docs.
2. ☑ Test data that users can actually get: download ZFP36 SRR1046759 from ENA (MD5-checked) instead of
   the git-lfs file (LFS is disabled on GitHub), and fix the adapter in `test_data/ZFP36.yaml`
   (the public reads carry `TCGTATGCCGTCTTCTGCTTG`).
3. ☑ tRNA (GtRNAdb) and repeat (UCSC rmsk) annotation built from scratch for the selected assembly,
   bundled RDS files removed (user request).
4. ☑ Re-run ZFP36 on v50 with the new annotation and compare with the v45 run; `test_out/` refreshed
   (unannotated clusters 471 → 199; 103 rRNA-derived clusters on rDNA scaffolds now recognised).

## Phase 2 – Mature small-RNA reference and false-conversion masking ☑
Design decisions (agreed):
* tRNA/rRNA-derived reads are **kept and analysed by default**; discarding them is an opt-in config switch.
  Report them in their own section (tRNAs aggregated by isotype/anticodon, rRNA by 18S/5.8S/28S/ETS/ITS);
  motif analysis on non-tRNA/rRNA clusters by default.
* Extra contigs: **all** of mature nuclear tRNAs (GtRNAdb high confidence, introns removed, +CCA,
  G-1 on tRNA-His), mature mt-tRNAs (+CCA), one 45S rDNA unit (human U13369/KY962518, mouse BK000964 –
  to confirm), canonical 5S, snRNAs, 7SL, Y RNAs, 7SK, vault RNAs, RPPH1/RMRP.
* SNP masking: **dbSNP common T/C variants and a user-supplied VCF**.
* Hard-masking genomic copies vs. aligner tuning: **to be decided by the experiment in Phase 4**.

Tasks (workplan agreed 2026-12-10):
* 2.1 ☑ Rebuild the repeat filter index (`rep_idx`) from primary sources (Dfam, RefSeq 45S, GTF rRNA genes);
  bundled tarballs removed (see dev_changes.md, Phase 2.1).
* 2.2 ☑ PARalyzer behaviour probes (`tests/test_paralyzer_behaviour.py`): conversions come from the MD tag,
  N in the 2bit is ignored, contig-end clusters need no padding, soft clips are mis-counted.
* 2.3 ☑ Extended reference per `<genome_id>` + contig set + masking mode: mature nuclear tRNAs (GtRNAdb
  high confidence, introns removed, +CCA, His G-1, identical sequences merged), mt-tRNAs (+CCA), 45S
  (NR_046235.3 / NR_046233.2), canonical 5S/snRNA/7SL/Y/7SK/vault/RPPH1/RMRP; no N padding.
  Genomic copies: `none` / `full` (gene ± flank → N) / `partial` (mature body → N; leader, trailer, intron kept).
  Combined FASTA, `.fai`, 2bit, bowtie/STAR indexes, contig manifest. Config: `extended_reference`,
  `extra_contigs`, `genomic_copy_masking`.
* 2.4 ☑ GTF extension for the contigs (`tRNA_mature`, `Mt_tRNA_mature`, `rRNA_45S` with
  5'ETS/18S/ITS1/5.8S/ITS2/28S/3'ETS), ranks, isotype/anticodon labels.
* 2.5 ☑ Mask of false-conversion sites (MODOMICS for tRNA, RMBase v3 for rRNA, dbSNP common T/C SNVs
  MAF ≥ 1 %, user VCF, optional control library). Because PARalyzer reads conversions from MD, masking is
  done (a) by reverting masked conversions in the SAM before PARalyzer and/or (b) in `add_conv_stats.py`.
* 2.6 ☑ `discard_small_rna` (default false); tRNA/rRNA report section; motifs on non-tRNA/rRNA clusters.
* 2.7 ☑ Repeat filter vs. contigs: contigs keep reads by default; warn when `rem_rep` would remove them.
* 2.8 ☑ Validation: ZFP36 regression (mRNA result unchanged) and La/SSB (SRR5312298) with every masking
  mode – copy masking loses pre-tRNA reads (73 % of tRNA-gene reads extend into the trailer) and mis-assigns
  5S reads to pseudogenes; conversion mask touches 1.4 % of alignments (see dev_changes.md).

Defaults chosen: `extended_reference` off until Phase 4; dbSNP MAF ≥ 1 %; MODOMICS positions transferred
to unannotated tRNAs by homology and flagged as inferred; one transcribed 45S unit (not the full rDNA repeat).

## Phase 3 – Aligner options ☑
1. ☑ bowtie2 as a third aligner: `--end-to-end` first. `--local` only with soft clips converted to hard
   clips (+ MD recomputed) before PARalyzer – Phase 2.2 showed soft clips are mis-counted.
2. ☑ Aligner settings exposed consistently (mismatches, multimappers) for bowtie / bowtie2 / STAR.
3. ☑ Conversion-aware alignment, three approaches compared against bowtie `-v 1`:
   a. bowtie post-filter: `-v 2/3 -a`, keep hits whose extra mismatches are T>C (read orientation),
      ≤1 other mismatch; multimapper counting moved after the filter (no new aligner).
   b. SLAM-seq-style asymmetric scoring (NextGenMap / Slamdunk): T>C cheap, all other mismatches full
      penalty; 4-letter alphabet keeps uniqueness. Must run end-to-end or hard-clip + recompute MD.
   c. HISAT-3N 3-letter alignment (reference point; `--no-softclip`; check MD vs original reference).
   Evaluation: simulated reads with known origin + ZFP36 + La/SSB – rescued multi-conversion reads,
   reads lost to multimapping, copy/pseudogene assignment, cluster changes. Ideas to reuse: Slamdunk
   multimapper rescue within one locus/identical copies, GRAND-SLAM-like conversion-rate mixture model.
   Result (dev_changes 3.3): all opt-in; (a) + length budget and a bowtie / HISAT-3N hybrid go to Phase 4;
   set `five_prime_adapter` with conversion-aware alignment (adapter look-alikes give false T>C).

## Phase 4 – Reference/aligner experiment ☑
1. ☑ `multimapper_assignment: prefer_contigs` - reads tied between a contig and its genomic copies go to
   the contig (alternative to copy masking that keeps pre-tRNA reads; bowtie `-k 101 --best` + selection).
2. ☑ Small-RNA read simulator with ground truth (`benchmark/smallrna/`): mature tRNA (incl. CCA),
   pre-tRNA leader / trailer, 45S mature / spacer, other contig RNAs, mRNA background; 0-2 T>C,
   0-1 other mismatch, 0-1 modification-like mismatch at known RT-signature sites.
3. ☑ Grid on simulated reads (bowtie part): {genome, + contigs none / partial / full, none + prefer_contigs} ×
   {bowtie -v1, -v2, conversion-aware + budget}. Result: prefer_contigs ≥ masking for contig RNAs and
   keeps pre-tRNAs (54 % vs 0 %); conversion-aware + budget best for all classes. bowtie2 / HISAT-3N / STAR
   (4.3b): bowtie2 = bowtie, HISAT-3N most precise but lower recall, STAR weakest (no contig preference).
   `contig_mismatch_slack` (contig wins at +1 mismatch) helps ncRNAs in simulation, opt-in after ZFP36.
4. ☑ Real data: La/SSB (contigs 19.2 M tRNA reads, 93 % of pre-tRNA reads kept, 5S off pseudogenes,
   24k clusters with conversion-aware + budget) and ZFP36 as mRNA control (2,579 pc genes vs 1,457, ARE
   stronger; extended reference neutral for mRNA).
5. ☑ Default strategy (dev_changes 4.5): extended reference (no masking) + prefer_contigs + conversion-aware
   bowtie + length budget; alternatives documented (masking, HISAT-3N, bowtie2, STAR, slack).

Grid: {genome only, + contigs no mask, + contigs full mask, + contigs partial mask,
+ contigs no mask with contig-preferring multimapper assignment} ×
{bowtie -v1/-v2, bowtie2 end-to-end/local, STAR mismatch settings}.
* Simulated reads with ground truth: mature tRNAs (CCA, spliced, His G-1), pre-tRNAs (leader, trailer
  incl. oligo-U, intron), rRNA (mature and spacers), snRNA/7SL/Y RNA from functional copies vs
  pseudogenes, each ± T>C and ± modification-like mismatches; mRNA background.
* Real data: **La/SSB PAR-CLIP, Gogakos et al. 2017 (GSE95683; SRR5312298 RNase T1, SRR5312299 RNase A)**
  with hydro-tRNAseq (SRR5312294–97) as tRNA expression reference; ZFP36 (SRR1046759) as mRNA control.
* Metrics per read class: mapped fraction, correct assignment (mature vs pre-tRNA, isodecoder,
  functional copy vs pseudogene), T>C recall, false conversions, effect on clusters; depth down-sampling.
* Outcome: default strategy + documented alternatives.

## Phase 5 – PCLIPtools integration ☑
Polash & Hafner, NAR 2026 (gkag062), upstream v0.7.3 (github.com/paulahsan/pcliptools @ c0dd53a, CC0).
`peak_caller: paralyzer | pcliptools | both`. Decisions (2026-12-14): Python reimplementation of the
cluster caller instead of wrapping the Bash/R scripts (upstream annotation needs Ensembl `gene_biotype`,
the reverse-strand `tr` complements chromosome names (`ext_tRNA…`, `chrUn_GL…`), and "confident" clusters
drop everything without a gene); STAR-style MAPQ from NH so PCLIPtools keeps its unique-reads semantics;
`both` = union with a caller flag.
1. ☑ Caller `clips4u/pcliptools.py`: mpileup-equivalent T>C / non-T>C counts (MAPQ ≥ 55, BQ ≥ 20,
   primary, per strand), read groups = depth ≥ 3 regions cut into 11–50 nt windows, Poisson test against
   the non-T>C error rate (/11), BH FDR ≤ 0.05. Test: identical statistics to the upstream script on a
   synthetic BAM.
2. ☑ Selection step sets MAPQ from NH (255 / 3 / 1 / 0 as STAR).
3. ☑ Workflow: `peak_caller`, PARalyzer-compatible groups / clusters + utilized BAM, downstream
   (conversion stats, annotation, motifs, bigWigs, small-RNA summary, report) on the selected caller.
4. ☑ `both`: second annotation chain for PCLIPtools, consensus table (paralyzer / pcliptools / both,
   statistics side by side), high-confidence BED, report section.
5. ☑ ZFP36 and La/SSB: PARalyzer vs PCLIPtools vs consensus. Default stays `paralyzer`: on ZFP36
   PCLIPtools adds ~50 % clusters with equal ARE enrichment; on La it loses multi-copy tRNA reads
   (unique-reads requirement) and splits small RNAs into 50 nt windows. `both` recommended for mRNA
   binders; revisit in Phase 6 (dev_changes 5.5).

## Phase 6 – Benchmark ◐
Decisions (2026-12-14): contenders CLIPs4U (`paralyzer` / `pcliptools` / `both`), upstream PCLIPtools
(STAR + scripts), PARpipe / old `main` baseline, wavClusteR, CLIPper (omniCLIP dropped: very long runs, poor
ncRNA peak annotation). Disk budget for benchmark data and runs: 200 GB (monitored). RBP selection guided
by the binding classes of Mukherjee et al. NAR 2019 plus newer replicated datasets; runs of one GEO sample are
pooled as one replicate; short-read (32 nt) parameters tuned rather than defaults only; validation by matched
knockdown / knockout RNA-seq (arrays only as fallback). Outcome includes preset configs per RBP type
(e.g. mRNA 3'UTR binder, intronic, small-RNA binder, AGO/miRNA).
Paired-end datasets are included using only the sense (RNA-sequence) read. Deep libraries run both in
full and subsampled (~50 M reads).
Core set (2026-12-14): PUM2, QKI, IGF2BP1 (+6SG, G>A), AGO2 (+miR-7 / miR-124) (Hafner 2010, GSE21578);
DND1 / NANOS3 + background CLIPs (GSE308000); ELAVL1 THP-1 (GSE157052); ZMAT3 (GSE150715, KD GSE150717);
HDLBP (GSE148259, KO GSE148258); DDX3X (GSE125114); AGO2 fPAR-CLIP (GSE163925); NOP58 / FBL and EIF3B
(Mukherjee 2019); FUBP1 (GSE294793, PE); MATR3, DHX36, HNRNPK (PCLIPtools);
ZFP36, La/SSB. PUM knockdown RNA-seq: GSE95412 (HEK293), GSE159510 (HCT116). Optional: SCAF4/8, PKM2,
YB-1, CPEB4, IGF2BP2/3, AGO1/3/4, TNRC6.
Manifests: `benchmark/datasets/` (verified accessions, NOTES.md). Data handling (2026-12-14): RNA-seq streamed
(download -> salmon -> delete FASTQ); PAR-CLIP processed dataset by dataset, raw FASTQ and intermediate BAMs
deleted after all callers ran (final CLIPs4U BAM and tables kept). Dropped: ZC3H18 (IP RNA sequenced as
RNA-seq, no crosslink-site read ends), EIF3A/D/G bands (one anti-eIF3b IP; EIF3B kept), ZMAT3 KD Nutlin arm
(DMSO only), ELAVL1 THP-1 RNA-seq (not a KO; KO = SLAM-seq). Tools: envs `clips4u-bench` (SRA, salmon, STAR,
upstream PCLIPtools, wavClusteR) and `clips4u-clipper` (`benchmark/envs/`).
Driver (2026-12-15): `benchmark/run_benchmark.py` (S3 SRA + sracha download, adapter / UMI detection, one
CLIPs4U run with peak_caller both, upstream PCLIPtools, wavClusteR, CLIPper; time / RSS / disk per step;
per-dataset library settings in `benchmark/datasets/dataset_settings.tsv`). CLIPper (~2 h per sample
genome-wide) runs on genes with >= 10 reads and full depth only (PUM2: drops 5,147 of 45,675 low-coverage
peaks, 11 %; decision kept). Hafner 2010 sets run with the 5' adapter set (PUM2 without it kept for item 8).
EIF3B on hold (Cate-lab adapter layout unresolved).
Datasets: PCLIPtools paper (MATR3 SRR28479449–51, DHX36 SRR6191036, HNRNPK SRR23199821), ZFP36, La/SSB,
Hafner 2010 GSE21578 (PUM2, QKI, IGF2BP1–3, AGO1–4, TNRC6A–C; 32 nt GAII; matched HEK293 GPL570
knockdowns for QKI, IGF2BP1 and the top-25 miRNAs).
0. ☐ Setup: dataset manifest, benchmark driver with runtime / memory / disk logging, MEME input cap.
1. ☐ Simulation with planted T>C sites (mRNA, intron, small RNA; multimappers, depth, conversion rate):
   site / nucleotide precision and recall.
2. ☐ Motif recovery (known motifs vs shifted background; de novo on top N clusters).
3. ☐ ENCODE eCLIP / RBNS concordance (gene and motif level).
4. ◐ Knockdown / RNA-seq validation (matched datasets; `benchmark/knockdown_validation.py`, two-sided,
   expression-matched background, sites per gene, equal-size top-K). Done: PUM2 (GSE95412 HEK293, GSE159510
   HCT116). Running: IGF2BP1 KO HEK293T (GSE311641, cytoplasmic + total, IGF2BP2/3 KO as specificity control;
   DESeq2 ~ batch + group) and siRNA HepG2 (GSE161086). Later if needed: ENCODE IGF2BP1 shRNA / CRISPR
   (HepG2, K562); Hafner 2010 HEK293 knockdown arrays (QKI, IGF2BP1).
5. ☐ Replicate reproducibility (MATR3, Hafner replicates).
6. ☐ Depth robustness (10–75 % down-sampling).
7. ☐ Runtime / memory.
8. ☐ Short-read parameter tuning (Hafner 2010, 32 nt: mismatch budget, minimum length, multimappers).
9. ☐ AGO / miRNA settings (miRNA-locus clusters reported separately, seed-match scoring with HEK293 miRNA
   expression) and preset configs per RBP type (`config/presets/`).
10. ☐ Write-up; final default peak caller.
11. ◐ Bootstrap 95% CIs for caller differences (`benchmark/bootstrap.py`, 2026-12-16): paired gene bootstrap
   (knockdown / TE), per-call bootstrap (motif, m6A); pairwise differences with bootstrap p. Final scorecard
   across all tests with multiple-testing correction; top-K enrichments flagged when the background rests on
   few hits.
12. ◐ m6A co-localisation (IGF2BP1; GLORI HEK293T GSE210563, `benchmark/m6a_validation.py`): done for the
   Hafner sets (HEK293 RBPs without m6A biology as positional controls; m6A per DRACH motif).
13. ◐ Translation efficiency (`benchmark/rnaseq/te_chain.sh`: Ribo-seq + RNA-seq CDS counts, DESeq2 deltaTE):
   DHX36 KO (GSE105175, also has ChrRNA-seq and cPDS RNA-seq) and DDX3 siRNA (GSE125114); validation of the
   calls once queue 2 has run them (5'UTR / CDS / 3'UTR).
14. ☐ True-positive / true-negative RNA classes: NOP58 / FBL (C/D box SNORD = TP, H/ACA SNORA = TN; reverse
   with the dyskerin PAR-CLIP of GSE43666; C/D box positions), La/SSB (Pol III transcripts with 3' oligo(U):
   pre-tRNA trailers, 5S, 7SK, U6, Y RNAs, 7SL, vault, RMRP, RPPH1 = TP; Pol II snRNAs U1/2/4/5/11/12 and
   snoRNAs = TN; 3'-end position; genomic pre-tRNA vs mature tRNA contigs). Expression-matched (GSE43666
   small RNA-seq).
15. ☐ Further RBP-specific tests (proposed 2026-12-16): DHX36 rG4 enrichment (rG4-seq / pqsfinder);
   ZFP36 induction arrays (GSE53183, HEK293, 5 replicates; ARE targets down); QKI bipartite QRE (ACUAA +
   UAA half-site 1-20 nt) and circRNA-flanking introns; conservation (phyloP) and replicate IDR for all.
16. ☐ Splicing (wait until items 4 and 13 are done; decided 2026-12-16): ENCODE shRNA knockdown RNA-seq
   (released) - QKI (ENCSR330YOU HepG2, ENCSR256PLH K562) and FUBP1 (ENCSR736TAW HepG2 = CLIP cell line,
   ENCSR608IXR K562) first; then MATR3 (ENCSR492UFS, ENCSR792XFP) and HNRNPK (ENCSR853ZJS, ENCSR529JNJ);
   PUM2 (ENCSR210DML, ENCSR118XYK) as a non-splicing control. rMATS on ENCODE BAMs; exons with changed
   inclusion vs unchanged, call enrichment in flanking introns and positional splicing map; FUBP1 3' splice
   site profile. Cell-line mismatch (HepG2 / K562 vs HEK293) dilutes the signal but is common to all callers.
17. ☐ APA (wait, as item 16): ELAVL1 (core set PAR-CLIP THP-1 GSE157052; ENCODE CRISPR KO RNA-seq
   ENCSR659DRE HepG2, ENCSR356PRP K562; KO SLAM-seq of the THP-1 study) - poly(A) site usage of bound vs
   unbound 3'UTRs. Other RBPs of the list (QKI, MATR3, HNRNPK) at most as minor APA tests.

## Phase 7 – Publication readiness ☐
CI (GitHub Actions), per-rule conda environments / containers, replicate handling, faster motif analysis
(STREME default or sequence cap – MEME took 35 of 42 min on ZFP36), Snakemake Workflow Catalog layout,
Zenodo DOI, `CITATION.cff`, documentation site.
