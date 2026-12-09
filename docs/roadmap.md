# CLIPs4U development roadmap

Status as of 2026-12-09. Work happens on the local `dev` branch (not pushed yet).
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

## Phase 2 – Mature small-RNA reference and false-conversion masking ◐
Design decisions (agreed):
* tRNA/rRNA-derived reads are **kept and analysed by default**; discarding them is an opt-in config switch.
  Report them in their own section (tRNAs aggregated by isotype/anticodon, rRNA by 18S/5.8S/28S/ETS/ITS);
  motif analysis on non-tRNA/rRNA clusters by default.
* Extra contigs: **all** of mature nuclear tRNAs (GtRNAdb high confidence, introns removed, +CCA,
  G-1 on tRNA-His), mature mt-tRNAs (+CCA), one 45S rDNA unit (human U13369/KY962518, mouse BK000964 –
  to confirm), canonical 5S, snRNAs, 7SL, Y RNAs, 7SK, vault RNAs, RPPH1/RMRP.
* SNP masking: **dbSNP common T/C variants and a user-supplied VCF**.
* Hard-masking genomic copies vs. aligner tuning: **to be decided by the experiment in Phase 4**.

Tasks:
0. ☑ Rebuild the repeat filter index (`rep_idx`) from primary sources (Dfam, RefSeq 45S, GTF rRNA genes);
   bundled tarballs removed (see dev_changes.md, Phase 2.1).
1. ☐ Rule(s) that build the extended reference for the chosen release: genome + padded contigs →
   FASTA, `.fai`, **combined 2bit for PARalyzer**, aligner indexes; masking mode configurable
   (`none` / `full` / `partial`).
2. ☐ GTF extension for the contigs (gene types `tRNA_mature`, `Mt_tRNA_mature`, `rRNA_45S` with
   ETS/18S/ITS1/5.8S/ITS2/28S sub-features, …) and ranks in `annot_categories.txt`.
3. ☐ Mask BED of false-conversion sites: modified nucleotides (MODOMICS for tRNA, RMBase for rRNA),
   dbSNP / user VCF T/C sites, optional control-library T>C sites. Applied in `add_conv_stats.py`
   and via a PARalyzer-only 2bit with masked bases set to N (verify PARalyzer behaviour first).
4. ☐ Optional discarding of small-RNA reads; separate tRNA/rRNA report section.
5. ☐ Decide how the repeat filter (task 0) and the mature small-RNA contigs interact (contigs keep reads
   by default; filter remains opt-in).

## Phase 3 – Aligner options ☐
1. ☐ bowtie2 as a third aligner: `--end-to-end` first; test PARalyzer with soft-clipped CIGARs before
   allowing `--local` (could help with CCA ends / non-templated U tails).
2. ☐ Aligner settings exposed consistently (mismatches, multimappers) for bowtie / bowtie2 / STAR.
3. ☐ Conversion-aware option (allow extra T>C mismatches; evaluate HISAT-3N-like approach).

## Phase 4 – Reference/aligner experiment ☐
Grid: {genome only, + contigs no mask, + contigs full mask, + contigs partial mask} ×
{bowtie -v1/-v2, bowtie2 end-to-end/local, STAR mismatch settings}.
* Simulated reads with ground truth: mature tRNAs (CCA, spliced, His G-1), pre-tRNAs (leader, trailer
  incl. oligo-U, intron), rRNA (mature and spacers), snRNA/7SL/Y RNA from functional copies vs
  pseudogenes, each ± T>C and ± modification-like mismatches; mRNA background.
* Real data: **La/SSB PAR-CLIP, Gogakos et al. 2017 (GSE95683; SRR5312298 RNase T1, SRR5312299 RNase A)**
  with hydro-tRNAseq (SRR5312294–97) as tRNA expression reference; ZFP36 (SRR1046759) as mRNA control.
* Metrics per read class: mapped fraction, correct assignment (mature vs pre-tRNA, isodecoder,
  functional copy vs pseudogene), T>C recall, false conversions, effect on clusters; depth down-sampling.
* Outcome: default strategy + documented alternatives.

## Phase 5 – PCLIPtools integration ☐
Polash & Hafner, NAR 2026 (gkag062). `peak_caller: paralyzer | pcliptools | both`, consensus output,
report comparison.

## Phase 6 – Benchmark ☐
Datasets of PCLIPtools (MATR3 SRR28479449–51, DHX36 SRR6191036, HNRNPK SRR23199821), ZFP36, La/SSB,
classic Hafner 2010 set (PUM2, QKI, IGF2BP1–3, AGO). Metrics: simulated precision/recall, motif recovery,
eCLIP / RBNS concordance, knockdown/RNA-seq functional validation, replicate reproducibility, depth
robustness, runtime/memory.

## Phase 7 – Publication readiness ☐
CI (GitHub Actions), per-rule conda environments / containers, replicate handling, faster motif analysis
(STREME default or sequence cap – MEME took 35 of 42 min on ZFP36), Snakemake Workflow Catalog layout,
Zenodo DOI, `CITATION.cff`, documentation site.
