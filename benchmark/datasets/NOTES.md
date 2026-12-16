## Selection (2026-12-14)
Used: everything in the manifests except ZC3H18 (GSE271488; IP RNA sequenced as stranded RNA-seq, read ends
are not crosslink sites), EIF3A / EIF3D / EIF3G (same anti-eIF3b IP, other gel bands; EIF3B kept), the
ZMAT3 KD Nutlin samples (GSE150717, DMSO arm only) and the ELAVL1 THP-1 RNA-seq (GSE157052, parental cells,
not a KO; the ELAVL1 KO is the SLAM-seq set). Disk: RNA-seq streamed (download -> salmon -> delete),
PAR-CLIP raw FASTQ deleted per dataset after all callers ran; budget 200 GB for /DATA/CLIPs4U_runs.

# Benchmark dataset manifest: notes

Built 2026-12-14 from metadata only (no FASTQ/SRA downloaded). The sources were GEO text records (series and every GSM in full view), NCBI SRA runinfo for each SRX, and ENA `filereport` for each SRA study (fastq_bytes). Each run's ENA read_count and layout match NCBI. Each run's ENA sample_alias matches its GSM, except FUBP1, where the alias is empty in ENA.

Files:
- `parclip_manifest.tsv` has 97 runs in 28 dataset_ids: 84 IP runs and 13 background runs.
- `rnaseq_manifest.tsv` has 68 runs in 8 dataset_ids.
- Extra column `sra_size_mb` holds the NCBI SRA object size, for reference. `read_len` is the per-mate SRA average, shown as `2xN` for paired-end runs.

## Disk estimate (sum of ENA fastq_bytes, gzipped FASTQ)

| set | runs | GB |
|---|---|---|
| PAR-CLIP (all rows) | 97 | **154.2** |
| ... of which background CLIPs (DND1/NANOS3 mock + ZC3H18 Clover) | 13 | 26.0 |
| ... of which AGO2 254-nm fCLIP (not PAR-CLIP) | 3 | 5.8 |
| RNA-seq / SLAM-seq / PAC-seq | 68 | **255.1** |
| **Total** | 165 | **409.3** |

The total is twice the roadmap's 200 GB budget. The biggest RNA-seq items are:
- ZMAT3 GSE150717: 109.1 GB (2x151 PE). DMSO-only is 55.8 GB.
- ELAVL1 SLAM-seq: 48.4 GB.
- PUM HCT116 PAC-seq: 28.1 GB.

The biggest PAR-CLIP items are:
- EIF3 a/b/d/g: 36.5 GB.
- DND1/NANOS3: 38.1 GB.
- ZC3H18: 19.6 GB.

Streaming with dump + gzip, then deleting the raw files after trimming, would keep peak usage well under the total.

Sense-read convention: on single-end small-RNA ligation libraries (Hafner/Tuschl type: the 3' adapter is ligated to the RNA 3' end), R1 is the RNA-sense read. Each paired-end case is decided individually below.

## PAR-CLIP datasets

**Hafner 2010, GSE21578** (Cell, PMID 20371350)
- GSE21578 is a SuperSeries. The sequencing data are in GSE21918; arrays are in GSE21574, GSE21575 and GSE21577. GA-I instrument, SE ~32 nt, HEK293 FLAG/HA lines, 4SU at 365 nm.
- Runs per sample: PUM2 GSM545210 has 2 runs (SRR048967-68); QKI GSM545211 has 4 (SRR048969-72); IGF2BP1 GSM545206 has 6 (SRR048950-55); IGF2BP1_6SG GSM545207 has 1 (SRR048956, **G>A**); AGO2 GSM545213 has 2 (SRR048974-75); miR-7 GSM545217 is SRR048981; miR-124 GSM545216 is SRR048980.
- The runs inside one GSM are **separate size-fraction libraries** from one IP (for example Pum2_High 24-100 nt and Pum2_Low 19-24 nt). They are not biological replicates, so they share one replicate label.
- Mukherjee 2019 Table S1 treats each run as a replicate. Its QC flags: AGO2 SRR048974/75 FAIL; QKI SRR048971/72 FAIL; IGF2BP1 SRR048953/54 fail PARpipe.
- 3' adapter: GEO only says "Solexa adapter set". I entered TCGTATGCCGTCTTCTGCTTG, the Hafner 2008 Solexa small-RNA adapter, as an **inference**. Confirm it from the reads (ZFP36 from the same lab and era uses it).

**DND1 / NANOS3 / tandem, GSE308000** (Suzawa et al. 2026 Mol Cell, PMID 42833214, Hafner lab)
- 21 GSMs, all SE50, Flp-In T-REx 293, 4SU 16 h. Sequencers are mixed: NovaSeq 6000, NextSeq 2000 and NextSeq 550.
  - DND1: 3 anti-FLAG PAR-CLIP plus 3 anti-FLAG background.
  - NANOS3: 3 anti-V5 plus 3 anti-V5 background.
  - Tandem V5-then-FLAG: **5** PAR-CLIP plus **4** background.
- The backgrounds are the same IPs done in cells without the gene-of-interest cassette (library names `Mock_*`).
- The authors used cutadapt to remove "adapters and UMIs" and called peaks with PCLIPtools. The library follows the Anastasakis 2021 fPAR-CLIP workflow. The exact adapter, UMI and barcode layout is **not in GEO**, so detect it from the reads; RA3 TGGAATTCTCGGGTGCCAAGG is expected.

**ELAVL1 in THP-1, GSE157052** (Rothamel & Ascano; **Ascano lab, Vanderbilt**, not Hafner; no PubMed ID linked in GEO)
- 4 PAR-CLIP runs: naive rep1/2 (SRR12539866-67) and cGAMP-stimulated rep1/2 (SRR12539868-69). SE 75/76, NextSeq 500, FLAG IP.
- Library: TruSeq Small RNA kit, so the adapter is RA3. GSM descriptions say "untrimmed".

**ZMAT3, GSE150715** (Muys et al. 2021 Genes Dev, PMID 33334821; Lal lab with Hafner)
- 8 runs SRR11804001-08: DMSO rep1-4 and Nutlin-3a rep1-4. HCT116, SE50, HiSeq 3000.
- UV is **312 nm**.
- Fluorescent 3' adapter, as given in GEO: rApp-**NN TGACTG** TGGAATTCTCGGGTGCCAAGG. That is a 2-nt UMI plus a barcode before RA3.

**HDLBP, GSE148259** (Zinnall et al. 2022 Nat Commun, PMID 35585045; Landthaler lab)
- Only 2 GSMs: HDLBP_2 (SRR11505161) and HDLBP_3 (SRR11505162). SE50, HiSeq 2500.
- Adapters per GEO: 3' adapter 4N-RA3 (NNNN + RA3) and 5' adapter OR5-4N. Remove the adapter, collapse reads, then **trim 4 nt from both ends**.
- GEO's cell field says HEK293T; the treatment protocol says Flp-In T-REx HEK293.

**DDX3X wt and K230E, GSE125114** (Calviello et al. 2021 NAR, PMID 33905506; Floor/Landthaler)
- K230E: GSM3563715/16, SRR8445004/05, SE50, HiSeq 2500.
- wt: GSM4769585/86, SRR12595119/20, SE75, NextSeq 500. These were added in 2020 under a separate SRX batch.
- GEO adapter: TGGAATTCTCGGGTGCCA. Protocol per Maatz 2017; check for 4N UMIs.

**AGO2 fPAR-CLIP, GSE163925** (Anastasakis et al. 2021 **NAR**, PMID 33503264; Hafner lab)
- 10 AGO2 GSMs:
  - 3 × **fCLIP at 254 nm**: crosslinked at 254 nm, so not PAR-CLIP and no T>C expected; listed only as a protocol control.
  - 3 × fPAR-CLIP.
  - 4 × classic radiolabel PAR-CLIP, with and without urea PAGE (repA/B).
- Adapter: NNTGACTG + RA3.
- SRA reads were demultiplexed **without removing adapters or UMIs**.
- The two "deep" RNase T1 libraries (NovaSeq) hold most of the reads. The RNase I libraries are small, 3-6 M reads.

**NOP58 / FBL, GSE43666** (Kishore et al. 2013 Genome Biol, PMID 23706177; **Zavolan lab**)
- Runs as listed in Mukherjee 2019 Table S1: NOP58 SRR651722/23 (rep A/B) and FBL SRR651725 (RNase T1).
- The other FBL run, SRR651726, is an **MNase digest**; Table S1 marks it PARpipe fail.
- SE36-38, HiSeq 2000, endogenous-antibody IPs. The 3' adapter is given in GEO as RA3.

**EIF3A/B/D/G, GSE65004** (Lee et al. 2015 Nature, PMID 25849773; **Cate lab**)
- 12 runs SRR1761288-99, 3 per subunit, SE50, HiSeq 2000, HEK293T.
- **All 12 are anti-eIF3b IPs.** The a/b/d/g labels name the crosslinked subunit band cut from the gel.
- Table S1 QC fails: SRR1761292, plus SRR1761296 and SRR1761297. Table S1 **labels SRR1761296 and SRR1761297 as EIF3B**, but GEO says SRR1761296 is eIF3d rep3 and SRR1761297 is eIF3g rep1. The manifest follows GEO.
- Adapter not stated; detect it from the reads.

**ZC3H18, GSE271488** (Tanu et al. 2026 Cell Rep, PMID 42340846; **Burns lab, DFCI**)
- Included: full-length ZC3H18-V5 rep1-3 (SRR29706876/75/74) and Clover-V5 controls rep1-3 (SRR29706879/78/77). A375, 4SU at 316 nm, anti-V5 IP.
- Not included: truncated and ZnF-mutant truncated, 6 more runs (about 19 GB).
- **Not a classic PAR-CLIP library.** The IP RNA was ribo-depleted (NEB E7405) and made into a dUTP-stranded RNA-seq library (NEB E7760S), sequenced 2x150 on HiSeq 4000. Read ends are fragmentation ends, and the authors analysed it with SQuIRE, not a peak caller.
- **Sense read = R2**, with R1 antisense, from the dUTP chemistry. Confirm with a strandedness check.
- GEO gives the 4SU concentration as "100mM", which is surely 100 µM.

**FUBP1, GSE294793** (Gao et al. 2025 Sci Adv, PMID 41105785; **Chuan He lab**)
- PAR-CLIP rep1/2: SRR33158756/55. PE, NovaSeq 6000, HepG2, 200 µM 4SU at 365 nm, NEBNext Small RNA kit (E7330).
- **SRA reads are already adapter-trimmed** (mean 38 nt per mate). Adapters from GEO's cutadapt call: R1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC; R2 GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT.
- **Sense read = R1.** The 3' SR adapter is ligated to the RNA 3' end, and the authors selected "Read 1" for wavClusteR. R2 is the redundant reverse complement.
- The other 12 GSMs are 254-nm CLIP-seq and inputs (SE) and are excluded.

**PCLIPtools paper sets**
- The paper's PubMed record is 41332791, which is a **bioRxiv 2025** preprint. It is linked from GSE262647 and GSE223603.
- MATR3 is GSE262647 (Islam et al. 2024, Hafner lab), HEK293, SE50, NextSeq 2000. The run numbers are in reverse order: SRR28479451 is rep1, SRR28479450 is rep2, SRR28479449 is rep3.
- DHX36 SRR6191036 is GSE105171 GSM2824213, "DHX36-iso2 overexpression 2". It is from Sauer et al. 2019 **Nat Commun** (Würzburg) on HiSeq 2500, with an **avg read length of only 25 nt**. The series also has iso2 rep1 and two iso1-E335A runs.
- HNRNPK SRR23199821 is GSE223603 GSM6965269, nuclear PAR-CLIP in parental **MDA-MB-231** cells (Fallatah et al. 2023 BMC Mol Cell Biol), SE50, HiSeq 3000. The series also has cytoplasmic and KRT19-KO PAR-CLIPs.
- All 5 runs are SE and 4SU PAR-CLIP. GEO does not give adapter sequences for them.

**ZFP36 and SSB (already processed)**
- ZFP36 is SRR1046759 (GSE53184, GSM1286117), GA-II, 36 nt. Its 3' adapter TCGTATGCCGTCTTCTGCTTG is confirmed by the cutadapt call in GEO.
- La/SSB SRR4301753 is **SRA-only**, with no GEO series: SRP090588 / PRJNA344790, Rockefeller. It is from Garzia et al. 2017 Methods "Optimization of PAR-CLIP...". 191.9 M reads, SE51, HiSeq 2500, 7.8 GB.

## RNA-seq for functional validation

- **PUM KD in HEK293, GSE95412** (Bohn et al. 2018 NAR, Goldstrohm lab)
  - 3 non-targeting and 3 PUM1+PUM2 siRNA runs, SRR5291511-16. PE 2x86, HiSeq 2000. TruSeq RNA, so **unstranded**.
  - GEO's characteristic field says "shRNA", but the protocol is siRNA SMARTpools.
- **PUM KD in HCT116, GSE159510** (Enwerem et al. 2021 RNA)
  - 12 runs: control, PUM1+2, PUM1 and PUM2, 3 each. CNOT1 and CNOT7/8 runs are excluded.
  - **This is PAC-seq, a 3'-end poly(A)-anchored library**, not full-length RNA-seq. SE150, NextSeq 500. R1 sense, with the poly(A) site at the read 3' end (authors use `genomecov -3`).
  - Cell line differs from the PUM2 PAR-CLIP (HEK293).
- **ZMAT3 KD, GSE150717** (HCT116)
  - 12 runs SRR11804015-26: siCTRL/siZMAT3 × DMSO/Nutlin, 3 each.
  - TruSeq Stranded mRNA, so dUTP with R2 sense. PE 2x151, HiSeq 4000. 109 GB.
- **HDLBP KO, GSE148258**
  - 6 RNA-seq runs SRR11505152-57: WT, KO guide 1 and KO guide 2, 2 replicates each.
  - TruSeq Stranded (dUTP), PE 2x150. Ribo-seq runs are excluded.
- **DDX3X siRNA, GSE125114**
  - 4 runs SRR8444996-99: ctrl and siDDX3, 2 replicates each.
  - TruSeq Stranded mRNA SE51, so R1 antisense. Adapter GATCGGAAGAGCACACGT. Ribo-seq runs are excluded.
- **ELAVL1 in THP-1, GSE157052**
  - The 6 RNA-seq runs (SRR12539860-65) are **parental THP-1, naive vs cGAMP-stimulated, not ELAVL1 KO**. They are ribo-minus, PE 2x75, NovaSeq. They serve as an expression baseline only.
  - The KO data is the **SLAM-seq** set: 20 runs, ELAVL1-KO vs parental, cGAMP 16 h, uridine chase 0/1/3/6/8 h × 2 replicates. Lexogen QuantSeq FWD 3'-end (R1 sense), NextSeq 550. It needs SLAM-DUNK-type analysis.
  - The 8 RIP-seq runs are excluded.
- **ELAVL1 KD, GSE28864** (Kishore et al. 2011 Nat Methods, Zavolan lab)
  - Only **one replicate** each: siGFP (SRR189796) and siHuR (SRR189797). HEK293, GAIIx, 36 nt.
  - Cell line differs from the THP-1 PAR-CLIP. The other 8 GSMs test 4SU and crosslinking effects and are excluded.

## Hafner 2010 knockdown arrays (GPL570; not added as runs)

- **GSE21574, QKI**: HEK293 FLAG/HA-QKI cells. Mock GSM538798/799, siRNA set A GSM538800/801, siRNA set B GSM538802/803.
- **GSE21575, IGF2BP1**: HEK293 FLAG/HA-IGF2BP1 cells. Mock GSM538804/805, siRNA GSM538806/807.
- **GSE21577, miRNA inhibition**: HEK293. Mock GSM538818/819, "top 25 miRNAs inhibited" GSM538820/821. This is relevant for AGO2.
- No PUM2 knockdown array exists. GSM538808-817 belong to an unrelated series (GSE21576, mouse Bcl9 tumours).

## Flags summary

- **Not 4SU/6SG PAR-CLIP**: the 3 AGO2 254-nm fCLIP runs in GSE163925 (kept, labelled), and the FUBP1 254-nm CLIP-seq runs in GSE294793 (excluded).
- **PAR-CLIP crosslinking but a non-standard library**: ZC3H18 GSE271488, which is a stranded RNA-seq library of the IP RNA.
- **Validation sets that are not plain RNA-seq**:
  - GSE159510 is PAC-seq (3' end).
  - The GSE157052 KO data are SLAM-seq / QuantSeq; its RNA-seq is not a perturbation.
  - GSE28864 has n=1.
- **Lab attributions**:
  - GSE157052: Ascano lab.
  - GSE43666 NOP58/FBL: Zavolan lab.
  - GSE65004: Cate lab.
  - GSE271488: Burns lab.
  - GSE294793: Chuan He lab.
  - GSE125114: Landthaler/Floor.
  - GSE148259: Landthaler lab.
- **Unavailable**: nothing. Every listed accession resolved, and all 165 runs have ENA FASTQ.

## Upstream PCLIPtools STAR BAMs (2026-12-15)
Kept by the benchmark cleanup from HAFNER2010_IGF2BP1 on (`<dataset>/full/pcliptools_upstream/<sample>/<sample>.bam`),
for alignment analyses in the paper (e.g. QKI: 1,739 of 5,318 upstream calls intergenic, 570 antisense to genes, with
twice as many non-T>C mismatches as T>C, low depth; suspected STAR placements of 32-nt reads with up to 4 mismatches).
**Deleted for HAFNER2010_PUM2 and HAFNER2010_QKI** (old cleanup). Recreate when needed (STAR `--runRNGseed 123`,
deterministic; check that `readgroup-stat.tsv` is identical to the kept one):
    python benchmark/run_benchmark.py fetch HAFNER2010_QKI
    mv <dataset>/full/pcliptools_upstream/<sample> <sample>.old
    python benchmark/run_benchmark.py run HAFNER2010_QKI --callers pcliptools
    python benchmark/run_benchmark.py clean HAFNER2010_QKI

### STAR audit, HAFNER2010_IGF2BP1 GSM545206 (`peak_callers/star_mismatch_audit.py`, 2026-12-15)
94,850 upstream calls (readgroup-stat FDR <= 0.05, the set the benchmark uses; upstream's own
`confident-filtered-clusters.bed` is empty on every dataset because its annotation merge fails on non-`chr` contigs,
which upstream therefore drops). 6,380 (6.7%) intergenic (QKI: 33%). All reads are 32 nt, median NM 1.

| category | calls | reads | %NM>=3 | %other>=2 | %NH>1 | T>C/read | other/read | CLIPs4U same / elsewhere / not used |
|---|---|---|---|---|---|---|---|---|
| genic (canonical) | 88,470 | 939,799 | 10.1 | 8.9 | 5.1 | 0.80 | 0.39 | 81.4 / 2.9 / 15.8 |
| small-RNA genomic copy | 169 | 19,680 | 19.1 | 38.5 | 81.4 | 0.22 | 1.41 | 9.9 / 50.2 / 39.9 |
| non-canonical gene (sense) | 3,280 | 22,644 | 10.9 | 9.2 | 4.9 | 0.87 | 0.38 | 81.0 / 3.1 / 15.9 |
| repeat (sense) | 495 | 2,785 | 25.4 | 23.6 | 10.2 | 0.90 | 0.76 | 58.8 / 13.9 / 27.3 |
| antisense to gene | 1,115 | 7,480 | 21.4 | 20.6 | 20.2 | 0.81 | 0.72 | 55.9 / 18.0 / 26.1 |
| repeat (antisense only) | 425 | 3,284 | 16.5 | 14.1 | 9.8 | 0.88 | 0.54 | 71.7 / 5.6 / 22.8 |
| unannotated | 896 | 6,944 | 17.3 | 16.4 | 15.0 | 0.81 | 0.59 | 64.8 / 13.2 / 21.9 |

Off-annotation calls carry about 2x the non-T>C mismatches and 2-4x the multimappers of genic calls, and CLIPs4U
places 56-65% of their reads at the same locus (genic 81%). Unlike QKI, T>C per read stays at the genic level, so
these are mostly crosslinked reads, partly misplaced. Small-RNA copies: STAR multimappers; CLIPs4U puts half of the
reads elsewhere (mature small-RNA contigs).

### m6A co-localisation (`benchmark/m6a_validation.py`, 2026-12-16)
GLORI HEK293T (Liu 2023 Nat Biotechnol, GSE210563; per-site tables in `_m6a/`, 1-based GRCh38, author-FDR-filtered;
WT/STM2457 tables differ in columns: read by header). 176,493 confident sites (both WT reps, not in IVT), 67,510 with
ratio >= 0.5, 168,402 METTL3-dependent (STM2457 ratio < half). Exonic calls, +-50 nt of the midpoint vs the
transcript-shift background; sequence-matched measure = m6A sites per DRACH motif (calls / background).

| dataset | m6A enrichment (range over callers) | m6A per DRACH |
|---|---|---|
| IGF2BP1 4SU | 1.25-1.38 | 1.15 (CLIPper) - 1.25 (wavClusteR); CLIPs4U 1.21-1.23 |
| IGF2BP1 6SG | 1.12-1.22 | 0.99-1.06 (DRACH-rich sequence, not methylation) |
| AGO2 miR-7 / miR-124 | 0.90-1.02 | 0.91-0.98 (neutral control) |
| PUM2 | 0.49-0.57 | 0.54-0.58 |
| QKI | 0.46-0.78 | 0.40-0.61 |
Profile (CLIPs4U PARalyzer, IGF2BP1 4SU): site density / background peaks at 1.5x 10-20 nt 5' of the call midpoint
and decays over ~150 nt; AGO2 flat. PUM2/QKI depletion persists per DRACH motif: possibly real, possibly GLORI
mappability in A/U-rich windows (A-to-G converted reads) - do not interpret as biology without checking coverage.
