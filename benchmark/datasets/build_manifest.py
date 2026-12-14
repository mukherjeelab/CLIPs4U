#!/usr/bin/env python3
"""Build parclip_manifest.tsv and rnaseq_manifest.tsv from GEO/SRA/ENA metadata."""
import csv, glob, os, re, sys

D = os.path.dirname(os.path.abspath(__file__))
OUT = '/DATA/CLIPs4U/benchmark/datasets'

# --- NCBI runinfo -------------------------------------------------------------
ri = {}
for f in glob.glob(f'{D}/ri/*.csv'):
    rows = list(csv.reader(open(f)))
    if not rows:
        continue
    hdr = rows[0] if rows[0][0] == 'Run' else None
    for r in rows:
        if not re.match(r'^[SDE]RR\d+', r[0]):
            continue
        if hdr is None:
            hdr = ['Run','ReleaseDate','LoadDate','spots','bases','spots_with_mates','avgLength','size_MB','AssemblyName','download_path','Experiment','LibraryName','LibraryStrategy','LibrarySelection','LibrarySource','LibraryLayout','InsertSize','InsertDev','Platform','Model','SRAStudy','BioProject','Study_Pubmed_id','ProjectID','Sample','BioSample','SampleType','TaxID','ScientificName','SampleName']
        ri[r[0]] = dict(zip(hdr, r))
# --- ENA filereports (fastq_bytes) --------------------------------------------
ena = {}
for f in glob.glob(f'{D}/ena/*.tsv'):
    lines = open(f).read().splitlines()
    if not lines or not lines[0].startswith('run_accession'):
        continue
    h = lines[0].split('\t')
    for l in lines[1:]:
        d = dict(zip(h, l.split('\t')))
        ena[d['run_accession']] = d
# --- GEO sample -> SRX, titles ------------------------------------------------
gsm = {}
for l in open(f'{D}/gsm_srx.tsv'):
    g, s, x, t = l.rstrip('\n').split('\t')
    gsm[s] = dict(gse=g, srx=x, title=t)
runs_by_srx = {}
for r, d in ri.items():
    runs_by_srx.setdefault(d['Experiment'], []).append(r)


def fq_bytes(run):
    e = ena.get(run)
    if e and e.get('fastq_bytes'):
        return str(sum(int(x) for x in e['fastq_bytes'].split(';') if x))
    return 'NA'


def run_fields(run):
    d = ri[run]
    lay = d['LibraryLayout']
    avg = int(float(d['avgLength'] or 0))
    rl = f'2x{avg // 2}' if lay == 'PAIRED' else str(avg)
    return dict(srr=run, layout=lay, read_len=rl, read_count=d['spots'],
                fastq_bytes=fq_bytes(run), sra_size_mb=d['size_MB'], instrument=d['Model'])


def runs_for_gsm(g):
    srx = gsm[g]['srx']
    return sorted(runs_by_srx.get(srx, []))

# ------------------------------------------------------------------------------
PC_COLS = ['dataset_id', 'rbp', 'source_paper', 'gse', 'gsm', 'sample_title', 'replicate', 'condition/role',
           'srr', 'layout', 'read_len', 'read_count', 'fastq_bytes', 'sra_size_mb', 'instrument', 'conversion',
           'adapter_3p', 'sense_read', 'cell_line', 'notes']
RS_COLS = ['dataset_id', 'rbp', 'source_paper', 'gse', 'gsm', 'sample_title', 'replicate', 'condition/role',
           'perturbation', 'matches_dataset', 'srr', 'layout', 'read_len', 'read_count', 'fastq_bytes',
           'sra_size_mb', 'instrument', 'library_protocol', 'sense_read', 'cell_line', 'notes']

SE_SENSE = 'R1 sense (small-RNA ligation library: 3\' adapter ligated to RNA 3\' end, read starts at RNA 5\' end)'
RA3 = 'TGGAATTCTCGGGTGCCAAGG'

pc_rows = []


def add_pc(dataset_id, rbp, paper, g, rep, role, conv, adapter, sense, cell, notes='', run=None, gse=None,
           title=None):
    runs = [run] if run else runs_for_gsm(g)
    if not runs:
        print('NO RUNS', g, file=sys.stderr)
    for r in runs:
        f = run_fields(r)
        pc_rows.append(dict(dataset_id=dataset_id, rbp=rbp, source_paper=paper,
                            gse=gse or gsm.get(g, {}).get('gse', 'NA'), gsm=g,
                            sample_title=title or gsm.get(g, {}).get('title', 'NA'), replicate=rep,
                            **{'condition/role': role}, conversion=conv, adapter_3p=adapter, sense_read=sense,
                            cell_line=cell, notes=notes, **f))

# Hafner 2010 (Cell 141:129) GSE21578 / sequencing subseries GSE21918
H10 = 'Hafner et al. 2010 Cell (PMID 20371350)'
H10_AD = 'TCGTATGCCGTCTTCTGCTTG (inferred: Solexa small-RNA adapter, Hafner 2008 protocol; GEO only says "Solexa adapter set")'
frac = 'Runs = separately sequenced size-fraction libraries of one IP (see GSM description), not biological replicates; Mukherjee 2019 Table S1 counts each run as a replicate.'
add_pc('HAFNER2010_PUM2', 'PUM2', H10, 'GSM545210', 'rep1', 'PAR-CLIP', 'T>C', H10_AD, SE_SENSE, 'HEK293',
       'Pum2_High (24-100 nt) + Pum2_Low (19-24 nt) libraries. ' + frac)
add_pc('HAFNER2010_QKI', 'QKI', H10, 'GSM545211', 'rep1', 'PAR-CLIP', 'T>C', H10_AD, SE_SENSE, 'HEK293',
       'QKI_1_1, QKI_1_2 (>50 nt), QKI_2 (24-50), QKI_3 (19-24); Table S1: SRR048971/72 fail PARCLIPsuite QC. ' + frac)
add_pc('HAFNER2010_IGF2BP1', 'IGF2BP1', H10, 'GSM545206', 'rep1', 'PAR-CLIP', 'T>C', H10_AD, SE_SENSE, 'HEK293',
       'IGF2BP1_1..5 size fractions (19-24, 24-40, 40-70, 70-150, >150 nt) + IGF2BP1_U_SMA_8 (15-50 nt). ' + frac)
add_pc('HAFNER2010_IGF2BP1_6SG', 'IGF2BP1', H10, 'GSM545207', 'rep1', '6SG PAR-CLIP', 'G>A', H10_AD, SE_SENSE,
       'HEK293', '6-thioguanosine labelling, 365 nm; G>A conversion. Not in Mukherjee 2019 Table S1.')
add_pc('HAFNER2010_AGO2', 'AGO2', H10, 'GSM545213', 'rep1', 'PAR-CLIP', 'T>C', H10_AD, SE_SENSE, 'HEK293',
       'Ago2_1, Ago2_2 libraries (19-24 nt, ~40 kDa fragment); Table S1: both runs fail PARCLIPsuite QC.')
add_pc('HAFNER2010_AGO2_miR7', 'AGO2', H10, 'GSM545217', 'rep1', 'PAR-CLIP (miR-7 transfected)', 'T>C', H10_AD,
       SE_SENSE, 'HEK293', 'AGO2 PAR-CLIP after miR-7 transfection; 19-24 nt fraction.')
add_pc('HAFNER2010_AGO2_miR124', 'AGO2', H10, 'GSM545216', 'rep1', 'PAR-CLIP (miR-124 transfected)', 'T>C',
       H10_AD, SE_SENSE, 'HEK293', 'AGO2 PAR-CLIP after miR-124 transfection; 19-24 nt fraction.')

# DND1 / NANOS3 GSE308000
DN = 'Suzawa et al. 2026 Mol Cell (PMID 42833214; Hafner lab, NIAMS)'
DN_AD = RA3 + ' (expected; fPAR-CLIP small-RNA workflow of Anastasakis 2021 with UMIs: GEO says "Cutadapt was used to remove adapters and UMIs"; exact adapter/UMI layout not in GEO)'
DN_cell = 'Flp-In T-REx 293'
dn = {
    'GSM9235397': ('DND1', 'background_CLIP (anti-FLAG IP, no-GOI cells)', 'rep1', 'DND1_NANOS3_GSE308000_DND1'),
    'GSM9235398': ('DND1', 'background_CLIP (anti-FLAG IP, no-GOI cells)', 'rep2', 'DND1_NANOS3_GSE308000_DND1'),
    'GSM9235399': ('DND1', 'background_CLIP (anti-FLAG IP, no-GOI cells)', 'rep3', 'DND1_NANOS3_GSE308000_DND1'),
    'GSM9235400': ('NANOS3', 'background_CLIP (anti-V5 IP, no-GOI cells)', 'rep1', 'DND1_NANOS3_GSE308000_NANOS3'),
    'GSM9235401': ('NANOS3', 'background_CLIP (anti-V5 IP, no-GOI cells)', 'rep2', 'DND1_NANOS3_GSE308000_NANOS3'),
    'GSM9235402': ('NANOS3', 'background_CLIP (anti-V5 IP, no-GOI cells)', 'rep3', 'DND1_NANOS3_GSE308000_NANOS3'),
    'GSM9235403': ('DND1-NANOS3', 'background_CLIP (tandem V5->FLAG IP, no-GOI cells)', 'rep1', 'DND1_NANOS3_GSE308000_TANDEM'),
    'GSM9235404': ('DND1-NANOS3', 'background_CLIP (tandem V5->FLAG IP, no-GOI cells)', 'rep2', 'DND1_NANOS3_GSE308000_TANDEM'),
    'GSM9235405': ('DND1-NANOS3', 'background_CLIP (tandem V5->FLAG IP, no-GOI cells)', 'rep3', 'DND1_NANOS3_GSE308000_TANDEM'),
    'GSM9235406': ('DND1-NANOS3', 'background_CLIP (tandem V5->FLAG IP, no-GOI cells)', 'rep4', 'DND1_NANOS3_GSE308000_TANDEM'),
    'GSM9235407': ('DND1', 'PAR-CLIP (anti-FLAG, FLAG/HA-DND1)', 'rep1', 'DND1_NANOS3_GSE308000_DND1'),
    'GSM9235408': ('DND1', 'PAR-CLIP (anti-FLAG, FLAG/HA-DND1)', 'rep2', 'DND1_NANOS3_GSE308000_DND1'),
    'GSM9235409': ('DND1', 'PAR-CLIP (anti-FLAG, FLAG/HA-DND1)', 'rep3', 'DND1_NANOS3_GSE308000_DND1'),
    'GSM9235410': ('NANOS3', 'PAR-CLIP (anti-V5, NANOS3-V5/HA)', 'rep1', 'DND1_NANOS3_GSE308000_NANOS3'),
    'GSM9235411': ('NANOS3', 'PAR-CLIP (anti-V5, NANOS3-V5/HA)', 'rep2', 'DND1_NANOS3_GSE308000_NANOS3'),
    'GSM9235412': ('NANOS3', 'PAR-CLIP (anti-V5, NANOS3-V5/HA)', 'rep3', 'DND1_NANOS3_GSE308000_NANOS3'),
    'GSM9235413': ('DND1-NANOS3', 'PAR-CLIP (tandem anti-V5->FLAG, complex)', 'rep1', 'DND1_NANOS3_GSE308000_TANDEM'),
    'GSM9235414': ('DND1-NANOS3', 'PAR-CLIP (tandem anti-V5->FLAG, complex)', 'rep2', 'DND1_NANOS3_GSE308000_TANDEM'),
    'GSM9235415': ('DND1-NANOS3', 'PAR-CLIP (tandem anti-V5->FLAG, complex)', 'rep3', 'DND1_NANOS3_GSE308000_TANDEM'),
    'GSM9235416': ('DND1-NANOS3', 'PAR-CLIP (tandem anti-V5->FLAG, complex)', 'rep4', 'DND1_NANOS3_GSE308000_TANDEM'),
    'GSM9235417': ('DND1-NANOS3', 'PAR-CLIP (tandem anti-V5->FLAG, complex)', 'rep5', 'DND1_NANOS3_GSE308000_TANDEM'),
}
for g, (rbp, role, rep, ds) in dn.items():
    add_pc(ds, rbp, DN, g, rep, role, 'T>C', DN_AD, SE_SENSE, DN_cell,
           '4SU 100 uM 16 h, dox 48 h. Mixed sequencers (NovaSeq 6000 / NextSeq 2000 / NextSeq 550) per replicate.')

# ELAVL1 THP-1 GSE157052
EL = 'Rothamel & Ascano (GEO GSE157052; Ascano lab, Vanderbilt) ELAVL1 ISG 3\'UTR'
for g, rep, cond in [('GSM4751712', 'rep1', 'PAR-CLIP naive'), ('GSM4751713', 'rep2', 'PAR-CLIP naive'),
                     ('GSM4751714', 'rep1', 'PAR-CLIP stimulated (cGAMP 16 h)'),
                     ('GSM4751715', 'rep2', 'PAR-CLIP stimulated (cGAMP 16 h)')]:
    add_pc('ELAVL1_THP1_GSE157052', 'ELAVL1', EL, g, rep, cond, 'T>C',
           RA3 + ' (TruSeq Small RNA kit RA3; GEO names kit, not sequence)', SE_SENSE, 'THP-1',
           'FLAG IP (anti-FLAG M2). GSM descriptions say "untrimmed" -> adapters present in SRA reads.')

# ZMAT3 GSE150715
ZM = 'Muys et al. 2021 Genes Dev (PMID 33334821; Lal lab NCI, PAR-CLIP with Hafner lab)'
for i, g in enumerate(['GSM4557213', 'GSM4557214', 'GSM4557215', 'GSM4557216']):
    add_pc('ZMAT3_GSE150715', 'ZMAT3', ZM, g, f'rep{i+1}', 'PAR-CLIP DMSO', 'T>C',
           'NNTGACTG' + RA3 + ' (GEO: fluorescent 3\' adapter 5\'-rAppNNTGACTGTGGAATTCTCGGGTGCCAAGG-F; 2-nt UMI + barcode TGACTG)',
           SE_SENSE, 'HCT116', '312 nm UV-B crosslink, 4SU 100 uM; FLAG IP. Fluorescent (non-radioactive) PAR-CLIP variant.')
for i, g in enumerate(['GSM4557217', 'GSM4557218', 'GSM4557219', 'GSM4557220']):
    add_pc('ZMAT3_GSE150715', 'ZMAT3', ZM, g, f'rep{i+1}', 'PAR-CLIP Nutlin-3a', 'T>C',
           'NNTGACTG' + RA3 + ' (GEO: fluorescent 3\' adapter 5\'-rAppNNTGACTGTGGAATTCTCGGGTGCCAAGG-F; 2-nt UMI + barcode TGACTG)',
           SE_SENSE, 'HCT116', '312 nm UV-B crosslink, 4SU 100 uM; FLAG IP. Fluorescent (non-radioactive) PAR-CLIP variant.')

# HDLBP GSE148259
HD = 'Zinnall et al. 2022 Nat Commun (PMID 35585045; Landthaler lab)'
for g, rep in [('GSM4458899', 'rep1 (HDLBP_2)'), ('GSM4458900', 'rep2 (HDLBP_3)')]:
    add_pc('HDLBP_GSE148259', 'HDLBP', HD, g, rep, 'PAR-CLIP', 'T>C',
           'NNNN' + RA3 + ' (4N-RA3; 5\' adapter OR5-4N adds 4 random nt at read 5\' end -> trim 4 nt from both ends after adapter removal)',
           SE_SENSE, 'HEK293 (Flp-In T-REx; GEO "HEK293T")', '4SU 100 uM 16 h, 365 nm; RNase T1. UMIs: 4N at both ends.')

# DDX3X GSE125114
DD = 'Calviello et al. 2021 NAR (PMID 33905506; Floor/Landthaler labs)'
for g, rep, cond in [('GSM3563715', 'rep1', 'PAR-CLIP DDX3X-K230E'), ('GSM3563716', 'rep2', 'PAR-CLIP DDX3X-K230E'),
                     ('GSM4769585', 'rep1', 'PAR-CLIP DDX3X-wt'), ('GSM4769586', 'rep2', 'PAR-CLIP DDX3X-wt')]:
    add_pc('DDX3X_GSE125114', 'DDX3X', DD, g, rep, cond, 'T>C',
           'TGGAATTCTCGGGTGCCA (GEO characteristic "adapter sequence"; RA3 prefix)', SE_SENSE, 'HEK293',
           'PAR-CLIP per Maatz et al. 2017 (Landthaler lab); K230E = SNV patient mutant. wt runs (2020, NextSeq 75 nt) added later than K230E (2019, HiSeq 2500 50 nt).')

# AGO2 fPAR-CLIP GSE163925
AG = 'Anastasakis et al. 2021 NAR (PMID 33503264; Hafner lab) fPAR-CLIP'
AG_AD = 'NNTGACTG' + RA3 + ' (GEO 3\'adapter NNTGACTGTGGAATTCTCGGGTGCCAAGG; 2-nt UMI + 6-nt barcode)'
ago = [('GSM4990735', 'fCLIP UV254 (NOT PAR-CLIP)', 'RNaseI 0.15 U/ul'),
       ('GSM4990736', 'fCLIP UV254 (NOT PAR-CLIP)', 'RNaseI 1.5 U/ul'),
       ('GSM4990737', 'fCLIP UV254 (NOT PAR-CLIP)', 'RNaseT1 1 U/ul, deep (NovaSeq)'),
       ('GSM4990738', 'fPAR-CLIP', 'RNaseI 0.15 U/ul'),
       ('GSM4990739', 'fPAR-CLIP', 'RNaseI 1.5 U/ul'),
       ('GSM4990740', 'fPAR-CLIP', 'RNaseT1 1 U/ul, deep (NovaSeq)'),
       ('GSM4990741', 'PAR-CLIP (radiolabel, no urea PAGE)', 'RNaseT1 1 U/ul repA'),
       ('GSM4990742', 'PAR-CLIP (radiolabel, no urea PAGE)', 'RNaseT1 1 U/ul repB'),
       ('GSM4990743', 'PAR-CLIP (radiolabel, +urea PAGE)', 'RNaseT1 1 U/ul repA'),
       ('GSM4990744', 'PAR-CLIP (radiolabel, +urea PAGE)', 'RNaseT1 1 U/ul repB')]
for g, role, det in ago:
    rep = 'repB' if det.endswith('repB') else 'repA' if det.endswith('repA') else 'rep1'
    conv = 'none expected (254 nm)' if 'UV254' in role else 'T>C'
    add_pc('AGO2_fPARCLIP_GSE163925', 'AGO2', AG, g, rep, role, conv, AG_AD, SE_SENSE, 'Flp-In T-REx 293 (FLAG/HA-AGO2)',
           f'{det}. Protocol variants differ by RNase/digest and UV; only fPAR-CLIP + radiolabel PAR-CLIP rows are 4SU/365 nm. '
           'Demultiplexed with cutadapt without removing adapters/UMIs (SRA reads still contain them).')

# Mukherjee 2019 compendium: Kishore 2013 (GSE43666), Lee 2015 (GSE65004)
KI = 'Kishore et al. 2013 Genome Biol (PMID 23706177; Zavolan lab) via Mukherjee 2019 NAR Table S1'
for g, rbp, rep, role, nt in [('GSM1067861', 'NOP58', 'repA', 'PAR-CLIP', 'Table S1: pass/pass'),
                              ('GSM1067862', 'NOP58', 'repB', 'PAR-CLIP', 'Table S1: pass/pass'),
                              ('GSM1067864', 'FBL', 'rep1', 'PAR-CLIP (RNase T1)', 'Table S1: pass/pass'),
                              ('GSM1067865', 'FBL', 'rep2 (MNase)', 'PAR-CLIP (MNase digestion)', 'Table S1: PARCLIPsuite pass, PARpipe fail; MNase digest (different fragment ends)')]:
    add_pc(f'{rbp}_GSE43666', rbp, KI, g, rep, role, 'T>C', RA3 + ' (GEO characteristic "3\' adaptor")', SE_SENSE,
           'HEK293', nt + '. Endogenous protein IP (NOP58 goat sc-23705; FBL mouse AFB01).')
LE = 'Lee et al. 2015 Nature (PMID 25849773; Cate lab) via Mukherjee 2019 NAR Table S1'
ts1 = {'SRR1761288': 'pass/pass', 'SRR1761289': 'pass/pass', 'SRR1761290': 'pass/pass',
       'SRR1761291': 'pass/pass', 'SRR1761292': 'fail', 'SRR1761293': 'pass/pass',
       'SRR1761294': 'pass/pass', 'SRR1761295': 'pass/pass', 'SRR1761296': 'fail (Table S1 labels it EIF3B rep3; GEO says eIF3d rep3)',
       'SRR1761297': 'fail (Table S1 labels it EIF3B rep1; GEO says eIF3g rep1)', 'SRR1761298': 'pass/pass', 'SRR1761299': 'pass/pass'}
for i, g in enumerate([f'GSM15856{n}' for n in range(64, 76)]):
    sub = 'abdg'[i // 3]
    rep = f'rep{i % 3 + 1}'
    r = runs_for_gsm(g)[0]
    add_pc(f'EIF3{sub.upper()}_GSE65004', f'EIF3{sub.upper()}', LE, g, rep, 'PAR-CLIP (eIF3b IP, subunit band)', 'T>C',
           'not stated in GEO ("standard small RNA library protocol"); detect from reads (RA3 ' + RA3 + ' or Solexa TCGTATGCCGTCTTCTGCTTG)',
           SE_SENSE, 'HEK293T',
           f'Table S1 QC: {ts1[r]}. ALL 12 libraries are anti-eIF3b IPs; a/b/d/g = crosslinked subunit band excised from gel.')

# ZC3H18 GSE271488 (full length + Clover control only)
ZC = 'Tanu et al. 2026 Cell Rep (PMID 42340846; Burns lab, DFCI)'
ZC_NOTE = ('4SU (GEO says "100mM", surely 100 uM) + 316 nm; anti-V5 IP. LIBRARY IS RIBO-DEPLETED STRANDED RNA-SEQ OF IP RNA '
           '(NEB E7405 + E7760S), not small-RNA adapter ligation -> read ends are fragmentation ends, not crosslink/RNase ends. '
           'Mates overlap rarely (2x150).')
ZC_SENSE = 'PE: R2 sense, R1 antisense (NEBNext Ultra II Directional E7760 = dUTP; R1 maps to antisense strand). Verify with strand check.'
for g, rep, role in [('GSM8377931', 'rep1', 'PAR-CLIP full-length ZC3H18-V5'), ('GSM8377932', 'rep2', 'PAR-CLIP full-length ZC3H18-V5'),
                     ('GSM8377933', 'rep3', 'PAR-CLIP full-length ZC3H18-V5'),
                     ('GSM8377928', 'rep1', 'background_CLIP (Clover-V5)'), ('GSM8377929', 'rep2', 'background_CLIP (Clover-V5)'),
                     ('GSM8377930', 'rep3', 'background_CLIP (Clover-V5)')]:
    add_pc('ZC3H18_GSE271488', 'ZC3H18', ZC, g, rep, role, 'T>C',
           'AGATCGGAAGAGCACACGTCTGAACTCCAGTCA (R1) / AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT (R2) (standard NEBNext/TruSeq; GEO: "trimmed using Cutadapt", sequence not given)',
           ZC_SENSE, 'A375', ZC_NOTE)

# FUBP1 GSE294793
FU = 'Gao et al. 2025 Sci Adv (PMID 41105785; Chuan He lab)'
for g, rep in [('GSM8919830', 'rep1'), ('GSM8919831', 'rep2')]:
    add_pc('FUBP1_GSE294793', 'FUBP1', FU, g, rep, 'PAR-CLIP', 'T>C',
           'R1: AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC; R2: GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT (GEO cutadapt params; NEBNext Small RNA E7330). SRA reads are ALREADY adapter-trimmed.',
           'PE: R1 sense (NEB small-RNA: 3\' SR adapter ligated to RNA 3\' end; authors used "Read 1" only for wavClusteR). R2 = reverse complement, redundant.',
           'HepG2', '200 uM 4SU 14 h, 365 nm; endogenous FUBP1 IP (ab192867). Other 12 GSMs in series are 254 nm CLIP-seq/input (SE) - excluded.')

# PCLIPtools paper datasets (Polash & Hafner NAR 2026)
PCL = 'used in Polash & Hafner NAR 2026 (PCLIPtools)'
for g, rep in [('GSM8172956', 'rep1'), ('GSM8172957', 'rep2'), ('GSM8172958', 'rep3')]:
    srx = {'GSM8172956': 'SRR28479451', 'GSM8172957': 'SRR28479450', 'GSM8172958': 'SRR28479449'}[g]
    add_pc('MATR3_GSE262647', 'MATR3', 'Islam et al. 2024 bioRxiv (PMID 38712171; Hafner lab); ' + PCL, g, rep,
           'PAR-CLIP', 'T>C', 'not stated in GEO (Benhalevy 2017 small-RNA protocol; expect RA3 ' + RA3 + ' with barcode/UMI preamble) - detect from reads',
           SE_SENSE, 'HEK293', 'Endogenous MATR3 IP.', run=srx, gse='GSE262647',
           title=f'MATR3_{rep}.fastq.gz')
add_pc('DHX36_GSE105171', 'DHX36', 'Sauer et al. 2019 Nat Commun (PMID 31160600; Würzburg, with Hafner); ' + PCL,
       'GSM2824213', 'rep2', 'PAR-CLIP (HA-FLAG-DHX36-iso2 overexpression)', 'T>C',
       'not stated in GEO ("preadenylated, barcoded 3\' adapter") - detect from reads', SE_SENSE, 'HEK293',
       'Only rep2 used by PCLIPtools; series also has iso2 rep1 (GSM2824212/SRX3301062) and iso1-E335A reps 1-2. 25-nt reads (short).',
       run='SRR6191036', gse='GSE105171', title='DHX36-iso2 overexpression 2')
add_pc('HNRNPK_GSE223603', 'HNRNPK', 'Fallatah et al. 2023 BMC Mol Cell Biol (PMID 37592256); ' + PCL,
       'GSM6965269', 'rep1', 'PAR-CLIP nuclear fraction, parental cells', 'T>C',
       'not stated in GEO - detect from reads', SE_SENSE, 'MDA-MB-231',
       'Nuclear PAR-CLIP in parental cells; series also has cytoplasmic and KRT19-KO PAR-CLIPs (GSM6965266-68). Endogenous HNRNPK IP (sc-32307).',
       run='SRR23199821', gse='GSE223603', title='HNRNPK_P_Nuc_PARCLIP')
add_pc('ZFP36_GSE53184', 'ZFP36', 'Mukherjee et al. 2014 RNA (GEO GSE53184; Tuschl/Ohler)', 'GSM1286117', 'rep1',
       'PAR-CLIP', 'T>C', 'TCGTATGCCGTCTTCTGCTTG (GEO cutadapt -a; also -g 5\' adapter and two -b linker seqs)', SE_SENSE,
       'HEK293', 'ALREADY PROCESSED in CLIPs4U test_data/ZFP36.yaml.')
add_pc('SSB_PRJNA344790', 'SSB', 'Garzia et al. 2017 Methods "Optimization of PAR-CLIP..." (Tuschl lab; SRA-only, no GEO)',
       'NA', 'rep1', 'PAR-CLIP', 'T>C', 'not in SRA metadata - detect from reads', SE_SENSE, 'HEK293 (assumed)',
       'ALREADY PROCESSED (La/SSB). SRA study SRP090588, BioProject PRJNA344790, SRX2196066; no GEO series.',
       run='SRR4301753', gse='NA (SRA-only)', title='SSB/La PAR-CLIP')

# ------------------------------------------------------------------------------
rs_rows = []


def add_rs(dataset_id, rbp, paper, g, rep, cond, pert, match, proto, sense, cell, notes=''):
    for r in runs_for_gsm(g):
        f = run_fields(r)
        rs_rows.append(dict(dataset_id=dataset_id, rbp=rbp, source_paper=paper, gse=gsm[g]['gse'], gsm=g,
                            sample_title=gsm[g]['title'], replicate=rep, **{'condition/role': cond},
                            perturbation=pert, matches_dataset=match, library_protocol=proto, sense_read=sense,
                            cell_line=cell, notes=notes, **f))

PB = 'Bohn et al. 2018 NAR (GEO GSE95412; Goldstrohm lab)'
for i, g in enumerate(['GSM2510239', 'GSM2510240', 'GSM2510241']):
    add_rs('PUM_KD_HEK293_GSE95412', 'PUM1/PUM2', PB, g, f'rep{i+1}', 'non-targeting siRNA', 'control',
           'HAFNER2010_PUM2', 'TruSeq RNA (polyA, UNSTRANDED)', 'unstranded', 'HEK293',
           'GEO characteristic says "shRNA" but treatment protocol = siRNA SMARTpool (PUM1+PUM2).')
for i, g in enumerate(['GSM2510242', 'GSM2510243', 'GSM2510244']):
    add_rs('PUM_KD_HEK293_GSE95412', 'PUM1/PUM2', PB, g, f'rep{i+1}', 'PUM1+PUM2 siRNA', 'KD',
           'HAFNER2010_PUM2', 'TruSeq RNA (polyA, UNSTRANDED)', 'unstranded', 'HEK293',
           'GEO characteristic says "shRNA" but treatment protocol = siRNA SMARTpool (PUM1+PUM2).')
PE2 = 'Enwerem et al. 2021 RNA (GEO GSE159510; Goldstrohm lab)'
pac = ('PAC-seq (3\'-end, poly(A)-anchored; Routh 2017) - NOT full-length RNA-seq; gene-level counts OK, 3\'UTR-isoform info only')
for gg, cond, pert in [(['GSM4831428', 'GSM4831429', 'GSM4831430'], 'control siRNA', 'control'),
                       (['GSM4831437', 'GSM4831438', 'GSM4831439'], 'PUM1+PUM2 siRNA', 'KD'),
                       (['GSM4831440', 'GSM4831441', 'GSM4831442'], 'PUM1 siRNA', 'KD'),
                       (['GSM4831443', 'GSM4831444', 'GSM4831445'], 'PUM2 siRNA', 'KD')]:
    for i, g in enumerate(gg):
        add_rs('PUM_KD_HCT116_GSE159510', 'PUM1/PUM2', PE2, g, f'rep{i+1}', cond, pert, 'HAFNER2010_PUM2',
               pac, 'R1 sense, poly(A) site at read 3\' end (authors used bedtools genomecov -3); verify', 'HCT116',
               'Cell line differs from PAR-CLIP (HEK293). CNOT1 / CNOT7+8 KD samples excluded.')
ZR = 'Muys et al. 2021 Genes Dev (PMID 33334821; Lal lab)'
for gg, cond, pert in [(['GSM4557227', 'GSM4557228', 'GSM4557229'], 'siCTRL + DMSO', 'control'),
                       (['GSM4557230', 'GSM4557231', 'GSM4557232'], 'siZMAT3 + DMSO', 'KD'),
                       (['GSM4557233', 'GSM4557234', 'GSM4557235'], 'siCTRL + Nutlin-3a', 'control'),
                       (['GSM4557236', 'GSM4557237', 'GSM4557238'], 'siZMAT3 + Nutlin-3a', 'KD')]:
    for i, g in enumerate(gg):
        add_rs('ZMAT3_KD_GSE150717', 'ZMAT3', ZR, g, f'rep{i+1}', cond, pert, 'ZMAT3_GSE150715',
               'TruSeq Stranded mRNA (dUTP)', 'R2 sense / R1 antisense (dUTP)', 'HCT116', '')
HR = 'Zinnall et al. 2022 Nat Commun (PMID 35585045)'
for g, rep, cond, pert in [('GSM4458893', 'rep1', 'HDLBP WT', 'control'), ('GSM4458894', 'rep2', 'HDLBP WT', 'control'),
                           ('GSM4458895', 'rep1', 'HDLBP KO guide 1', 'KO'), ('GSM4458896', 'rep2', 'HDLBP KO guide 1', 'KO'),
                           ('GSM4458897', 'rep1', 'HDLBP KO guide 2', 'KO'), ('GSM4458898', 'rep2', 'HDLBP KO guide 2', 'KO')]:
    add_rs('HDLBP_KO_GSE148258', 'HDLBP', HR, g, rep, cond, pert, 'HDLBP_GSE148259',
           'TruSeq Stranded mRNA (dUTP), polyA from cytoplasmic lysate input', 'R2 sense / R1 antisense (dUTP)', 'HEK293T',
           'Ribo-seq GSMs (GSM4458887-92) excluded.')
DR = 'Calviello et al. 2021 NAR (PMID 33905506)'
for g, rep, cond, pert in [('GSM3563707', 'rep1', 'ctrl siRNA', 'control'), ('GSM3563708', 'rep2', 'ctrl siRNA', 'control'),
                           ('GSM3563709', 'rep1', 'DDX3 siRNA pool', 'KD'), ('GSM3563710', 'rep2', 'DDX3 siRNA pool', 'KD')]:
    add_rs('DDX3X_KD_GSE125114', 'DDX3X', DR, g, rep, cond, pert, 'DDX3X_GSE125114',
           'TruSeq Stranded mRNA (dUTP), SE 51', 'R1 antisense (dUTP, single-end)', 'HEK293',
           'adapter GATCGGAAGAGCACACGT (GEO). Ribo-seq GSMs excluded.')
ER = 'Rothamel & Ascano (GEO GSE157052)'
for g, rep, cond in [('GSM4751706', 'rep1', 'naive'), ('GSM4751707', 'rep2', 'naive'), ('GSM4751708', 'rep3', 'naive'),
                     ('GSM4751709', 'rep1', 'cGAMP-stimulated 16 h'), ('GSM4751710', 'rep2', 'cGAMP-stimulated 16 h'),
                     ('GSM4751711', 'rep3', 'cGAMP-stimulated 16 h')]:
    add_rs('ELAVL1_THP1_RNAseq_GSE157052', 'ELAVL1', ER, g, rep, cond, 'none (parental THP-1; stimulation only)',
           'ELAVL1_THP1_GSE157052', 'ribo-minus total RNA-seq (strandedness not stated)', 'unknown - infer from alignment',
           'THP-1', 'NOT an ELAVL1 perturbation: parental cells naive vs stimulated (expression baseline only).')
for l in open(f'{D}/gsm_srx.tsv'):
    gse, g, x, t = l.rstrip('\n').split('\t')
    if gse != 'GSE157052' or 'SLAM' not in t:
        continue
    ko = 'ELAVL1-KO' in t
    m = re.search(r'(\d+) hours? after uridine chase rep (\d)', t)
    add_rs('ELAVL1_KO_SLAMseq_GSE157052', 'ELAVL1', ER, g, f'rep{m.group(2)}',
           f'{"ELAVL1-KO" if ko else "parental"} cGAMP 16 h, chase {m.group(1)} h', 'KO' if ko else 'control',
           'ELAVL1_THP1_GSE157052', 'SLAM-seq, Lexogen QuantSeq 3\' mRNA-Seq FWD (3\'-end; 4SU chase)',
           'R1 sense (QuantSeq FWD)', 'THP-1', 'mRNA stability time course (0,1,3,6,8 h chase). Analyse with SLAM-DUNK, not standard DE.')
KR = 'Kishore et al. 2011 Nat Methods (GEO GSE28864; Zavolan lab)'
add_rs('ELAVL1_KD_GSE28864', 'ELAVL1', KR, 'GSM714686', 'rep1', 'siGFP', 'control', 'ELAVL1_THP1_GSE157052 (different cell line)',
       'mRNA-seq (Illumina GAIIx, protocol not detailed)', 'unknown - infer from alignment', 'HEK293',
       'Single replicate per condition. Other 8 GSMs (4SU/crosslink effect controls) excluded.')
add_rs('ELAVL1_KD_GSE28864', 'ELAVL1', KR, 'GSM714687', 'rep1', 'siHuR', 'KD', 'ELAVL1_THP1_GSE157052 (different cell line)',
       'mRNA-seq (Illumina GAIIx, protocol not detailed)', 'unknown - infer from alignment', 'HEK293',
       'Single replicate per condition. Other 8 GSMs (4SU/crosslink effect controls) excluded.')

for name, cols, rows in [('parclip_manifest.tsv', PC_COLS, pc_rows), ('rnaseq_manifest.tsv', RS_COLS, rs_rows)]:
    with open(f'{OUT}/{name}', 'w') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE, escapechar='\\')
        w.writeheader()
        for r in rows:
            w.writerow({k: str(r.get(k, '')).replace('"', "'").replace('\t', ' ') for k in cols})
    tot = sum(int(r['fastq_bytes']) for r in rows if r['fastq_bytes'] != 'NA')
    na = sum(1 for r in rows if r['fastq_bytes'] == 'NA')
    mb = sum(float(r['sra_size_mb'] or 0) for r in rows)
    print(f'{name}: {len(rows)} runs, {len(set(r["dataset_id"] for r in rows))} datasets, fastq_bytes={tot/1e9:.2f} GB (NA={na}), sra_size={mb/1e3:.2f} GB')
    by = {}
    for r in rows:
        b = by.setdefault(r['dataset_id'], [0, 0, 0])
        b[0] += 1; b[1] += int(r['fastq_bytes']) if r['fastq_bytes'] != 'NA' else 0; b[2] += float(r['sra_size_mb'] or 0)
    for k, v in by.items():
        print(f'  {k}\t{v[0]}\t{v[1]/1e9:.2f}\t{v[2]/1e3:.2f}')
