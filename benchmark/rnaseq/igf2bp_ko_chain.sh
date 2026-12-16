#!/bin/bash
# IGF2BP1 knockout / knockdown RNA-seq (default HEK293T GSE311641; args: other manifest datasets, e.g. HepG2 GSE161086; cytoplasmic and total fractions, IGF2BP1/2/3 KO) for the Phase 6
# validation of the HAFNER2010_IGF2BP1 (4SU) and HAFNER2010_IGF2BP1_6SG call sets: salmon (waits for free RAM),
# DESeq2 ~ batch + group, then knockdown_validation.py per KO contrast x region. IGF2BP2/3 KO = specificity control.
R=/DATA/CLIPs4U_runs/bench/_rnaseq; B=/DATA/CLIPs4U_runs/bench; OUT=$R/igf2bp_ko.out
E=~/miniconda3/envs/clips4u-bench/bin
cd /DATA/CLIPs4U
DS="${*:-IGF2BP_KO_HEK293T_GSE311641_cyto IGF2BP_KO_HEK293T_GSE311641_total}"  # datasets as arguments
$E/python benchmark/rnaseq/quantify_rnaseq.py $DS >> $OUT 2>&1 || { echo "$(date '+%F %T') quantify failed" >> $OUT; exit 1; }
for ds in $DS; do
  $E/Rscript benchmark/rnaseq/de_analysis.R $R/$ds $R/tx2gene.tsv >> $OUT 2>&1 || { echo "$(date '+%F %T') DE $ds failed" >> $OUT; continue; }
  for de in $R/$ds/de_*.tsv; do
    for clip in HAFNER2010_IGF2BP1:GSM545206 HAFNER2010_IGF2BP1_6SG:GSM545207; do
      for reg in 3UTR exonic; do
        echo "## $ds $(basename $de) ${clip%%:*} $reg" >> $OUT
        $E/python benchmark/knockdown_validation.py --de $de --dataset-dir $B/${clip%%:*} --sample ${clip##*:} --region $reg >> $OUT 2>&1
      done
    done
  done
done
echo "$(date '+%F %T') igf2bp chain done" >> $OUT
