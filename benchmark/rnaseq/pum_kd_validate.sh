#!/bin/bash
# after pum_kd_chain.sh: DESeq2 per dataset, then knockdown validation of the PUM2 call sets (HEK293 primary)
R=/DATA/CLIPs4U_runs/bench/_rnaseq; B=/DATA/CLIPs4U_runs/bench; OUT=$R/validate.out
until grep -q "chain exit" $R/chain.out 2>/dev/null; do sleep 120; done
cd /DATA/CLIPs4U
E=~/miniconda3/envs/clips4u-bench/bin
for ds in PUM_KD_HEK293_GSE95412 PUM_KD_HCT116_GSE159510; do
  [ -d $R/$ds ] || continue
  $E/Rscript benchmark/rnaseq/de_analysis.R $R/$ds $R/tx2gene.tsv >> $OUT 2>&1
  for de in $R/$ds/de_*.tsv; do
    for reg in 3UTR exonic; do
      echo "## $ds $(basename $de) $reg" >> $OUT
      $E/python benchmark/knockdown_validation.py --de $de --dataset-dir $B/HAFNER2010_PUM2 --sample GSM545210 --region $reg >> $OUT 2>&1
      for f in $B/HAFNER2010_PUM2/full/kd_*; do case $f in *_${ds}_*) ;; *) mv $f ${f%.*}_${ds}.${f##*.};; esac; done
    done
  done
done
echo "$(date '+%F %T') validate done" >> $OUT
