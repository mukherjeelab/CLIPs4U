#!/bin/bash
# Translation-efficiency validation of DHX36 and DDX3X PAR-CLIP call sets (Phase 6): CDS counts of Ribo-seq +
# RNA-seq (riboseq_counts.py), DESeq2 deltaTE (te_analysis.R), then, once queue 2 has produced the calls,
# knockdown_validation.py per table (TE / RNA / Ribo) x region. DHX36: KO, Sauer 2019 (helicase of G-rich / rG4
# UTR structures); DDX3X: siRNA, Calviello 2021 (5'UTR scanning helicase; wt and K230E PAR-CLIP samples).
R=/DATA/CLIPs4U_runs/bench/_rnaseq; B=/DATA/CLIPs4U_runs/bench; OUT=$R/te_chain.out
E=~/miniconda3/envs/clips4u-bench/bin
cd /DATA/CLIPs4U
until [ -s $R/te_ref/cds_tx.rev.2.bt2 ] && [ -s $R/te_ref/contam.rev.2.bt2 ]; do sleep 60; done
for ds in DHX36_KO_HEK293_GSE105175 DDX3_KD_HEK293_GSE125114; do
  $E/python benchmark/rnaseq/riboseq_counts.py $ds >> $OUT 2>&1 || { echo "$(date '+%F %T') counts $ds failed" >> $OUT; continue; }
  $E/Rscript benchmark/rnaseq/te_analysis.R $R/$ds $R/te_ref/cds_tx.tsv $R/tx2gene.tsv >> $OUT 2>&1 || echo "$(date '+%F %T') TE $ds failed" >> $OUT
done
validate() {  # <rnaseq dataset> <clip dataset> <samples...>
  local ds=$1 clip=$2; shift 2
  until grep -q "QUEUE $clip exit" $B/queue2.out; do sleep 300; done
  for s in "$@"; do for de in $R/$ds/de_TE_*.tsv $R/$ds/de_RNA_*.tsv $R/$ds/de_Ribo_*.tsv; do
    for reg in 5UTR CDS 3UTR exonic; do
      echo "## $ds $(basename $de) $clip $s $reg" >> $OUT
      $E/python benchmark/knockdown_validation.py --de $de --dataset-dir $B/$clip --sample $s --region $reg >> $OUT 2>&1
    done
  done; done
}
validate DHX36_KO_HEK293_GSE105175 DHX36_GSE105171 GSM2824213
validate DDX3_KD_HEK293_GSE125114 DDX3X_GSE125114 GSM4769585 GSM4769586 GSM3563715 GSM3563716
echo "$(date '+%F %T') te chain done" >> $OUT
