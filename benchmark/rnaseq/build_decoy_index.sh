#!/bin/bash
# salmon decoy-aware index: GENCODE v50 transcripts + GRCh38 primary assembly as decoy (salmon docs, "full decoy")
cd /DATA/CLIPs4U_runs/bench/_rnaseq
G=/DATA/CLIPs4U/resources/GRCh38_gencode_50/genome.fa
until grep -q pcliptools_cluster /DATA/CLIPs4U_runs/bench/HAFNER2010_IGF2BP1/resources.tsv 2>/dev/null; do sleep 60; done
while pgrep -x STAR >/dev/null; do sleep 60; done
grep "^>" $G | cut -d" " -f1 | sed 's/>//' > decoys.txt
cat gencode50_transcripts.fa $G > gentrome.fa
/usr/bin/time -f "%e s %M KB" ~/miniconda3/envs/clips4u-bench/bin/salmon index -t gentrome.fa -d decoys.txt \
  -i salmon_gencode50_decoy -k 31 -p 8 > salmon_decoy_index.log 2>&1
echo "exit $?" >> salmon_decoy_index.log
rm -f gentrome.fa
