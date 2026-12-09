rule create_bigwigs:
    # CPM-normalised strand-specific coverage of reads inside clusters.
    # --effectiveGenomeSize was dropped: it is only used for RPGC
    # normalisation, and it made custom genomes impossible.
    input:
        bam="PARalyzer/{sample}_PARalyzer_Utilized.bam",
        bai="PARalyzer/{sample}_PARalyzer_Utilized.bam.bai",
        filt_bed="genome_viewer_files/{sample}_clusters_filtered.bed",
        unfilt_bed="genome_viewer_files/{sample}_clusters_unfiltered.bed",
    output:
        bw_report="genome_viewer_files/{sample}_report.txt",
    threads: THREADS
    log:
        "logs/bed_to_bigwig/{sample}.log",
    shell:
        """
        : > {log}
        for kind in filtered unfiltered; do
            bed=genome_viewer_files/{wildcards.sample}_clusters_$kind.bed
            bam=genome_viewer_files/{wildcards.sample}_clusters_$kind.bam
            if [ -s "$bed" ]; then
                bedtools intersect -abam {input.bam} -b "$bed" -s > "$bam" 2>> {log}
                samtools index "$bam" 2>> {log}
                for strand in forward reverse; do
                    suffix=$([ "$strand" = forward ] && echo fwd || echo rev)
                    bamCoverage -b "$bam" -o genome_viewer_files/{wildcards.sample}_clusters_${{kind}}_$suffix.bw \
                        --binSize 1 -p {threads} --normalizeUsing CPM --filterRNAstrand $strand >> {log} 2>&1
                done
            else
                echo "$bed is empty, no bigWig created" >> {log}
            fi
        done
        cp {log} {output.bw_report}
        """
