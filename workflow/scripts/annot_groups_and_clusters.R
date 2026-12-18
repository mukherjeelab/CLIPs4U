suppressWarnings(suppressMessages(library(plyranges)))
suppressWarnings(suppressMessages(library(tidyverse)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(RCAS)))
suppressWarnings(suppressMessages(library(regioneR)))
suppressWarnings(suppressMessages(library(GenomeInfoDb)))  # keepSeqlevels, seqlevels
#suppressWarnings(suppressMessages(library(Biostrings)))
#suppressWarnings(suppressMessages(library(metagene2)))
suppressWarnings(suppressMessages(library(ggpubr)))

options(scipen = 999)  # coordinates as integers in written tables (R prints round doubles as 5.5e+07)

args <- commandArgs(trailingOnly=TRUE)
setwd(args[1])

annot_rank <- fread(args[2], header = FALSE, 
                    col.names = 'category') %>%
  mutate(rank = 1:nrow(.))

main_annot <- readRDS(args[3])
trna_annot <- readRDS(args[4])
repeats_annot <- readRDS(args[5])
merged_annot <- plyranges::bind_ranges(main_annot, trna_annot, repeats_annot)
# The bundled mouse tRNA annotation stores the isotype as gene_type
# ("Glu_tRNA", "SeC(e)_tRNA", ...); these have no rank in annot_categories.txt,
# so mouse tRNA overlaps used to be dropped. Normalise them to "tRNA"
# (mitochondrial "Mt_tRNA" from the GTF is kept as is).
gene_type_chr <- as.character(merged_annot$gene_type)
merged_annot$gene_type <- ifelse(
  grepl("_tRNA$", gene_type_chr) & gene_type_chr != "Mt_tRNA", "tRNA", gene_type_chr)
txdbFeatures <- getTxdbFeaturesFromGRanges(main_annot) #for mRNA annotation
#write_rds(txdbFeatures, "annot/txdbFeatures.rds")

groups_file <- fread(args[6]) %>%
  dplyr::rename(c('chromosome' = 'Chromosome', 'strand' = 'Strand', 
                  'start' = 'GroupStart', 'end' = 'GroupEnd')) 
clust_file <- fread(args[7]) %>%
  dplyr::rename(c('chromosome' = 'Chromosome', 'strand' = 'Strand', 
                  'start' = 'ClusterStart', 'end' = 'ClusterEnd')) 
organism = args[8]
genome_fai <- args[9]                      # genome .fai, used for random background regions
cs_cutoff <- as.numeric(args[10])          # conversion specificity cutoff for filtered clusters
if (is.na(cs_cutoff)) cs_cutoff <- 0.6

# The conversion stats step names the non-conversion mismatch column after the
# conversion (NonT2CConversionCount / NonG2AConversionCount). Internally the
# T>C name is used; the original name is restored when writing files.
nonconv_col <- grep("^Non(T2C|G2A)ConversionCount$", colnames(clust_file), value = TRUE)
if (length(nonconv_col) != 1) nonconv_col <- "NonT2CConversionCount"
if (nonconv_col != "NonT2CConversionCount") {
  setnames(clust_file, nonconv_col, "NonT2CConversionCount")
}
write_out <- function(df, path, ...) {
  df <- as.data.table(df)
  if (nonconv_col != "NonT2CConversionCount" && "NonT2CConversionCount" %in% colnames(df)) {
    setnames(df, "NonT2CConversionCount", nonconv_col)
  }
  fwrite(df, path, ...)
}

cat("Annotating groups \n")

if (nrow(groups_file) > 0) {
  groups_file_gr <- makeGRangesFromDataFrame(groups_file, keep.extra.columns = TRUE)
  groups_general_annot_tmp_gr <-queryGff(queryRegions = groups_file_gr, gffData = merged_annot)
  groups_general_annot_tmp <- as.data.frame(groups_general_annot_tmp_gr) %>%
    mutate(gene_type = gsub('tRNAscan', 'tRNA', gene_type),
           annot_rank = annot_rank$rank[match(gene_type, annot_rank$category)]) %>%
    filter(is.na(annot_rank) == FALSE) %>%
    group_by(query_GroupID) %>%
    filter(annot_rank == min(annot_rank)) %>%
    distinct(query_GroupID, .keep_all = TRUE) %>%
    dplyr::select(-c('annot_rank')) %>%
    mutate(gene_type = factor(gene_type))
  groups_unannotated_regs <- groups_file_gr %>%
    .[!.$GroupID %in% groups_general_annot_tmp_gr$query_GroupID] %>%
    as.data.frame() %>%
    mutate(GroupCoords = paste0(seqnames, ':', start, '-', end, ':', strand),
           gene_id = paste0('unannotated_', row.names(.)),
           gene_type = 'unannotated_region',
           gene_name = gene_id) %>%
    dplyr::select(c("GroupCoords","GroupID":"T_del","gene_id":"gene_name"))
  groups_mrna_tmp <- groups_general_annot_tmp %>%
    filter(gene_type == 'protein_coding')
  groups_mrna_gr_tmp <- groups_file_gr %>%
    dplyr::filter(GroupID %in% groups_mrna_tmp$query_GroupID)
  groups_mrna_ov_tmp <- lapply(txdbFeatures, function(x) GenomicRanges::findOverlaps(groups_mrna_gr_tmp, 
                                                                              x))
  groups_cds <- as.data.frame(groups_mrna_ov_tmp[6]) %>%
    set_colnames(c('queryHits','subjectHits')) %>%
    mutate(category = 'cds',
           rank = 1,
           transcript_id = unlist(as_tibble(txdbFeatures$cds)[subjectHits, 9]),
           gene_name = unlist(as_tibble(txdbFeatures$cds)[subjectHits, 10]))  
  groups_utr3 <- as.data.frame(groups_mrna_ov_tmp[7]) %>%
    set_colnames(c('queryHits','subjectHits')) %>%
    mutate(category = 'threeUTRs',
           rank = 2,
           transcript_id = unlist(as_tibble(txdbFeatures$threeUTRs)[subjectHits, 6]),
           gene_name = unlist(as_tibble(txdbFeatures$threeUTRs)[subjectHits, 7]))
  groups_utr5 <- as.data.frame(groups_mrna_ov_tmp[4]) %>%
    set_colnames(c('queryHits','subjectHits')) %>%
    mutate(category = 'fiveUTRs',
           rank = 3,
           transcript_id = unlist(as_tibble(txdbFeatures$fiveUTRs)[subjectHits, 6]),
           gene_name = unlist(as_tibble(txdbFeatures$fiveUTRs)[subjectHits, 7]))
  groups_introns <- as.data.frame(groups_mrna_ov_tmp[5]) %>%
    set_colnames(c('queryHits','subjectHits')) %>%
    mutate(category = 'introns',
           rank = 4,
           transcript_id = unlist(as_tibble(txdbFeatures$introns)[subjectHits, 6]),
           gene_name = unlist(as_tibble(txdbFeatures$introns)[subjectHits, 7]))
  groups_df_mrna_tmp <- rbind(groups_cds, groups_utr3, groups_utr5, groups_introns) %>%
    mutate(GroupID = groups_mrna_gr_tmp$GroupID[queryHits]) %>%
    group_by(GroupID) %>%
    filter(rank == min(rank)) %>%
    distinct(GroupID, .keep_all = TRUE) %>%
    mutate(category = factor(category, levels = c("fiveUTRs", "cds", "introns", "threeUTRs")))
  
  groups_final_df_full <- groups_general_annot_tmp %>%
    dplyr::select(c('queryRange':ncol(.),'gene_id','gene_type', 'gene_name')) %>%
    set_colnames(gsub('query|query_','', colnames(.))) %>%
    dplyr::rename('GroupCoords' = 'Range') %>%
    rbind(., groups_unannotated_regs) %>%
    mutate(mRNA_region = groups_df_mrna_tmp$category[match(GroupID, groups_df_mrna_tmp$GroupID)],
           repeat_type = ifelse(gene_type == 'repeat',
                                groups_general_annot_tmp$transcript_type[match(GroupID, groups_general_annot_tmp$query_GroupID)],
                                NA)) %>%
    left_join(., groups_file %>% dplyr::select(c(1,3:5,2))) %>%
    dplyr::select((ncol(.)-3):ncol(.),1:(ncol(.)-4)) %>%
    dplyr::select(c(1:7,(ncol(.)-4):ncol(.),8:(ncol(.)-5))) %>%
    arrange(desc(ReadCount))
  write_out(groups_final_df_full, gsub('.tsv', '_annotated.tsv', args[6]), sep = '\t')
  groups_final_df_full %>%
    dplyr::select(-c('A_match':'T_del')) %>%
    write_out(gsub('_conv_stats.tsv', '_annotated.tsv', gsub('stats/', 'annot/', args[6])), sep = '\t')
  
} else {
  cat("No groups to annotate \n")
  groups_final_df_full <- data.frame(matrix(nrow = 0, ncol = 33)) %>%
    set_colnames(c("chromosome","start","end","strand","GroupCoords","GroupID",
                   "GroupSequence","gene_id","gene_type","gene_name","mRNA_region","repeat_type",
                   "ReadCount","A_match","A_C","A_G","A_T","A_del",
                   "C_match","C_A","C_G","C_T","C_del","G_match",
                   "G_A","G_C","G_T","G_del","T_match","T_A",
                   "T_C","T_G","T_del"))
  write_out(groups_final_df_full, gsub('.tsv', '_annotated.tsv', args[6]), sep = '\t')
  groups_final_df_full %>%
    dplyr::select(-c('A_match':'T_del')) %>%
    write_out(gsub('_conv_stats.tsv', '_annotated.tsv', gsub('stats/', 'annot/', args[6])), sep = '\t')
}
    
cat("Annotating clusters \n")

if (nrow(clust_file) > 0) {
  clust_file_gr <- makeGRangesFromDataFrame(clust_file, keep.extra.columns = TRUE)
  clust_general_annot_tmp_gr <-queryGff(queryRegions = clust_file_gr, gffData = merged_annot)
  clust_general_annot_tmp <- as.data.frame(clust_general_annot_tmp_gr) %>%
    mutate(gene_type = gsub('tRNAscan', 'tRNA', gene_type),
           annot_rank = annot_rank$rank[match(gene_type, annot_rank$category)]) %>%
    filter(is.na(annot_rank) == FALSE) %>%
    group_by(query_ClusterID) %>%
    filter(annot_rank == min(annot_rank)) %>%
    distinct(query_ClusterID, .keep_all = TRUE) %>%
    dplyr::select(-c('annot_rank')) %>%
    mutate(gene_type = factor(gene_type))
  clust_unannotated_regs <- clust_file_gr %>%
    .[!.$ClusterID %in% clust_general_annot_tmp_gr$query_ClusterID] %>%
    as.data.frame() %>%
    mutate(ClusterCoords = paste0(seqnames, ':', start, '-', end, ':', strand),
           gene_id = paste0('unannotated_', row.names(.)),
           gene_type = 'unannotated_region',
           gene_name = gene_id) %>%
    dplyr::select(c(16,6:8,17:19,12,11,14,15))
  clust_mrna_tmp <- clust_general_annot_tmp %>%
    filter(gene_type == 'protein_coding')
  clust_mrna_gr_tmp <- clust_file_gr %>%
    dplyr::filter(ClusterID %in% clust_mrna_tmp$query_ClusterID)
  clust_mrna_ov_tmp <- lapply(txdbFeatures, function(x) GenomicRanges::findOverlaps(clust_mrna_gr_tmp, 
                                                                              x))
  clust_cds <- as.data.frame(clust_mrna_ov_tmp[6]) %>%
    set_colnames(c('queryHits','subjectHits')) %>%
    mutate(category = 'cds',
           rank = 1,
           transcript_id = unlist(as_tibble(txdbFeatures$cds)[subjectHits, 9]),
           gene_name = unlist(as_tibble(txdbFeatures$cds)[subjectHits, 10]))  
  clust_utr3 <- as.data.frame(clust_mrna_ov_tmp[7]) %>%
    set_colnames(c('queryHits','subjectHits')) %>%
    mutate(category = 'threeUTRs',
           rank = 2,
           transcript_id = unlist(as_tibble(txdbFeatures$threeUTRs)[subjectHits, 6]),
           gene_name = unlist(as_tibble(txdbFeatures$threeUTRs)[subjectHits, 7]))
  clust_utr5 <- as.data.frame(clust_mrna_ov_tmp[4]) %>%
    set_colnames(c('queryHits','subjectHits')) %>%
    mutate(category = 'fiveUTRs',
           rank = 3,
           transcript_id = unlist(as_tibble(txdbFeatures$fiveUTRs)[subjectHits, 6]),
           gene_name = unlist(as_tibble(txdbFeatures$fiveUTRs)[subjectHits, 7]))
  clust_introns <- as.data.frame(clust_mrna_ov_tmp[5]) %>%
    set_colnames(c('queryHits','subjectHits')) %>%
    mutate(category = 'introns',
           rank = 4,
           transcript_id = unlist(as_tibble(txdbFeatures$introns)[subjectHits, 6]),
           gene_name = unlist(as_tibble(txdbFeatures$introns)[subjectHits, 7]))
  clust_df_mrna_tmp <- rbind(clust_cds, clust_utr3, clust_utr5, clust_introns) %>%
    mutate(ClusterID = clust_mrna_gr_tmp$ClusterID[queryHits]) %>%
    group_by(ClusterID) %>%
    filter(rank == min(rank)) %>%
    distinct(ClusterID, .keep_all = TRUE) %>%
    mutate(category = factor(category, levels = c("fiveUTRs", "cds", "introns", "threeUTRs")))
  
  clust_final_df_full <- clust_general_annot_tmp %>%
    dplyr::select(c('queryRange', 'query_ClusterID', 'query_ClusterSequence', 'query_ReadCount',
                    'gene_id','gene_type', 'gene_name', 'query_ConversionEventCount',
                    'query_ConversionLocationCount','query_NonT2CConversionCount', 'query_conversion_specificity')) %>%
    set_colnames(gsub('query|query_','', colnames(.))) %>%
    dplyr::rename('ClusterCoords' = 'Range') %>%
    rbind(., clust_unannotated_regs) %>%
    mutate(mRNA_region = clust_df_mrna_tmp$category[match(ClusterID, clust_df_mrna_tmp$ClusterID)],
           repeat_type = ifelse(gene_type == 'repeat',
                                clust_general_annot_tmp$transcript_type[match(ClusterID, clust_general_annot_tmp$query_ClusterID)],
                                NA)) %>%
    left_join(., clust_file %>% dplyr::select(c(1,3:5,2))) %>%
    dplyr::select((ncol(.)-3):ncol(.),1:(ncol(.)-4)) %>%
    dplyr::select(c(1:11,(ncol(.)-1):ncol(.),12:(ncol(.)-2))) %>%
    arrange(desc(conversion_specificity), desc(ConversionLocationCount), desc(ConversionEventCount)) 
  write_out(clust_final_df_full, gsub('.tsv', '_annotated.tsv', args[7]), sep = '\t')
  clust_final_df_full %>%
    dplyr::select(-c("ConversionEventCount":"NonT2CConversionCount")) %>%
    write_out(gsub('_conv_stats.tsv', '_annotated.tsv', gsub('stats/', 'annot/', args[7])), sep = '\t')
  # BED is 0-based half-open, PARalyzer coordinates are 1-based inclusive
  clust_final_df_full %>%
    filter(conversion_specificity > cs_cutoff) %>%
    mutate(start = start - 1) %>%
    dplyr::select(c(1:3,6,17,4)) %>%
    write_out(gsub('_conv_stats.tsv', '_filtered.bed', gsub('stats/', 'genome_viewer_files/', args[7])), 
           sep = '\t', col.names = FALSE)
  clust_final_df_full %>%
    mutate(start = start - 1) %>%
    dplyr::select(c(1:3,6,4,17)) %>%
    mutate(score = ifelse(conversion_specificity > cs_cutoff, 60, 0)) %>%
    dplyr::select(c(1:4,7,5)) %>%
    write_out(gsub('_conv_stats.tsv', '_unfiltered.bed', gsub('stats/', 'genome_viewer_files/', args[7])), 
           sep = '\t', col.names = FALSE)
  
  #creating and annotating 10 random peaks sets to calculate binding sites enrichment
  seeds <- c(72, 547, 330, 406, 379, 943, 461, 517, 241, 456)
  # Random background regions are drawn from the standard chromosomes of the
  # genome actually used for mapping (read from its .fai). Previously the
  # hg38 / mm10 BSgenome packages were used, which did not match the default
  # mouse assembly (GRCm39) or user supplied genomes.
  fai <- fread(genome_fai, header = FALSE, select = 1:2, col.names = c("chr", "len"))
  fai <- fai[grepl("^(chr)?([0-9]+|X|Y|M|MT)$", fai$chr)]
  standard_chroms <- fai$chr
  genome_ver <- data.frame(chr = fai$chr, start = 1, end = fai$len)
  merged_annot_stand <- keepSeqlevels(merged_annot, intersect(seqlevels(merged_annot), standard_chroms), pruning.mode = "coarse")
  txdb_stand <- lapply(txdbFeatures, function(x) keepSeqlevels(x, intersect(seqlevels(x), standard_chroms), pruning.mode = "coarse"))
  clust_file_gr2 <- makeGRangesFromDataFrame(clust_file, keep.extra.columns = TRUE) %>%
    keepSeqlevels(., intersect(seqlevels(.), standard_chroms), pruning.mode = "coarse")
  cats <- plyr::count(clust_final_df_full$gene_type) %>%
    filter(freq/sum(freq) > .01)
  cats_mrna <- plyr::count(clust_final_df_full$mRNA_region) %>%
    na.omit() 
  for (seed in seeds) {
    set.seed(seed)
    iter <- paste0("iter_", which(seeds == seed))
    rand_regions <- regioneR::randomizeRegions(clust_file_gr2, genome = genome_ver) %>%
      dplyr::mutate(id = paste0("rand_", seq_along(clust_file_gr2)))
    strand(rand_regions) <- strand(clust_file_gr2)
    # RCAS::queryGff fails when nothing overlaps (possible with few clusters)
    if (length(GenomicRanges::findOverlaps(rand_regions, merged_annot_stand)) > 0) {
      general_annot_tmp_gr <- queryGff(queryRegions = rand_regions, gffData = merged_annot_stand)
      general_annot_tmp <- as.data.frame(general_annot_tmp_gr) %>%
        mutate(gene_type = gsub('tRNAscan', 'tRNA', gene_type),
               annot_rank = annot_rank$rank[match(gene_type, annot_rank$category)]) %>%
        filter(is.na(annot_rank) == FALSE) %>%
        group_by(query_id) %>%
        filter(annot_rank == min(annot_rank)) %>%
        distinct(query_id, .keep_all = TRUE) %>%
        mutate(gene_type = factor(gene_type))
    } else {
      general_annot_tmp <- data.frame(query_id = character(), gene_type = factor())
    }
    cats_cts <- plyr::count(general_annot_tmp$gene_type) %>%
      rbind(tibble(x = "unannotated_region",
                   freq = length(rand_regions) - nrow(general_annot_tmp))) %>%
      set_colnames(c("x", iter))
    cats <- left_join(cats, cats_cts)
    mrna_tmp <- general_annot_tmp %>%
      filter(gene_type == 'protein_coding')
    mrna_gr_tmp <- rand_regions %>%
      dplyr::filter(id %in% mrna_tmp$query_id)
    mrna_ov_tmp <- lapply(txdb_stand, function(x) GenomicRanges::findOverlaps(mrna_gr_tmp, 
                                                                              x))
    cds <- as.data.frame(mrna_ov_tmp[6]) %>%
      set_colnames(c('queryHits','subjectHits')) %>%
      mutate(category = 'cds',
             rank = 1,
             transcript_id = unlist(as_tibble(txdbFeatures$cds)[subjectHits, 9]),
             gene_name = unlist(as_tibble(txdbFeatures$cds)[subjectHits, 10]))  
    utr3 <- as.data.frame(mrna_ov_tmp[7]) %>%
      set_colnames(c('queryHits','subjectHits')) %>%
      mutate(category = 'threeUTRs',
             rank = 2,
             transcript_id = unlist(as_tibble(txdbFeatures$threeUTRs)[subjectHits, 6]),
             gene_name = unlist(as_tibble(txdbFeatures$threeUTRs)[subjectHits, 7]))
    utr5 <- as.data.frame(mrna_ov_tmp[4]) %>%
      set_colnames(c('queryHits','subjectHits')) %>%
      mutate(category = 'fiveUTRs',
             rank = 3,
             transcript_id = unlist(as_tibble(txdbFeatures$fiveUTRs)[subjectHits, 6]),
             gene_name = unlist(as_tibble(txdbFeatures$fiveUTRs)[subjectHits, 7]))
    introns <- as.data.frame(mrna_ov_tmp[5]) %>%
      set_colnames(c('queryHits','subjectHits')) %>%
      mutate(category = 'introns',
             rank = 4,
             transcript_id = unlist(as_tibble(txdbFeatures$introns)[subjectHits, 6]),
             gene_name = unlist(as_tibble(txdbFeatures$introns)[subjectHits, 7]))
    df_mrna_tmp <- rbind(cds, utr3, utr5, introns) %>%
      mutate(id = mrna_gr_tmp$id[queryHits]) %>%
      group_by(id) %>%
      filter(rank == min(rank)) %>%
      distinct(id, .keep_all = TRUE) %>%
      group_by(category) %>%
      dplyr::summarise(counts = dplyr::n()) %>%
      set_colnames(c("x", iter))
    cats_mrna <- left_join(cats_mrna, df_mrna_tmp)
  }
  # Pivot and log2FC calculation
  cats_l <- cats %>%
    pivot_longer(., cols = c("iter_1":"iter_10"), names_to = "iter", values_to = "counts") %>%
    replace(is.na(.), 1) %>%
    mutate(log2FC = log2(freq / counts))
  cats_mrna_l <- cats_mrna %>%
    pivot_longer(., cols = c("iter_1":"iter_10"), names_to = "iter", values_to = "counts") %>%
    replace(is.na(.), 1) %>%
    mutate(log2FC = log2(freq / counts))
  
  # Save the _rand files
  write_out(cats_l, gsub('_clusters_conv_stats.tsv', '_rand_all.tsv', args[7]), sep = '\t')
  write_out(cats_mrna_l, gsub('_clusters_conv_stats.tsv', '_rand_mrna.tsv', args[7]), sep = '\t')
} else {
  cat("No clusters to annotate \n")
  clust_final_df_full <- data.frame(matrix(nrow = 0, ncol = 17)) %>%
    set_colnames(c("chromosome","start","end","strand","ClusterCoords","ClusterID","ClusterSequence","ReadCount",
                   "gene_id","gene_type","gene_name","mRNA_region","repeat_type","ConversionEventCount",
                   "ConversionLocationCount","NonT2CConversionCount","conversion_specificity"))
  write_out(clust_final_df_full, gsub('.tsv', '_annotated.tsv', args[7]), sep = '\t')
  clust_final_df_full %>%
    dplyr::select(-c("ConversionEventCount":"NonT2CConversionCount")) %>%
    write_out(gsub('_conv_stats.tsv', '_annotated.tsv', gsub('stats/', 'annot/', args[7])), sep = '\t')
  clust_final_df_full %>%
    dplyr::select(c(1:3,6,17,4)) %>%
    write_out(gsub('_conv_stats.tsv', '_filtered.bed', gsub('stats/', 'genome_viewer_files/', args[7])), 
           sep = '\t', col.names = FALSE)
  clust_final_df_full %>%
    dplyr::select(c(1:3,6,17,4)) %>%
    write_out(gsub('_conv_stats.tsv', '_unfiltered.bed', gsub('stats/', 'genome_viewer_files/', args[7])), 
           sep = '\t', col.names = FALSE)
}