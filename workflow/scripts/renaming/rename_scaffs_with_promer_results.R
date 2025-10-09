library(tidyverse)
library(Biostrings)
library(rtracklayer)

#species <- "daur"
species <- snakemake@params[["species"]]

coords_fl <- "results/assembly/rename_as_muller/promer/daur-purged_vs_nicole.coords_for_homology.tsv"
genome_fl <- "results/assembly/combined_purged_ylinked_final/daur/y_and_other_scaffs.fasta"
y_linked_fl <- "results/assembly/ygs2/daur/y_linked.txt"

coords_fl <- snakemake@input[["coords"]]
genome_fl <- snakemake@input[["genome"]]
y_linked_fl <- snakemake@input[["y"]]

y_linked <- read_tsv(y_linked_fl)

genome <- readDNAStringSet(genome_fl, format = "fasta")

dat <- read_tsv(coords_fl,skip = 4,
         col_names = c("start1","end1","start2","end2","len1","len2","identity","similarity","perc_stp","frame1")) %>%
  dplyr::rename(chrom1=X12,chrom2=X13, frame2=X11)

# Nicole's Dtri already has muller elements named - use this to call muller identities 
# in our data
dat <- dat %>% filter(str_detect(chrom1,"Muller"))

# match_strand is rev  if the matches don't occur on the same strand;
# if both are minus we still don't want to RC
dat <- dat %>% mutate(strand1=sign(end1-start1),strand2=sign(end2-start2)) %>%
  mutate(across(c("strand1","strand2"),.f=function(x){ifelse(x==1,"plus","minus")})) %>%
  mutate(match_strand = ifelse(strand1==strand2,"forward","reverse"))

# get a table which holds for for each dtri muller element (chr1) the best matching chr2
# first step is to get a few top hits for each muller
dat <- dat %>%
  group_by(chrom1,chrom2,match_strand) %>%
  summarise(len2_sum = sum(len2), .groups = "drop") %>%
  pivot_wider(names_from = match_strand,values_from = len2_sum, values_fill = 0) %>%
  mutate(total_match = forward + reverse) %>%
  group_by(chrom1) %>%
  slice_max(total_match, n = 10) %>%
  mutate(strand_ratio = log2(forward/reverse)) %>%
  mutate(rc = ifelse(strand_ratio < 0,T,F)) %>%
  ungroup()

# we know Nicole's Dtri Muller C is reversed (because she didnt' have the pericentromere/centromere to orient)
dat <- dat %>% mutate(rc = ifelse(chrom1 == "Muller_C",!rc,rc))

# resolve duplicates
dat <- dat %>%
  group_by(chrom2) %>%
  slice_max(total_match, n = 1) %>%
  ungroup()

# resolve duplicates
dat <- dat %>%
  group_by(chrom1) %>%
  slice_max(total_match, n = 1) %>%
  ungroup()

# get the names of the elements that need to be revcomped
do_rc <- dat %>%
  dplyr::select(chrom2,rc) %>%
  deframe()

# get the list of muller element
best_muller_equiv <- dat %>%
  dplyr::select(chrom1,chrom2) %>%
  deframe()


for (chr in names(best_muller_equiv)) {
  eq <- best_muller_equiv[[chr]]

  names(genome)[which(names(genome) == eq)] <- chr

  if (do_rc[[eq]]) {
    genome[[chr]] <- reverseComplement(genome[[chr]])
  }
}

names(genome) <- if_else(names(genome) %in% y_linked$ctg,paste("Y",names(genome),sep="_"),names(genome))


genome <- genome[order(names(genome))]

# add panSN spec names
nonPanSN_genome <- genome
names(genome) <- paste0(species,"#1#",names(genome))

rtracklayer::export(genome,snakemake@output[["fasta"]], format = "fasta")
rtracklayer::export(nonPanSN_genome,snakemake@output[["nonPanSN"]], format = "fasta")
write_tsv(dat,snakemake@output[["tsv"]])