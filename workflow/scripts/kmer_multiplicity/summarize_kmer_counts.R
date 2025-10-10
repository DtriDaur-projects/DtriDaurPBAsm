library(tidyverse)

if (exists("snakemake")) {
  fl <- snakemake@input$tsv
  g <- snakemake@wildcards$genome
  k <- as.numeric(snakemake@wildcards$k_for_mult)
} else {
  fl <- "results/kmer_multiplicity/meryl-counts/danahic1.genome.k15.tsv.gz"
  g <- "danahic1"
  k <- 15
}

dat <- read_tsv(fl,col_names = c("kmer","multiplicity"))

hist <- dat |>
  count(multiplicity) |>
  mutate(k=k,genome=g) |>
  dplyr::relocate(genome,k)

stat <- dat |> 
  summarize(total_kmers_counted = sum(multiplicity),
            median_multiplicity = median(multiplicity,na.rm=TRUE),
            mean_multiplicity = mean(multiplicity,na.rm=TRUE),
            max_multiplicity = max(multiplicity,na.rm=TRUE),
            unique_kmers_counted=n(),
            .groups = "drop") |>
  mutate(k=k,genome=g) |>
  dplyr::relocate(genome,k)

write_tsv(hist,snakemake@output$hist)
write_tsv(stat,snakemake@output$stat)