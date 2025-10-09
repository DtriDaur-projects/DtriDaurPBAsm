library(tidyverse)
library(plyranges)
library(Biostrings)
library(BSgenome)

g <- readDNAStringSet(ifelse(exists("snakemake"),snakemake@input$g,"results/assembly/final/dtri/dtri_genome.fasta"))

ispcr <- read_bed(ifelse(exists("snakemake"),
                         snakemake@input$ispcr,
                         "results/y_seq_pcr_design4/ispcr/dtri.bed"))

bad <- filter(ispcr, !str_detect(name,"Y_scaffold")) |> as_tibble() |> pull(name) |> unique()

filtered <- filter(ispcr,!name %in% bad)

getSeq(g,filtered) |> writeXStringSet(snakemake@output$fa)

write_bed(filtered,snakemake@output$bed)

