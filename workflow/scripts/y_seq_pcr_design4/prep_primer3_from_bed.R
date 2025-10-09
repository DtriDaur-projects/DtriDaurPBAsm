library(tidyverse)
library(plyranges)
library(BSgenome)

g <- readDNAStringSet(ifelse(exists("snakemake"),snakemake@input$g,"results/assembly/final/dtri/dtri_genome.fasta"))

targets <- read_bed(ifelse(exists("snakemake"),snakemake@input$bed,"results/y_seq_pcr_design4/dtri.y-specific-runs.bed"))

names(targets) <- as.character(targets) |> paste0("::yscaff_",seq_along(as.character(targets)))
targets$name <- names(targets)

# prep for applying boulderizing function
targets <- targets |>
  split(targets$name)

#https://primer3.org/manual.html#inputOutputConventions
make_boulderio <- function(gr,genome=g) {
  seq_id <- names(gr)
  seq <- getSeq(genome,gr) |> as.character()
  
  boulderio <- tribble(~TAG,          ~VALUE,
                       "SEQUENCE_ID", seq_id,
                       "SEQUENCE_TEMPLATE", seq,
                       "PRIMER_TASK","generic",
                       "PRIMER_PICK_LEFT_PRIMER",sprintf("%s",1),
                       "PRIMER_PICK_RIGHT_PRIMER",sprintf("%s",1),
                       "PRIMER_PICK_INTERNAL_OLIGO",sprintf("%s",0),
                       "PRIMER_OPT_SIZE",sprintf("%s",22),
                       "PRIMER_MIN_SIZE",sprintf("%s",18),
                       "PRIMER_MAX_SIZE",sprintf("%s",28),
                       "PRIMER_MAX_GC",sprintf("%s",65),
                       "PRIMER_MIN_GC",sprintf("%s",40),
                       "PRIMER_MAX_NS_ACCEPTED",sprintf("%s",0),
                       "PRIMER_NUM_RETURN",sprintf("%s",10),
                       "PRIMER_PRODUCT_SIZE_RANGE",sprintf("%s-%s",75,min(str_length(seq)-1,2000)),
                       "PRIMER_EXPLAIN_FLAG",sprintf("%s",1),
                       "","") |>
    unite(BOULDER,TAG,VALUE,sep="=")
  
  return(boulderio)
}

df <- targets |> 
  map_df(make_boulderio)

write_tsv(df,snakemake@output$boulder,col_names = F)
