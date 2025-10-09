library(pafr)
library(tidyverse)
library(patchwork)

y <- read_paf(ifelse(exists("snakemake"),snakemake@input$y_to_muller,"results/y_sanity_check/cross_category_aln/dtri.y_to_muller.paf"))
u <- read_paf(ifelse(exists("snakemake"),snakemake@input$nonplaced_to_muller,"results/y_sanity_check/cross_category_aln/dtri.nonplaced_to_muller.paf"))
yu <- read_paf(ifelse(exists("snakemake"),snakemake@input$nonplaced_to_y,"results/y_sanity_check/cross_category_aln/dtri.nonplaced_to_y.paf"))

#we'll assume anything that has at least a 50% alignment with another scaffold is probably a haplotig
get_probable_haplotigs <- function(x) {
  as_tibble(x) |>
    filter(alen > (0.5 * qlen)) |>
    dplyr::select(1:12) |>
    as_paf()
}


y <- y |> get_probable_haplotigs()
u <-  u |> get_probable_haplotigs()
yu <- yu |> get_probable_haplotigs()

probably_haplotigs_paf <- bind_rows(y,u,yu) 
probably_haplotigs <- probably_haplotigs_paf |> pull(qname) |> unique() |> tibble(seqname=_)
probably_haplotigs_nonpansn <- mutate(probably_haplotigs,seqname=str_remove(seqname,".+#"))

yh <- y |> pafr::dotplot(label_seqs = T) + theme(aspect.ratio = 1)

ug <- u |> pafr::dotplot(label_seqs = T) + theme(aspect.ratio = 1)

yug <- yu |> pafr::dotplot(label_seqs = T) + theme(aspect.ratio = 1)

g <- yh + ug + yug


ggsave(snakemake@output$pdf,g,width = 10,height = 4)
write_rds(g,snakemake@output$gg)
write_tsv(probably_haplotigs_paf,snakemake@output$paf,col_names = F)
write_tsv(probably_haplotigs,snakemake@output$txt,col_names = F)
write_tsv(probably_haplotigs_nonpansn,snakemake@output$txt_nonpansn,col_names = F)


