library(tidyverse)
library(plyranges)

p3 <- read_tsv(ifelse(exists("snakemake"),snakemake@input$primers,"results/y_seq_pcr_design4/primer3/daur.tsv")) |>
  mutate(gene_id = str_extract(primer_pair_name,"(?<=::)d\\w{3}_g\\d+|(?<=::).+_\\d+"))

ispcr <- read_bed(ifelse(exists("snakemake"),snakemake@input$ispcr,"results/y_seq_pcr_design4/ispcr/daur.bed"))
ispcr$score <- NULL

# get coverage -  these are already filtered for no off targets, but sometimes p3 comes up with multiple overlapping target
# amplicons, so take the  shortest amplified region
mcov <- read_bigwig(ifelse(exists("snakemake"),snakemake@input$mcov,"results/qc/coverage/daur.hifi.None.bw"))

# For all filtered amplicons, select primer pairs with minimum male coverage
cov_filtered_amplicons <- ispcr |>
  join_overlap_left(mcov) |>
  group_by(name) |>
  reduce_ranges(mcov=min(score)) |>
  filter(mcov > 10)


p3_filt <- p3 |>
  filter(primer_pair_name %in% cov_filtered_amplicons$name)
  
# ------------------------------------------------------------------------------
# reformat for lucy
# ------------------------------------------------------------------------------

format_for_lucy <- \(x) x |>
  dplyr::select(primer_pair_name,type,PRIMER_SEQUENCE,PRIMER_TM,PRIMER_GC_PERCENT,
                PRIMER_SELF_ANY_TH,PRIMER_SELF_END_TH,PRIMER_HAIRPIN_TH,PRIMER_END_STABILITY) |>
  pivot_wider(names_from = "type",values_from = -c("primer_pair_name","type"))


p3_for_lucy <- format_for_lucy(p3_filt)

for_lucy <- p3_for_lucy |>
  dplyr::relocate(primer_pair_name,PRIMER_SEQUENCE_LEFT,PRIMER_SEQUENCE_RIGHT)

#annotate with expected product size
exp_sizes <- ispcr |>
  as_tibble() |>
  group_by(primer_pair_name=name,seqnames) |>
  summarise(expected_product_size = paste(unique(width),collapse=","),.groups = "drop")

for_lucy <- for_lucy |>
  left_join(exp_sizes,by="primer_pair_name") |>
  dplyr::relocate(expected_product_size,.after=primer_pair_name)

sp <- ifelse(exists("snakemake"),snakemake@wildcards$species,"daur")

# get 5 per scaffold and name, targeting close to 200bp
for_lucy2 <- for_lucy |>
  mutate(min_len=map_int(expected_product_size,~str_split(.x,",") |> unlist() |> as.integer() |> min())) |> 
  mutate(diff_to_200 = abs(200-min_len)) |>
  group_by(seqnames) |>
  slice_min(diff_to_200,n = 5) |>
  arrange(diff_to_200) |>
  mutate(rnk = row_number()) |>
  ungroup() |>
  arrange(rnk) |>
  mutate(primer_id = sprintf("%s:F%s/R%s",sp,row_number(),row_number())) |>
  dplyr::relocate(primer_id) |>
  dplyr::select(-rnk,-diff_to_200,-min_len)

for_lucy2 |>
  dplyr::select(primer_pair_name,PRIMER_SEQUENCE_LEFT,PRIMER_SEQUENCE_RIGHT) |>
  write_tsv(snakemake@output$ispcr_input,col_names = F)

write_tsv(for_lucy2,snakemake@output$tsv)
