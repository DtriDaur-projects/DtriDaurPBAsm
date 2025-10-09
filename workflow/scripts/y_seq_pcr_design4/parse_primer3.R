library(tidyverse)

fl <- ifelse(exists('snakemake'),snakemake@input$p3,"results/y_seq_pcr_design3/primer3/daur.p3")

names(fl) <- fl |> str_extract("(?<=primer3\\/).+?(?=\\.p3)")
  
df <- read_delim(fl,'=',col_names=c('tag','value')) |> drop_na()

# id to group input sequences
seq_ix <- -1
df$seq_ix <- NA
for  (ix in seq(nrow(df))) {
  if (df$tag[ix] == "SEQUENCE_ID") {
    seq_ix <- seq_ix + 1
  }
  df$seq_ix[ix] <- seq_ix
}

# associationg seq ix with the descriptive id
seq_ix_lookup <- df |>
  filter(tag == "SEQUENCE_ID") |>
  dplyr::rename(SEQUENCE_ID=value) |>
  dplyr::select(SEQUENCE_ID,seq_ix) |>
  distinct()

df2 <- df |> filter(str_detect(tag,'PRIMER_(LEFT|RIGHT)_\\d+')) |>
  mutate(type = str_extract(tag, "(LEFT|RIGHT)")) |>
  mutate(num = str_extract(tag, "(?<=(LEFT|RIGHT)_)\\d+(?=_|$)")) |>
  mutate(tag = str_remove(tag, "(?<=PRIMER)_(LEFT|RIGHT)_\\d+(?=_|$)")) |>
  filter(!is.na(tag)) |>
  pivot_wider(names_from = 'tag', values_from = 'value') |>
left_join(seq_ix_lookup,by="seq_ix") |>
  dplyr::relocate(SEQUENCE_ID) |>
  dplyr::select(-seq_ix) |>
  unite(primer_pair_name,SEQUENCE_ID,num,sep = "::",remove = F)

write_tsv(df2,snakemake@output$tsv)

df2 |>
  dplyr::select(primer_pair_name,type,PRIMER_SEQUENCE) |>
  pivot_wider(names_from = type,values_from = PRIMER_SEQUENCE) |>
  write_tsv(snakemake@output$ispcr_input,col_names = F)




