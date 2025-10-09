library(taxizedb)
library(tidyverse)
library(vroom)

threads <- ifelse(exists("snakemake"),snakemake@threads,6)

fl <- ifelse(exists("snakemake"),snakemake@input$tsv, "~/amarel-matt/DtriDaurMain/y-chrom-drafter/results/reads/pacbio_male/dtri.classified.tsv")

# https://github.com/DerrickWood/kraken2/wiki/Manual#standard-kraken-output-format
# no need for full lca spec)
cols <- c("status","seqid","assignment","seqlen")
cl <- vroom(fl, col_names = cols,col_select = 1:4,num_threads = threads)

# get taxid (i told kraken to report human readable assignments as well as taxid)
cl <- mutate(cl,taxid = str_extract(assignment,"(?<=taxid )\\d+(?=\\))"))

taxizedb::db_download_ncbi()

superkingdom <- taxizedb::taxa_at(unique(cl$taxid),rank = "superkingdom") |>map_df(as_tibble,.id="taxid") |>
  dplyr::select(taxid,superkingdom=name)

kingdom <- taxizedb::taxa_at(unique(cl$taxid),rank = "kingdom") |>map_df(as_tibble,.id="taxid") |>
  dplyr::select(taxid,kingdom=name)

phylum <- taxizedb::taxa_at(unique(cl$taxid),rank = "phylum") |>map_df(as_tibble,.id="taxid") |>
  dplyr::select(taxid,phylum=name)

# df showing superkingdom, kingdom, and phylum for every taxid in our reads
skp <- full_join(superkingdom,kingdom,by="taxid") |> full_join(phylum,by="taxid")

# now generate lookup of stuff we want to keep
# we assume that main contaminants are chordata (from humans prepping stuff),
# bacteria, and fungi. Other euks that are arthropods are likely to be missclass
# by kraken - e.g. random 'mollusca' reads could well be reads not covered in
# current athropod nt seqs but actually derived from our fly genomes.
keeper_taxids <- skp |>
  filter(superkingdom %in% c("Viruses","Eukaryota")) |>
  filter(kingdom!="Fungi") |>
  filter(phylum!="Chordata")

# get keepers that are classified
keepers <- dplyr::select(cl,seqid,taxid) |>
  semi_join(keeper_taxids,by="taxid") |>
  dplyr::select(seqid)

# add back unclassified (of which there are generally none)
keepers <- rbind(keepers,dplyr::select(filter(cl,taxid=="0"),seqid))

# export keepers
write_tsv(keepers,snakemake@output$keepers, col_names = F)

# export junk
cl |>
  filter(taxid!="0") |>
  dplyr::select(seqid,taxid) |>
  anti_join(keeper_taxids,by="taxid") |>
  dplyr::select(seqid) |>
  write_tsv(snakemake@output$junk, col_names = F)
