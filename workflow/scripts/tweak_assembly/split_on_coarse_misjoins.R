library(plyranges)
library(tidyverse)
library(pafr)

# import important data
cov <- plyranges::read_bed(ifelse(exists("snakemake"),snakemake@input$md,"results/assembly/purge_haplotigsNY1/daur/hifi_to_purged_ctgs.quantized.bed.gz"))

questionable_or_worse <- cov[cov$name %in% c("QUESTIONABLE","POSSIBLE_BREAK")]

fa <- Biostrings::readDNAStringSet(ifelse(exists("snakemake"),snakemake@input$fa,"results/assembly/purge_haplotigsNY1/daur/purged.fasta"))

p <- pafr::read_paf(ifelse(exists("snakemake"),snakemake@input$paf,"results/assembly/purge_haplotigsNY1/daur/purged.self.paf"))

dat <- plyranges::read_bed(ifelse(exists("snakemake"),snakemake@input$bed,"results/assembly/purge_haplotigsNY1/daur/purged.possible-misjoined-blocks.bed"))

# ------------------------------------------------------
# get possible misjoins based on large alns + depth
# ------------------------------------------------------
# add seqlens to enable complementation later on
seqlengths(dat) <- seqlengths(fa)[seqlevels(dat)]
dat <- dat |> sort()

# add coord of end of seq
dat$seqend <- seqlengths(dat)[as.character(seqnames(dat))]

# if start near beginning of chrom, expand to include that
dat <- dat |>
  mutate(start = if_else(start < 10000, 1,start))

# if end near end of chrom, expand to include that
dat <- dat |>
  mutate(end = if_else((seqend-end) < 10000, seqend,end))

# if two chunks are within given distance, merge these
# these seem to represent smaller bits of unaligned sequence within two haplotypes
dat <- dat |>
  GenomicRanges::reduce(min.gapwidth=100000)

# add coord of end of seq
dat$seqend <- seqlengths(dat)[as.character(seqnames(dat))]

# filter potential misjoins -  each end must overlap low/questionable coverage
# or the end of the ctg
names(dat) <- as.character(dat)
cand_misj_by_start <- dat |>
  GenomicRanges::resize(width=0,fix = "start") |>
  filter_by_overlaps(questionable_or_worse) |>
  names()

cand_misj_by_end <- dat |>
  GenomicRanges::resize(width=0,fix = "end") |>
  filter_by_overlaps(questionable_or_worse) |>
  names()

is.internal.misjoin <- (names(dat) %in% c(cand_misj_by_start) & names(dat) %in% c(cand_misj_by_end))
is.end.misjoin <- (end(dat) == dat$seqend | start(dat) == 1) & names(dat) %in% c(cand_misj_by_start,cand_misj_by_end)
dat <- dat[is.end.misjoin |is.internal.misjoin]

# ------------------------------------------------------
# get possible overlaps of ends of contigs
# required high similarity and long length but not
# low read depth
# ------------------------------------------------------
cmj <- ifelse(exists("snakemake"),snakemake@params$cmj,2.5e5)
clippable_ends<- p |>
  as_tibble() |>
  filter(tp=="P") |>
  filter(((qstart < 20000) | (qend > qlen-20000))) |>
  filter(mapq >= 60) |>
  filter(alen > cmj) |>
  filter(dv < 0.03) |>
  mutate(id=pmap_chr(list(qname,qstart,tname,tstart),function(q,qs,t,ts) {
    l <- list(qs,ts); names(l) <- c(q,t)
    l <- l[sort(names(l))]
    sprintf("%s_%s_%s_%s",names(l)[1],l[[1]],names(l)[2],l[[2]])
  })) |>
  group_by(id) |>
  #filter(qname == "ptg000015l")
  slice_min(qlen) |>
  ungroup() |>
  dplyr::select(seqnames=qname,start=qstart,end=qend,seqend=qlen) |>
  GRanges() |>
  mutate(start = if_else(start < 20000, 1,start),
         end=if_else((seqend-end) < 20000, seqend,end))


dat <- c(dat,clippable_ends) |> GenomicRanges::reduce()
names(dat) <- as.character(dat)

# remove seqlevels that were filtered from consideration for splitting
seqlevels(dat) <- seqlevelsInUse(dat)

# add seqlens to enable complementation later on
seqlengths(dat) <- seqlengths(fa)[seqlevels(dat)]
dat <- dat |> sort()

# ------------------------------------------------------
# get sequences split by possible misjoins
# ------------------------------------------------------

# combine the blocks of misjoins with their complement ranges so we don't leave
# any sequence behind
dat <- complement_ranges(dat) |> c(dat) |> sort()

# add coord of end of seq
dat$seqend <- seqlengths(dat)[as.character(seqnames(dat))]

# remove stuff that is a full length match
dat <- dat |>
  filter(!(start==1 & end == seqend))


# remove seqlevels that were filtered from consideration for splitting
seqlevels(dat) <- seqlevelsInUse(dat)

# rename to make obvious that these are split ctgs
names(dat) <- seqnames(dat) |> as.vector() |> make.unique() |>
  map_chr(~{
    ix <- as.integer(unlist(str_extract(.x,"(?<=\\.)\\d+$"))) |> replace_na(0)
    if (ix == 0) {
      return(paste0(.x,letters[ix+1]))
    } else {
      str_replace(.x,"\\.\\d+",letters[ix+1])
    }
  })

# begin splitting -  separate seqs to split and those to leave untouched
no_touch <- fa[!names(fa) %in% seqlevels(dat)]
to_split <- fa[names(fa) %in% seqlevels(dat)]

# ------------------------------------------------------
# export
# ------------------------------------------------------

out <- c(no_touch,BSgenome::getSeq(to_split,dat))
out <- out[order(width(out),decreasing = T)]

write_bed(dat,snakemake@output$bed)
Biostrings::writeXStringSet(out,snakemake@output$fa)

