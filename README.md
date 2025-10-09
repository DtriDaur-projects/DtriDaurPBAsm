# Snakemake workflow: `DtriDaurPBAsm`

This workflow is intended to do several things:

1. assemble draft male long-read genomes for _Drosophila triauraria_ and _Drosophila auraria_. Currently these are not haplotype resolved.
1. Some lightweight error correction
2. identify the likely muller element identities of the major contigs
3. align Hi-C data to these contigs
4. extract likely y-linked contigs
5. perform some basic QC for these assemblies

## Dependencies

### python

snakemake: Developed for snakemake 9.4+.

### singularity

Developed with 3.1.0, but any recent version or apptainer should work fine.

### juicertools

From Aiden Lab github repo releases. See config/config.yaml for version used.

### HifiAdapterFilt

Obtained commit 7ee9bec from https://github.com/sheinasim/HiFiAdapterFilt.
The blast database in the `DB` directory of the HifiAdapterFilt repo 
should be rebuilt with the local blast version.

### aria2

fast downloader, available via conda or on many hpc systems.

### HPC modules

- java
- bamtools
- blast
- seqtk

## Data

## Running on `amarel`

```
snakemake --use-conda --use-singularity --use-envmodules --executor slurm --default-resources slurm_partition=genetics_1 --jobs 100 -kpn
```