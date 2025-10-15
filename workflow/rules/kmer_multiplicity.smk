rule split_y_and_non_y:
    input:
        fa = rules.finalize_assembly.output.fa
    output:
        y = "results/kmer_multiplicity/split_y/{species}.y.fa",
        non_y = "results/kmer_multiplicity/split_y/{species}.non_y.fa"
    singularity:
        config.get("SEQKIT_CONTAINER")
    shell:
        """
        seqkit grep -r -n -p 'Y_' {input.fa} > {output.y}
        seqkit grep -v -r -n -p 'Y_' {input.fa} > {output.non_y}
        """

K_FOR_MULT=[config.get("YGS_KMER_SIZE"),18,31]

rule meryl_count_genome:
    input:
        fa = rules.finalize_assembly.output.fa,
    output:
        o = directory("results/kmer_multiplicity/meryl/genome/{species}/{k_for_mult}/kmers.meryl")
    params:
        k = "{k_for_mult}",
        mem="30G",
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=240,
        mem_mb=32000,
        cpus_per_task=24
    threads:
        24
    shell:
        """
        meryl memory={params.mem} threads={threads} k={params.k} count output {output.o} {input}
        """


rule meryl_count_non_y:
    input:
        fa = "results/kmer_multiplicity/split_y/{species}.non_y.fa",
    output:
        o = directory("results/kmer_multiplicity/meryl/non_y/{species}/{k_for_mult}/kmers.meryl")
    params:
        k = "{k_for_mult}",
        mem="30G",
    #singularity:
    #    "docker://quay.io/biocontainers/merqury:1.3--hdfd78af_0"
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=240,
        mem_mb=32000,
        cpus_per_task=24
    threads:
        24
    shell:
        """
        meryl memory={params.mem} threads={threads} k={params.k} count output {output.o} {input}
        """

rule meryl_count_y:
    input:
        fa = "results/kmer_multiplicity/split_y/{species}.y.fa",
    output:
        o = directory("results/kmer_multiplicity/meryl/y/{species}/{k_for_mult}/kmers.meryl")
    params:
        k = "{k_for_mult}",
        mem="30G",
    #singularity:
    #    "docker://quay.io/biocontainers/merqury:1.3--hdfd78af_0"
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=240,
        mem_mb=32000,
        cpus_per_task=24
    threads:
        24
    shell:
        """
        meryl memory={params.mem} threads={threads} k={params.k} count output {output.o} {input}
        """


rule meryl_female_illumina:
    input:
        r1 = rules.fastp_trim_female_wgs.output.r1,
        r2 = rules.fastp_trim_female_wgs.output.r2,
    output:
        o = directory("results/kmer_multiplicity/meryl/female-illumina/{species}/{k_for_mult}/kmers.meryl")
    params:
        k = "{k_for_mult}",
        mem="60G",
    #singularity:
    #    "docker://quay.io/biocontainers/merqury:1.3--hdfd78af_0"
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=240,
        mem_mb=64000,
        cpus_per_task=24
    threads:
        24
    shell:
        """
        meryl memory={params.mem} threads={threads} k={params.k} count output {output.o} {input}
        """

rule meryl_y_specific:
    input:
        illum = rules.meryl_female_illumina.output.o,
        non_y = rules.meryl_count_non_y.output.o,
        y = rules.meryl_count_y.output.o
    output:
        o = directory("results/kmer_multiplicity/meryl/y-specific/{species}/{k_for_mult}/kmers.meryl")
    params:
        k = "{k_for_mult}",
        mem="30G",
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=240,
        mem_mb=32000,
        cpus_per_task=24
    threads:
        24
    shell:
        """
        meryl memory={params.mem} threads={threads} k={params.k} difference output {output.o} {input.y} {input.non_y} {input.illum}
        """

rule meryl_lookup_multiplicity_wig:
    input:
        meryl = rules.meryl_count_genome.output.o,
        g= rules.finalize_assembly.output.fa
    output:
        wig = temp("results/kmer_multiplicity/multiplicity_wig/{species}.genome.genome_kmers.k{k_for_mult}.wig")
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=24,
        mem_mb=8000,
        cpus_per_task=2
    threads:
        2
    shell:
        """
        meryl-lookup -wig-count -sequence {input.g} -mers {input.meryl} -output {output.wig}
        """

rule kmer_multiplicity_wig_to_bigwig:
    input:
        wig = "results/kmer_multiplicity/multiplicity_wig/{species}.genome.genome_kmers.k{k_for_mult}.wig",
        sizes = rules.finalize_assembly.output.fa + ".sizes"
    output:
        bw = "results/kmer_multiplicity/multiplicity_wig/{species}.genome.genome_kmers.k{k_for_mult}.bw"
    singularity:
        config.get("UCSCWIGTOBIGWIG_CONTAINER")
    resources:
        runtime=10,
        mem_mb=10000,
        cpus_per_task=1
    shell:
        """
        wigToBigWig {input.wig} {input.sizes} {output.bw}
        """



# rule meryl_lookup_bed:
#     input:
#         meryl = "results/kmer_multiplicity/meryl/{kmer_seq}/{species}/{k_for_mult}/kmers.meryl",
#         g= rules.finalize_assembly.output.fa
#     output:
#         bed = "results/kmer_multiplicity/kmer_occupancy_bed/{species}.genome.{kmer_seq}_kmers.k{k_for_mult}.bed"
#     singularity:
#         config.get("MERYL_CONTAINER")
#     resources:
#         runtime=24,
#         mem_mb=8000,
#         cpus_per_task=2
#     threads:
#         2
#     wildcard_constraints:
#         k_for_mult="|".join([str(x) for x in K_FOR_MULT])
#     shell:
#         """
#         meryl-lookup -bed -sequence {input.g} -mers {input.meryl} -output {output.bed}
#         """

rule meryl_lookup_runs_bed:
    """
    genome-wide runs of kmers that are represented in the input kmer database
    """
    input:
        meryl = "results/kmer_multiplicity/meryl/{kmer_seq}/{species}/{k_for_mult}/kmers.meryl",
        g= rules.finalize_assembly.output.fa
    output:
        bed = "results/kmer_multiplicity/kmer_occupancy_bed_runs/{species}.genome.{kmer_seq}_kmers.k{k_for_mult}.runs.bed"
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=24,
        mem_mb=8000,
        cpus_per_task=2
    threads:
        2
    wildcard_constraints:
        k_for_mult="|".join([str(x) for x in K_FOR_MULT])
    shell:
        """
        meryl-lookup -bed-runs -sequence {input.g} -mers {input.meryl} -output {output.bed}
        """


# rule complement_lookup_runs_bed:
#     input:
#         bed = rules.meryl_lookup_runs_bed.output.bed,
#         fai = rules.finalize_assembly.output.fa + ".fai"
#     output:
#         bed = "results/kmer_multiplicity/kmer_occupancy_bed/{species}.genome.{kmer_seq}_kmers.k{k_for_mult}.runs.complement.bed"
#     singularity:    
#         config.get("BEDTOOLS_CONTAINER")
#     resources:
#         runtime=10,
#         mem_mb=10000,
#         cpus_per_task=1
#     wildcard_constraints:
#         k_for_mult="|".join([str(x) for x in K_FOR_MULT])
#     shell:
#         """
#         bedtools complement -i {input.bed} -g {input.fai} > {output.bed}
#         """




# ---------------------------------------------------------------
# kmer multiplicity in other genomes
# ---------------------------------------------------------------

localrules: dl_other_fly_genomes
rule dl_other_fly_genomes:
    output:
        fa  = "results/kmer_multiplicity/other_genomes/{other_species}.fa.gz",
    params:
        url = lambda wc: config.get("OTHER_SPECIES_ASSEMBLIES")[wc.other_species]
    shell:
        """
        wget -O {output.fa} {params.url}
        """

rule meryl_count_other_genomes:
    input:
        fa = "results/kmer_multiplicity/other_genomes/{other_species}.fa.gz",
    output:
        o = directory("results/kmer_multiplicity/meryl-other-genomes/{other_species}/{k_for_mult}/kmers.meryl")
    params:
        k = "{k_for_mult}",
        mem="30G",
    #singularity:
    #    "docker://quay.io/biocontainers/merqury:1.3--hdfd78af_0"
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=240,
        mem_mb=32000,
        cpus_per_task=24
    threads:
        24
    shell:
        """
        meryl memory={params.mem} threads={threads} k={params.k} count output {output.o} {input}
        """

rule meryl_print_other_genomes:
    input:
        meryl = rules.meryl_count_other_genomes.output.o
    output:
        txt = "results/kmer_multiplicity/meryl-counts/{other_species}.genome.k{k_for_mult}.tsv.gz"
    singularity:
        config.get("MERYL_CONTAINER")
    resources:
        runtime=20,
        mem_mb=8000,
        cpus_per_task=2
    wildcard_constraints:
        other_species="|".join(config.get("OTHER_SPECIES_ASSEMBLIES").keys()),
        k_for_mult='\d+'
    shell:
        """
        meryl print {input.meryl} | gzip -c > {output.txt}
        """

use rule meryl_print_other_genomes as meryl_print_this_study_genomes with:
    input:
        meryl = rules.meryl_count_non_y.output.o
    output:
        txt = "results/kmer_multiplicity/meryl-counts/{species}.genome.k{k_for_mult}.tsv.gz"
    wildcard_constraints:
        species="|".join(SP),
        k_for_mult='\d+'


rule summarise_kmer_counts:
    input:
        tsv = "results/kmer_multiplicity/meryl-counts/{genome}.genome.k{k_for_mult}.tsv.gz"
    output:
        hist = "results/kmer_multiplicity/meryl-counts/{genome}.genome.k{k_for_mult}.hist.tsv.gz",
        stat = "results/kmer_multiplicity/meryl-counts/{genome}.genome.k{k_for_mult}.stat.tsv.gz"
    conda:
        "../envs/assembly.yaml"
    resources:
        mem_mb=48000,
        runtime=10,
        cpus_per_task=2
    wildcard_constraints:
        k_for_mult='\d+'
    script:
        "../scripts/kmer_multiplicity/summarize_kmer_counts.R"


rule collect_kmer_multiplicity_results:
    input:
        expand("results/kmer_multiplicity/multiplicity_wig/{species}.genome.genome_kmers.k{k_for_mult}.bw",species=SP,k_for_mult=K_FOR_MULT),
        expand( "results/kmer_multiplicity/meryl/{x}/{species}/{k_for_mult}/kmers.meryl",x=["y-specific","y","non_y","female-illumina"],species=SP,k_for_mult=K_FOR_MULT),
        expand( "results/kmer_multiplicity/kmer_occupancy_bed_runs/{species}.genome.{x}_kmers.k{k_for_mult}.runs.bed",x=["y-specific"],species=SP,k_for_mult=K_FOR_MULT),
        expand("results/kmer_multiplicity/meryl-other-genomes/{other_species}/{k}/kmers.meryl",other_species=config.get("OTHER_SPECIES_ASSEMBLIES").keys(),k=11),
        expand(rules.summarise_kmer_counts.output,genome=list(config.get("OTHER_SPECIES_ASSEMBLIES").keys()) + SP,k_for_mult=[11])
        #expand("results/kmer_multiplicity/meryl-counts/{other_species}.genome.k{k_for_mult}.tsv.gz",other_species=list(config.get("OTHER_SPECIES_ASSEMBLIES").keys()) + SP,k_for_mult=11),
        #expand( "results/kmer_multiplicity/multiplicity_wig/{species}.genome.genome_kmers.k{k_for_mult}.bw",species=SP,k_for_mult=K_FOR_MULT),
        #expand( "results/kmer_multiplicity/multiplicity_wig/{species}.genome.female-illumina_kmers.k{k_for_mult}.bw",species=SP,k_for_mult=K_FOR_MULT),
        
        #expand( "results/kmer_multiplicity/kmer_occupancy_bed/{species}.genome.female-illumina_kmers.k{k_for_mult}.runs.complement.bed",species=SP,k_for_mult=K_FOR_MULT),

