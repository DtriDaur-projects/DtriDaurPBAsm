# -------------------------------------------------
# Contiguity
# -------------------------------------------------

rule seqfu2_stats:
    input:
        fa = expand(rules.finalize_assembly.output.fa,species=SP),
    output:
        tsv = "results/qc/seqfu2/stats.tsv"
    singularity:
        "docker://quay.io/biocontainers/seqfu:1.20.3--h1eb128b_2"
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1
    shell:
        """
        seqfu stats {input} > {output.tsv}
        """

# -------------------------------------------------
# Completeness: compleasm/BUSCO
# -------------------------------------------------
rule compleasm_dl:
    output:
        directory("results/qc/compleasm/mb_downloads")
    singularity:
        config.get("COMPLEASM_CONTAINER")
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=10,
    shell:
        """
        compleasm download -L {output} diptera
        """

rule compleasm_run:
    input:
        dl = "results/qc/compleasm/mb_downloads",
        fa = rules.finalize_assembly.output.fa
    output:
        directory("results/qc/compleasm/{species}")
    singularity:
        config.get("COMPLEASM_CONTAINER")
    resources:
        mem_mb=24000,
        cpus_per_task=48,
        runtime=20,
    threads:
        48
    shell:
        """
        compleasm run -t {threads} -a {input.fa} -l diptera -L {input.dl} -o {output}
        """

# -------------------------------------------------
# Correctness: MERQURY
# -------------------------------------------------
rule meryl_count:
    input:
        fq = rules.hifiadapterfilt.output.fq,
    output:
        o = directory("results/qc/merqury/{species}/kmers.meryl")
    params:
        k = 31,
        mem="60G",
    #singularity:
    #    "docker://quay.io/biocontainers/merqury:1.3--hdfd78af_0"
    conda:
        "../envs/merqury.yaml"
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

rule merqury:
    input:
        meryl = rules.meryl_count.output.o,
        g= rules.finalize_assembly.output.fa
    output:
        o = directory("results/qc/merqury/{species}-final/merqury/")
    #singularity:
    #    "docker://quay.io/biocontainers/merqury:1.3--hdfd78af_0"
    conda:
        "../envs/merqury.yaml"
    resources:
        runtime=24,
        mem_mb=8000,
        cpus_per_task=2
    threads:
        2
    shell:
        """
        mkdir -p {output.o} &&
        cp {input.g} {output.o} &&
        ln -s $(realpath {input.meryl}) {output.o}/kmers.meryl &&
        cd {output.o} &&
        merqury.sh $(basename {input.meryl}) $(basename {input.g}) {wildcards.species} > {wildcards.species}.log
        """

use rule merqury as merqury_primary_alternate with:
    input:
        meryl = rules.meryl_count.output.o,
        g= rules.hifiasm.output.pa_fasta,
    output:
        o = directory("results/qc/merqury/{species}-pa/merqury/")



# -------------------------------------------------
# Coverage and MAPQ: winnowmap + mosdepth 
# -------------------------------------------------

rule hifi_coverage_bam_to_bigwig:
    input:
        bam = rules.calmd_pbmm2.output.bam,
        bai = rules.calmd_pbmm2.output.bai,
    output:
        bw = "results/qc/coverage/{species}.hifi.{norm}.bw"
    threads:
        32
    resources:
        runtime=60,
        mem_mb=24000,
        cpus_per_task=32
    singularity:
        config.get("DEEPTOOLS_CONTAINER")
    shell:
        """
        bamCoverage --samFlagExclude 256 --minMappingQuality 60 -b {input.bam} -o {output.bw} -of bigwig -p {threads} --binSize 10000 --normalizeUsing {wildcards.norm}
        """





rule illumina_gDNA_coverage_bam_to_bigwig:
    input:
        bam = rules.samtools_sort_illumina_wgs_for_variants.output.bam,
        bai = rules.samtools_sort_illumina_wgs_for_variants.output.bai,
    output:
        bw = "results/qc/coverage/{species}-{strain}-{sex}-vs-{rspecies}.illumina.{norm}.bw"
    threads:
        32
    resources:
        runtime=60,
        mem_mb=24000,
        cpus_per_task=32
    singularity:
        "docker://quay.io/biocontainers/deeptools:3.5.5--pyhdfd78af_0"
    shell:
        """
        bamCoverage --samFlagExclude 256 --minMappingQuality 60 --ignoreDuplicates -b {input.bam} -o {output.bw} -of bigwig -p {threads} --binSize 10000 --normalizeUsing {wildcards.norm}
        """


# -------------------------------------------------
# comparison vs reference
# -------------------------------------------------

rule align_assembly_to_prior_assembly:
    """
    Align the assembly to nicole's prior assembly
    """
    input:
        assembly = rules.finalize_assembly.output.fa,
        prior_assembly = lambda wc: config.get("PRIOR_ASSEMBLIES").get("dtri"),
    output:
        paf= "results/qc/minimap2-asm2asm/{species}_vs_nicole.paf",
    resources:
        runtime=20,
        mem_mb=32000,
        cpus_per_task=32
    threads:
        32
    singularity:
        config.get("MINIMAP2_CONTAINER")
    shell:
        """
        minimap2 -t {threads} -xasm10 {input.prior_assembly} {input.assembly} > {output.paf}
        """

# -------------------------------------------------
# collect all stats
# -------------------------------------------------

rule collect_qc_results:
    input:
        rules.seqfu2_stats.output.tsv,
        expand("results/qc/compleasm/{species}",species=SP),
        expand("results/qc/merqury/{species}-{asm}/merqury",species=SP,asm=["final","pa"]),
        expand("results/qc/coverage/{species}.hifi.{norm}.bw",species=SP,norm=["None","CPM"]),
        expand("results/qc/coverage/{species}-{species}-{sex}-vs-{species}.illumina.{norm}.bw",species=SP,sex="female",norm=["None","CPM"]),
        expand(rules.align_assembly_to_prior_assembly.output.paf,species=SP),

        