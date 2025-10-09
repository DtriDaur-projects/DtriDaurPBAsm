rule bwa_mem2_index:
    input:
        "results/assembly/{draft}/{species}/{asm}.fasta"
    output:
        expand("results/assembly/bwa-mem2-idx/{{draft}}/{{species}}/{{asm}}/idx.{suf}",suf=["0123","amb","ann","bwt.2bit.64","pac"])
    params:
        pfx = "results/assembly/bwa-mem2-idx/{draft}/{species}/{asm}/idx"
    threads:
        24
    resources:
        runtime=60,
        mem_mb=48000,
        cpus_per_task=24
    singularity:
        config.get("BWAMEM2_CONTAINER")
    shell:
        """
        bwa-mem2 index -p {params.pfx} {input}
        """
        
rule simple_hic_mapping:
    """
    -M: mark shorter split hits as secondary for Picard compatibility, recommended for YAHS
    Other params https://pairtools.readthedocs.io/en/latest/examples/pairtools_walkthrough.html#Map-data-with-bwa-mem
    """
    input:
        r1 = "results/reads/hic_mixed/{species}_r1.trimmed.fastq.gz",
        r2 = "results/reads/hic_mixed/{species}_r2.trimmed.fastq.gz",
        idx = rules.bwa_mem2_index.output,
    output:
        aln = temp("results/assembly/simple_hic/{draft}-{asm}/{species}.sam"),
    threads:
        64
    resources:
        runtime=480,
        mem_mb=96000,
        cpus_per_task=64
    singularity:
        config.get("BWAMEM2_CONTAINER")
    log:
        "results/logs/simple_hic_mapping/{species}-{draft}-{asm}.log"
    shell:
        """ 
        bwa-mem2 mem -M -t {threads} -S -P $(dirname {input.idx[0]})/idx {input.r1} {input.r2} > {output.aln} 2> {log}
        """

rule simple_hic_name_sort:
    """
    reqs lex sort for use with picard. see https://github.com/samtools/samtools/issues/1500.
    This functionality added in samtools 1.19.
    """
    input:
        aln = rules.simple_hic_mapping.output.aln,
    output:
        aln = temp("results/assembly/simple_hic/{draft}-{asm}/{species}.nsorted.bam"),
    threads:
        64
    resources:
        runtime=480,
        mem_mb=128000,
        cpus_per_task=64
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    log:
        "results/logs/simple_hic_name_sort/{species}-{draft}-{asm}.log"
    shell:
        """
        samtools sort -N -@ {threads} -m 2G -O BAM -o {output.aln} {input.aln} 2> {log}
        """

rule simple_hic_picard_markdup:
    """
    memory for markdup https://broadinstitute.github.io/picard/faq
    ~250k reads per 1GB of RAM for 100bp se reads
    https://github.com/broadinstitute/picard/issues/902 also good to not write pg tag
    """
    input:
        aln = rules.simple_hic_name_sort.output.aln,
    output:
        aln = "results/assembly/simple_hic/{draft}-{asm}/{species}.nsorted.markdup.bam",
        metrics = "results/assembly/simple_hic/{draft}-{asm}/{species}.markdup.metrics",
    threads:
        1
    resources:
        runtime=180,
        mem_mb=32000,
        cpus_per_task=1
    singularity:
        config.get("PICARD_CONTAINER")
    shell:
        """
        picard MarkDuplicates --ADD_PG_TAG_TO_READS false --MAX_RECORDS_IN_RAM 6000000 -I {input.aln} -O {output.aln} -M {output.metrics}
        """

rule simple_hic_pairtools_parse:
    input:
        aln = rules.simple_hic_picard_markdup.output.aln,
        sizes = "results/assembly/{draft}/{species}/{asm}.fasta.sizes",
    output:
        pairs = temp("results/assembly/simple_hic/{draft}-{asm}/{species}.parsed.pairs.gz"),
        mapstats = "results/assembly/simple_hic/{draft}-{asm}/{species}.mapped.stats",
    threads:
        48
    resources:
        runtime=480,
        mem_mb=48000,
        cpus_per_task=48
    singularity:
        config.get("PAIRTOOLS_CONTAINER")
    log:
        "results/logs/simple_hic_pairtools_parse/{species}-{draft}-{asm}.log"
    params:
        asm = "{draft}-{species}-{asm}"
    shell:
        """
        pairtools parse -o {output.pairs} -c {input.sizes} --drop-sam --drop-seq --assembly {params.asm} --nproc-out 20 --output-stats {output.mapstats} {input.aln} 2> {log}
        """


rule simple_hic_pairtools_sort:
    input:
        pairs = rules.simple_hic_pairtools_parse.output.pairs,
    output:
        pairs = temp("results/assembly/simple_hic/{draft}-{asm}/{species}/parsed.srt.pairs.gz"),
    threads:
        64
    resources:
        runtime=480,
        mem_mb=96000,
        cpus_per_task=64
    singularity:
        config.get("PAIRTOOLS_CONTAINER")
    log:
        "results/logs/simple_hic_pairtools_sort/{species}-{draft}-{asm}.log"
    params:
        asm = "{draft}-{species}-{asm}"
    shell:
        """
        pairtools sort -o {output.pairs} --nproc 42 --memory 48G {input.pairs} 2> {log}
        """

rule simple_hic_pairtools_dedup:
    input:
        pairs = rules.simple_hic_pairtools_sort.output.pairs,
    output:
        pairs = "results/assembly/simple_hic/{draft}-{asm}/{species}.parsed.srt.dedup.pairs.gz",
        dedupstats = "results/assembly/simple_hic/{draft}-{asm}/{species}.dedup.stats",
    threads:
        64
    resources:
        runtime=120,
        mem_mb=96000,
        cpus_per_task=64
    singularity:
        config.get("PAIRTOOLS_CONTAINER")
    log:
        "results/logs/simple_hic_pairtools_dedup/{species}-{draft}-{asm}.log"
    params:
        asm = "{draft}-{species}-{asm}"
    shell:
        """
        pairtools dedup --nproc-out {threads} --output {output.pairs} --output-stats {output.dedupstats} {input.pairs} 2> {log}
        """



rule simple_hic_juicertools_pre:
    """
    must be flipped and sorted pairs input
    https://github.com/aidenlab/juicer/issues/192
    """
    input:
        pairs = rules.simple_hic_pairtools_dedup.output.pairs,
        sizes = "results/assembly/{draft}/{species}/{asm}.fasta.sizes",
    output:
        hic = "results/assembly/simple_hic/{draft}-{asm}/{species}.hic",
    threads:
        24
    resources:
        runtime=480,
        mem_mb=96000,
        cpus_per_task=24
    log:
        "results/logs/simple_hic_juicertools_pre/{species}-{draft}-{asm}.log"
    envmodules:
        "java/1.8.0_362",
    params:
        juicertools_new = config.get("JUICERTOOLS_NEW"),
    shell:
        """
        java -Xmx92g -jar {params.juicertools_new} pre -j {threads} -v {input.pairs} {output.hic} {input.sizes} 2> {log}
        """

