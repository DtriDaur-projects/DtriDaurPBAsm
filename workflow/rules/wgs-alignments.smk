use rule bwa_mem2_index as bwa_mem2_index_for_variants with:
    input:
        rules.finalize_assembly.output.fa
    output:
        expand("results/wgs-alignments/bwa-mem2-idx/{{species}}/idx.{suf}",suf=["0123","amb","ann","bwt.2bit.64","pac"])
    params:
        pfx = "results/wgs-alignments/bwa-mem2-idx/{species}/idx"

rule align_female_illumina_wgs_for_variants:
    input:
        r1 = rules.fastp_trim_female_wgs.output.r1,
        r2 = rules.fastp_trim_female_wgs.output.r2,
        idx = lambda wc: expand(rules.bwa_mem2_index_for_variants.output,species=wc.rspecies),
    output:
        aln = temp("results/wgs-alignments/bwa-mem2/{species}-{species}-female-vs-{rspecies}.sam"),
    threads:
        64
    resources:
        runtime=120,
        mem_mb=96000,
        cpus=64
    singularity:
        config.get("BWAMEM2_CONTAINER")
    log:
        "results/logs/wgs-alignments/{species}-{species}-female-vs-{rspecies}.log"
    params:
        smp = "{species}-{species}-female"
    shell:
        """ 
        bwa-mem2 mem -t {threads} \
            -M \
            -R "@RG\tID:{params.smp}\tSM:{params.smp}\tLB:{params.smp}" \
            $(dirname {input.idx[0]})/idx {input.r1} {input.r2} > {output.aln} 2> {log}
        """

use rule align_female_illumina_wgs_for_variants as align_other_strain_wgs_for_variants with:
    input:
        r1 = rules.fastp_trim_other_strain_wgs.output.r1,
        r2 = rules.fastp_trim_other_strain_wgs.output.r2,
        idx = lambda wc: expand(rules.bwa_mem2_index_for_variants.output,species=wc.rspecies),
    output:
        aln = temp("results/wgs-alignments/bwa-mem2/{species}-{strain}-mixed-vs-{rspecies}.sam"),
    threads:
        64
    resources:
        runtime=120,
        mem_mb=96000,
        cpus=64
    singularity:
        config.get("BWAMEM2_CONTAINER")
    log:
        "results/logs/wgs-alignments/bwa-mem2/{species}-{strain}-mixed-vs-{rspecies}.log"
    params:
        smp = "{species}-{strain}-mixed"

rule name_sort_illumina_wgs_for_variants:
    """
    reqs lex sort for use with picard. see https://github.com/samtools/samtools/issues/1500.
    This functionality added in samtools 1.19.
    """
    input:
        aln = "results/wgs-alignments/bwa-mem2/{species}-{strain}-{sex}-vs-{rspecies}.sam",
    output:
        aln = temp("results/wgs-alignments/bwa-mem2/{species}-{strain}-{sex}-vs-{rspecies}.nsorted.bam"),
    threads:
        48
    resources:
        runtime=120,
        mem_mb=128000,
        cpus_per_task=48
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    log:
        "results/logs/wgs-alignments/name_sort_illumina_wgs_for_variants/{species}-{strain}-{sex}-vs-{rspecies}.log"
    shell:
        """
        samtools sort -N -@ {threads} -m 2G -O BAM -o {output.aln} {input.aln} 2> {log}
        """

rule picard_markdup_illumina_wgs_for_variants:
    """
    memory for markdup https://broadinstitute.github.io/picard/faq
    ~250k reads per 1GB of RAM for 100bp se reads
    https://github.com/broadinstitute/picard/issues/902 also good to not write pg tag
    """
    input:
        aln = rules.name_sort_illumina_wgs_for_variants.output.aln,
    output:
        aln = temp("results/wgs-alignments/bwa-mem2/{species}-{strain}-{sex}-vs-{rspecies}.nsorted.markdup.bam"),
        metrics = "results/wgs-alignments/bwa-mem2/{species}-{strain}-{sex}-vs-{rspecies}.markdup.metrics",
    threads:
        1
    resources:
        runtime=120,
        mem_mb=32000,
        cpus_per_task=1
    log:
        "results/logs/wgs-alignments/picard_markdup_illumina_wgs_for_variants/{species}-{strain}-{sex}-vs-{rspecies}.log"
    singularity:
        config.get("PICARD_CONTAINER")
    shell:
        """
        picard MarkDuplicates --VALIDATION_STRINGENCY LENIENT --PROGRAM_RECORD_ID null --ADD_PG_TAG_TO_READS false --MAX_RECORDS_IN_RAM 6000000 -I {input.aln} -O {output.aln} -M {output.metrics}
        """

ruleorder: samtools_sort_illumina_wgs_for_variants > index_bam
rule samtools_sort_illumina_wgs_for_variants:
    input:
        sam = rules.picard_markdup_illumina_wgs_for_variants.output.aln,
    output:
        bam = "results/wgs-alignments/bwa-mem2/{species}-{strain}-{sex}-vs-{rspecies}.markdup.sort.bam",
        bai = "results/wgs-alignments/bwa-mem2/{species}-{strain}-{sex}-vs-{rspecies}.markdup.sort.bam.bai",
    threads:
        48
    resources:
        runtime=60,
        mem_mb=48000,
        cpus=48
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    shell:
        """
        samtools sort -@ {threads} -O BAM -o {output.bam} {input.sam} && \
        samtools index -@ {threads} {output.bam}
        """

rule collect_wgs_alignments:
    input:
        expand(rules.samtools_sort_illumina_wgs_for_variants.output,species="dtri",rspecies="dtri",strain="dtri",sex='female'),
        expand(rules.samtools_sort_illumina_wgs_for_variants.output,species="daur",rspecies=SP,strain="daur",sex='female'),