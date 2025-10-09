# rule hifi_mapback_minimap2:
#     """
#     suggestions for improving sensitivity to smaller variation
#     https://github.com/lh3/minimap2/issues/816

#     """
#     input:
#         fa = rules.finalize_assembly.output.fa,
#         fq = rules.hifiadapterfilt.output.fq
#     output:
#         sam = temp("results/hifi-mapping/minimap2/{species}.sam"),
#     threads:
#         64
#     singularity:
#         config.get("MINIMAP2_UPDATED_CONTAINER")
#     resources:
#         runtime=45,
#         mem_mb=128000,
#         cpus_per_task=64
#     threads: 64
#     log:
#         "results/logs/hifi-mapping/minimap2/{species}.log"
#     shell:
#         """
#         minimap2 -ax lr:hqae -t {threads} -z200,50 -s50 --MD {input.fa} {input.fq} \
#             -R '@RG\\tID:{wildcards.species}\\tSM:{wildcards.species}' \
#             > {output.sam} 2> {log}
#         """

# rule mery_count_for_winnowmap:
#     input:
#         fa = rules.finalize_assembly.output.fa,
#     output:
#         meryl = directory("results/hifi-mapping/winnowmap/{species}.meryl"),
#         txt = "results/hifi-mapping/winnowmap/{species}.meryl.txt"
#     threads:
#         64
#     params:
#         mem="60G",
#     singularity:
#         config.get("MERYL_CONTAINER")
#     resources:
#         runtime=15,
#         mem_mb=64000,
#         cpus_per_task=64
#     shell:
#         """
#         meryl memory={params.mem} threads={threads} k=15 count output {output.meryl} {input}
#         meryl print greater-than distinct=0.9998 {output.meryl} > {output.txt}
#         """

# rule hifi_mapback_winnowmap:
#     input:
#         fa = rules.finalize_assembly.output.fa,
#         fq = rules.hifiadapterfilt.output.fq,
#         meryl = rules.mery_count_for_winnowmap.output.meryl,
#         meryl_txt = rules.mery_count_for_winnowmap.output.txt
#     output:
#         sam = "results/hifi-mapping/winnowmap/{species}.sam",
#     singularity:
#         config.get("WINNOWMAP_CONTAINER")
#     resources:
#         runtime=360,
#         mem_mb=128000,
#         cpus_per_task=64
#     threads:
#         64
#     log:
#         "results/logs/hifi-mapping/winnowmap/{species}.log"
#     shell:
#         """
#         winnowmap -t {threads} -k 15 -W {input.meryl_txt} -ax map-pb {input.fa} {input.fq} > {output.sam}
#         """


# ruleorder: sort_mapback > index_bam
# rule sort_mapback:
#     input:
#         sam = "results/hifi-mapping/{mapper}/{species}.sam",
#     output:
#         bam = "results/hifi-mapping/{mapper}/{species}.srt.bam",
#         bai = "results/hifi-mapping/{mapper}/{species}.srt.bam.bai",
#     threads:
#         64
#     resources:
#         runtime=30,
#         mem_mb=128000,
#         cpus_per_task=64
#     singularity:
#         config.get("SAMTOOLS_CONTAINER")
#     shell:
#         """
#         samtools sort -@ {threads} -o {output.bam} {input.sam} && \
#         samtools index -@ {threads} {output.bam}
#         """


rule pbmm2:
    input:
        fa = rules.finalize_assembly.output.fa,
        fq = rules.hifiadapterfilt.output.fq
    output:
        bam = temp("results/hifi-mapping/pbmm2/{species}.bam"),
        bai = temp("results/hifi-mapping/pbmm2/{species}.bam.bai")
    threads:
        64
    singularity:
        config.get("PBMM2_CONTAINER")
    resources:
        runtime=45,
        mem_mb=128000,
        cpus_per_task=64
    threads: 64
    params:
        j = 48,
        J = 16,
    log:
        "results/logs/intraspecies_variants/pbmm2/{species}.log"
    shell:
        """
        pbmm2 align {input.fa} {input.fq} {output.bam} \
            --sort --preset HIFI \
            -j {params.j} -J {params.J} \
            --sample {wildcards.species} --rg '@RG\\tID:{wildcards.species}\\tSM:{wildcards.species}' &> {log}
        """

rule calmd_pbmm2:
    input:
        bam = rules.pbmm2.output.bam,
        bai = rules.pbmm2.output.bai,
        g = rules.finalize_assembly.output.fa,
    output:
        bam = "results/hifi-mapping/pbmm2/{species}.calmd.bam",
        bai = "results/hifi-mapping/pbmm2/{species}.calmd.bam.bai"
    threads:
        64
    resources:
        runtime=30,
        mem_mb=128000,
        cpus_per_task=64
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    log: 
        "results/logs/intraspecies_variants/pbmm2/{species}.calmd.log"
    shell:
        """
        samtools calmd -@ {threads} -b {input.bam} {input.g} > {output.bam} 2> {log}
        samtools index -@ {threads} {output.bam}
        """


rule collect_hifi_mapback:
    input:
        #expand("results/hifi-mapping/minimap2/{species}.srt.bam", species=SP),
        #expand("results/hifi-mapping/winnowmap/{species}.srt.bam", species=SP),
        expand("results/hifi-mapping/pbmm2/{species}.calmd.bam", species=SP),
        #expand(rules.mery_count_for_winnowmap.output.txt, species=SP),