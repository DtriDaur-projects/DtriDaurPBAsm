rule purge_haplotigs_generic_align_hifi:
    """
    align hifi reads to primary and alternate contigs
    because we often get alternate apparent alt haps in the primary contigs from hifiasm
    """
    input:
        pa = branch(evaluate("{pht} == 'A'"),
            rules.hifiasm.output.primary_fa,
            branch(evaluate("{pht} == 'Y'"),
                rules.separate_contigs_by_ygs.output.y,
                branch(evaluate("{pht} == 'NY1'"),
                    rules.separate_contigs_by_ygs.output.nony,
                        branch(evaluate("{pht} == 'NYF'"),
                            "results/assembly/ygs2/{species}/non_y.fasta",
                            branch(evaluate("{pht} == 'YF'"),
                                "results/assembly/ygs2/{species}/y_linked.fasta",
                                None
                            )
                        )
                )
            )),
        pb = rules.hifiadapterfilt.output.fq,
    output:
        sam = temp("results/assembly/purge_haplotigs/{pht}/{species}/hifi_to_raw_ctgs.sam")
    threads:
        64
    singularity:
        config.get("MINIMAP2_CONTAINER")
    resources:
        runtime=180,
        mem_mb=64000,
        cpus_per_task=64
    shell:
        """
        minimap2 -t {threads} -ax map-hifi {input.pa} {input.pb} --secondary=no > {output.sam}
        """

rule purge_haplotigs_generic_sort_aligned_hifi:
    input:
        sam = rules.purge_haplotigs_generic_align_hifi.output.sam
    output:
        bam = temp("results/assembly/purge_haplotigs/{pht}/{species}/hifi_to_raw_ctgs.bam"),
        bai = temp("results/assembly/purge_haplotigs/{pht}/{species}/hifi_to_raw_ctgs.bam.bai")
    threads:
        64
    resources:
        runtime=240,
        mem_mb=64000,
        cpus_per_task=64
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    shell:
        """
        samtools sort -@ {threads} -o {output.bam} {input.sam} && \
        samtools index -@ {threads} {output.bam}
        """

rule purge_haplotigs_generic_hist:
    input:
        bam = rules.purge_haplotigs_generic_sort_aligned_hifi.output.bam,
        g = branch(evaluate("{pht} == 'A'"),
            rules.hifiasm.output.primary_fa,
            branch(evaluate("{pht} == 'Y'"),
                rules.separate_contigs_by_ygs.output.y,
                branch(evaluate("{pht} == 'NY1'"),
                    rules.separate_contigs_by_ygs.output.nony,
                        branch(evaluate("{pht} == 'NYF'"),
                            "results/assembly/ygs2/{species}/non_y.fasta",
                            branch(evaluate("{pht} == 'YF'"),
                                "results/assembly/ygs2/{species}/y_linked.fasta",
                                None
                            )
                        )
                )
            )),
    output:
        gencov = "results/assembly/purge_haplotigs/{pht}/{species}/bam.gencov",
        hist = "results/assembly/purge_haplotigs/{pht}/{species}/bam.histogram.png",
    shadow: "shallow"
    threads:
        64
    resources:
        runtime=60,
        mem_mb=24000,
        cpus_per_task=64
    singularity:
        config.get("PURGEHAPLOTIGS_CONTAINER")
    shell:
        """
        purge_haplotigs hist -b {input.bam} -g {input.g} -t {threads} -d 400
        mv $(basename {input.bam}).gencov {output.gencov} && \
        mv $(basename {input.bam}).histogram.png {output.hist}
        rm -rf tmp_purge_haplotigs
        """

rule purge_haplotigs_generic_cov:
    input:
        gencov = rules.purge_haplotigs_generic_hist.output.gencov
    output:
        covstats = "results/assembly/purge_haplotigs/{pht}/{species}/bam.covstats.csv"
    singularity:
        config.get("PURGEHAPLOTIGS_CONTAINER")
    resources:
        runtime=5,
        mem_mb=10000,
        cpus_per_task=1
    params:
        low = lambda wc: config.get("PURGEHAP{p}_LOW_CUT".format(p=wc.pht)).get(wc.species),
        med = lambda wc: config.get("PURGEHAP{p}_MED_CUT".format(p=wc.pht)).get(wc.species),
        hi = lambda wc: config.get("PURGEHAP{p}_HI_CUT".format(p=wc.pht)).get(wc.species),
    shell:
        """
        purge_haplotigs cov -i {input.gencov} \
            -l {params.low} -m {params.med} -h {params.hi} \
            -o {output.covstats}
        """

rule purge_haplotigs_generic_purge:
    input:
        covstats = rules.purge_haplotigs_generic_cov.output.covstats,
        g = branch(evaluate("{pht} == 'A'"),
            rules.hifiasm.output.primary_fa,
            branch(evaluate("{pht} == 'Y'"),
                rules.separate_contigs_by_ygs.output.y,
                branch(evaluate("{pht} == 'NY1'"),
                    rules.separate_contigs_by_ygs.output.nony,
                        branch(evaluate("{pht} == 'NYF'"),
                            "results/assembly/ygs2/{species}/non_y.fasta",
                            branch(evaluate("{pht} == 'YF'"),
                                "results/assembly/ygs2/{species}/y_linked.fasta",
                                None
                            )
                        )
                )
            )),
    output:
        purged = "results/assembly/purge_haplotigs/{pht}/{species}/purged.fasta",
        haplotigs = "results/assembly/purge_haplotigs/{pht}/{species}/purged.haplotigs.fasta",
        artefacts = "results/assembly/purge_haplotigs/{pht}/{species}/purged.artefacts.fasta",
        reas = "results/assembly/purge_haplotigs/{pht}/{species}/purged.reassignments.tsv",
        ctg_a_log = "results/assembly/purge_haplotigs/{pht}/{species}/purged.contig_associations.log",
    singularity:
        config.get("PURGEHAPLOTIGS_CONTAINER")
    resources:
        runtime=50,
        mem_mb=48000,
        cpus_per_task=32
    shadow: "shallow"
    params:
        pfx = "results/assembly/purge_haplotigs/{pht}/{species}/purged",
        a = lambda wc: config.get("PURGEHAP{p}_ALIGN_COV".format(p=wc.pht)).get(wc.species),
    threads:
        32
    shell:
        """
        purge_haplotigs purge -g {input.g} -c {input.covstats} \
            -a {params.a} \
            -t {threads} -o {params.pfx}
        """



# ------------------------------------------------------------------------------
# coarse misjoin detection on purged assembly
# this is done post-purge because otherwise we'd have many haplotig-to-haplotig alignments
# this way we can assume that large alignments between contigs are misjoined chunks of haplotypes
# ------------------------------------------------------------------------------


rule align_hifi_post_purge_NY1:
    """
    align hifi reads to primary and alternate contigs
    because we often get alternate apparent alt haps in the primary contigs from hifiasm
    """
    input:
        pa = "results/assembly/purge_haplotigs/NY1/{species}/purged.fasta",
        pb = rules.hifiadapterfilt.output.fq,
    output:
        sam = temp("results/assembly/purge_haplotigs/NY1/{species}/hifi_to_purged_ctgs.sam")
    threads:
        64
    singularity:
        config.get("MINIMAP2_CONTAINER")
    resources:
        runtime=120,
        mem_mb=64000,
        cpus_per_task=64
    shell:
        """
        minimap2 -t {threads} -ax map-hifi {input.pa} {input.pb} --secondary=no > {output.sam}
        """

rule sort_aligned_hifi_post_purge_NY1:
    input:
        sam = rules.align_hifi_post_purge_NY1.output.sam
    output:
        bam = temp("results/assembly/purge_haplotigs/NY1/{species}/hifi_to_purged_ctgs.bam"),
        bai = temp("results/assembly/purge_haplotigs/NY1/{species}/hifi_to_purged_ctgs.bam.bai")
    threads:
        64
    resources:
        runtime=120,
        mem_mb=64000,
        cpus_per_task=64
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    shell:
        """
        samtools sort -@ {threads} -o {output.bam} {input.sam} && \
        samtools index -@ {threads} {output.bam}
        """

rule pb_mosdepth_post_purge_NY1:
    """
    https://www.biostars.org/p/270090/#270997
    """
    input:
        bam = rules.sort_aligned_hifi_post_purge_NY1.output.bam,
        bai = rules.sort_aligned_hifi_post_purge_NY1.output.bai,
    output:
        multiext('results/assembly/purge_haplotigs/NY1/{species}/hifi_to_purged_ctgs','.mosdepth.global.dist.txt',".mosdepth.summary.txt",".quantized.bed.gz",".quantized.bed.gz.csi")
    threads:
        48
    resources:
        runtime=20,
        mem=48000,
        cpus_per_task=48
    params:
        pfx = "results/assembly/purge_haplotigs/NY1/{species}/hifi_to_purged_ctgs"
    singularity:
        config.get("MOSDEPTH_CONTAINER")
    priority: 3
    shell:
        """
        export MOSDEPTH_Q0=POSSIBLE_BREAK
        export MOSDEPTH_Q1=QUESTIONABLE
        export MOSDEPTH_Q2=EXPECTED
        export MOSDEPTH_Q3=HIGH_COVERAGE
        mosdepth -n -t {threads} -F 1796 -x --quantize 0:2:30:175: --mapq 3 \
            {params.pfx} {input.bam}
        """



rule coarse_misjoins_in_purged_NY1:
    """
    inspired by "Measuring interhchromosomal joins" in the methods of https://www.nature.com/articles/s41586-023-05896-x
    """
    input:
        fa = "results/assembly/purge_haplotigs/NY1/{species}/purged.fasta",
    output:
        paf = "results/assembly/purge_haplotigs/NY1/{species}/purged.self.paf",
        misjoins = "results/assembly/purge_haplotigs/NY1/{species}/purged.possible-misjoined-blocks.bed"
    singularity:
        config.get("MINIMAP2_CONTAINER")
    threads:
        64 
    resources:
        runtime=10,
        mem_mb=24000,
        cpus_per_task=64
    params:
        size = lambda wc: config.get("COARSE_MISJOIN_SIZE").get(wc.species),
    shell:
        """
        minimap2 -t{threads} -D -xasm10 {input.fa} {input.fa} > {output.paf}
        cat {output.paf} | awk '{{ if (($4 - $3) >= {params.size} && $1!=$6) print $0 }}' | cut -f 1,3,4 > {output.misjoins}
        """
    
rule split_coarse_misjoins_NY1:
    input:
        md = rules.pb_mosdepth_post_purge_NY1.output[2],
        bed = rules.coarse_misjoins_in_purged_NY1.output.misjoins,
        fa = "results/assembly/purge_haplotigs/NY1/{species}/purged.fasta",
        paf = rules.coarse_misjoins_in_purged_NY1.output.paf,
    output:
        fa = "results/assembly/purge_haplotigs/NY1/{species}/split.fasta",
        bed = "results/assembly/purge_haplotigs/NY1/{species}/filtered_splits_on_purged_contigs.bed"
    params:
        cmj = lambda wc: config.get("COARSE_MISJOIN_SIZE").get(wc.species),
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1
    conda:
        "../envs/assembly.yaml"
    script:
        "../scripts/tweak_assembly/split_on_coarse_misjoins.R"
