rule nanostat_pb_raw:
    input:
        fq = lambda wc: config["species"][wc.species].get("pacbio_male"),
    output:
        tsv = "results/read_qc/nanostat/{species}.pb.raw.nanostat.tsv",
    singularity:
        config.get("NANOPACK_CONTAINER")
    resources:
        runtime=60,
        mem_mb=24000,
        cpus_per_task=48
    threads:
        48
    params:
        odir = "results/read_qc/nanostat/",
        fl = "{species}.pb.raw.nanostat.tsv"
    shell:
        """
        mkdir -p {params.odir}
        NanoStat --fastq {input.fq} --threads {threads} -o {params.odir} -n {params.fl} --tsv
        """

rule cramino_hifi:
    input:
        bam = rules.calmd_pbmm2.output.bam,
        bai = rules.calmd_pbmm2.output.bai,
        ref = rules.finalize_assembly.output.fa,
    output:
        txt = "results/qc/cramino_hifi/{species}.cramino.txt",
        arrow = "results/qc/cramino_hifi/{species}.cramino.arrow",
    resources:
        runtime=20,
        mem_mb=24000,
        cpus_per_task=48
    threads:
        48
    singularity:
        config.get("NANOPACK_CONTAINER")
    log:
        "results/logs/read_qc/cramino_hifi/{species}.log"
    shell:
        """
        cramino -t {threads} --arrow {output.arrow} --reference {input.ref} {input.bam} > {output.txt} 2> {log}
        """




rule collect_read_qc:
    input:
        expand(rules.nanostat_pb_raw.output.tsv,species=SP),
        expand(rules.cramino_hifi.output.txt,species=SP),