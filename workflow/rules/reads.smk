# ------------------------------------------------------------------------------
# filtering pacbio
# ------------------------------------------------------------------------------

rule kraken2_pacbio:
    input:
        fq = lambda wc: config["species"][wc.species].get("pacbio_male"),
    output:
        tsv = "results/reads/pacbio_male/{species}.classified.tsv",
        report = "results/reads/pacbio_male/{species}.report.tsv",
    resources:
        runtime=60,
        mem_mb=1000000,
        cpus=64,
        slurm_partition = "mem",
    threads:
        64
    params:
        kraken2_db = config.get("KRAKEN2_DB")
    conda:
        "../envs/kraken2.yaml"
    log:
        "results/logs/kraken2_pacbio/{species}.log"
    shell:
        """
        kraken2 --db {params.kraken2_db} \
            --threads {threads} \
            --report {output.report} \
            --use-names \
            {input.fq} > {output.tsv} 2> {log}
        """

rule get_filtered_read_ids_by_kraken2:
    """
    see script for details about filtering choices
    """
    input:
        tsv = rules.kraken2_pacbio.output.tsv,
    output:
        keepers = "results/reads/pacbio_male/{species}.keepers.txt",
        junk = "results/reads/pacbio_male/{species}.junk.txt",
    resources:
        runtime=60,
        mem_mb=24000,
        cpus=24,
    threads:
        24
    conda:
        "../envs/assembly.yaml"
    script:
        "../scripts/reads/filter_by_kraken2.R"

rule filter_contaminant_reads:
    input:
        fq = lambda wc: config["species"][wc.species].get("pacbio_male"),
        keepers = rules.get_filtered_read_ids_by_kraken2.output.keepers,
    output:
        fq = "results/reads/pacbio_male/{species}.keepers.fastq.gz",
    resources:
        runtime=240,
        mem_mb=8000,
        cpus=1
    envmodules:
        "seqtk/1.3",
    #threads:
    #    64
    #singularity:
        #"docker://quay.io/biocontainers/seqkit:2.8.1--h9ee0642_0"
    shell:
        """
        seqtk subseq {input.fq} {input.keepers} | gzip > {output.fq}
        """
        
rule get_contaminant_reads:
    input:
        fq = lambda wc: config["species"][wc.species].get("pacbio_male"),
        junk = rules.get_filtered_read_ids_by_kraken2.output.junk,
    output:
        fq = "results/reads/pacbio_male/{species}.junk.fastq.gz",
    resources:
        runtime=120,
        mem_mb=8000,
        cpus=1
    resources:
        runtime=120,
        mem_mb=8000,
        cpus=1
    envmodules:
        "seqtk/1.3",
    shell:
        """
        seqtk subseq {input.fq} {input.junk} | gzip > {output.fq}
        """


rule hifiadapterfilt:
    """
    backslashes cause weirdness in the shell command, so make sure there is no trailing
    backslash in config variable 
    https://github.com/sheinasim/HiFiAdapterFilt/blob/master/hifiadapterfilt.sh
    """
    input:
        fq = rules.filter_contaminant_reads.output.fq,
    output:
        blastout = "results/reads/pacbio_male/{species}.keepers.contaminant.blastout",
        blocklist= "results/reads/pacbio_male/{species}.keepers.blocklist",
        fq = "results/reads/pacbio_male/{species}.keepers.filt.fastq.gz",
        stats = "results/reads/pacbio_male/{species}.keepers.stats",
    resources:
        runtime=240,
        mem_mb=48000,
        cpus=64
    #conda:  
    #    "../envs/HifiAdapterFilt.yaml"
    envmodules:
        "bamtools/2.4.0",
        "blast/2.6.0"
    params:
        sh = config.get("HIFIADAPTERFILT_GIT_REPO")
    shadow:
        "minimal"
    shell:
        """
        export PATH=$PATH:{params.sh}
        export PATH=$PATH:{params.sh}/DB
        cp {params.sh}/DB/* $(dirname {input.fq})
        echo $PATH
        cd $(dirname {input.fq})
        hifiadapterfilt.sh -t {resources.cpus} -p $(basename -s .fastq.gz {input.fq})
        """



# ------------------------------------------------------------------------------
# trimming illumina
# ------------------------------------------------------------------------------

rule trimmomatic_hic:
    input:
        r1 = lambda wc: config["species"][wc.species].get("hic_mixed").get("r1"),
        r2 = lambda wc: config["species"][wc.species].get("hic_mixed").get("r2"),
    output:
        r1concat = temp("results/reads/hic_mixed/{species}_r1.concat.fastq.gz"),
        r2concat = temp("results/reads/hic_mixed/{species}_r2.concat.fastq.gz"),
        r1p="results/reads/hic_mixed/{species}_r1.trimmed.fastq.gz",
        r2p="results/reads/hic_mixed/{species}_r2.trimmed.fastq.gz",
        r1u=temp("results/reads/hic_mixed/{species}_r1.trimmed.unpaired.fastq.gz"),
        r2u=temp("results/reads/hic_mixed/{species}_r2.trimmed.unpaired.fastq.gz"),
    threads:
        32
    resources:
        runtime=480,
        mem_mb=12000,
        cpus=32
    singularity:
        config.get("TRIMMOMATIC_CONTAINER")
    params:
        trimmo_arg = config.get("extra_tool_args").get("trimmomatic_hic")
    shell:
        """
        cat {input.r1} > {output.r1concat} &&
        cat {input.r2} > {output.r2concat} &&
        trimmomatic PE -threads {threads} -phred33 {output.r1concat} {output.r2concat} {output.r1p} {output.r1u} {output.r2p} {output.r2u} {params.trimmo_arg}
        """

rule fastp_trim_female_wgs:
    """
    We trimmed reads from the combined fastqs for each library with fastp with
    default parameters.
    """
    input:
        r1=lambda wc: config.get("species")[wc.species].get("wgs_female").get("r1"),
        r2=lambda wc: config.get("species")[wc.species].get("wgs_female").get("r2"),
    output:
        r1 = "results/reads/wgs_female/{species}_r1.trimmed.fq.gz",
        r2 = "results/reads/wgs_female/{species}_r2.trimmed.fq.gz",
        html = "results/reads/wgs_female/{species}_fastp.html",
        json = "results/reads/wgs_female/{species}_fastp.json"
    threads:
        6
    resources:
        runtime=60,
        mem_mb=64000,
        cpus=4
    singularity:
        config.get("FASTP_CONTAINER")
    priority: 3
    shell:
        """
        fastp --in1 {input.r1} --in2 {input.r2} \
        --out1 {output.r1} --out2 {output.r2} \
        -j {output.json} -h {output.html} \
        -w {threads} -L -R {wildcards.species}_fastp
        """

localrules: get_other_strain_fqs
rule get_other_strain_fqs:
    params:
        r1 = lambda wc: config.get("OTHER_STRAIN_SEQUENCING")[wc.species][wc.strain].get("r1"),
        r2 = lambda wc: config.get("OTHER_STRAIN_SEQUENCING")[wc.species][wc.strain].get("r2")
    output:
        r1 = temp("results/reads/wgs_other_strain/{species}_{strain}_r1.fq.gz"),
        r2 = temp("results/reads/wgs_other_strain/{species}_{strain}_r2.fq.gz")
    shell:
        """
        wget -O {output.r1} {params.r1} && 
        wget -O {output.r2} {params.r2} 
        """


rule fastp_trim_other_strain_wgs:
    input:
        r1= rules.get_other_strain_fqs.output.r1,
        r2 = rules.get_other_strain_fqs.output.r2
    output:
        r1 = "results/reads/wgs_other_strain/{species}_{strain}_r1.trimmed.fq.gz",
        r2 = "results/reads/wgs_other_strain/{species}_{strain}_r2.trimmed.fq.gz",
        html = "results/reads/wgs_other_strain/{species}_{strain}_fastp.html",
        json = "results/reads/wgs_other_strain/{species}_{strain}_fastp.json"        
    threads:
        6
    resources:
        runtime=60,
        mem_mb=64000,
        cpus=4
    singularity:
        config.get("FASTP_CONTAINER")
    shell:
        """
        fastp --in1 {input.r1} --in2 {input.r2} \
        --out1 {output.r1} --out2 {output.r2} \
        -j {output.json} -h {output.html} \
        -w {threads} -L -R {wildcards.species}_{wildcards.strain}_fastp
        """



rule fastp_trim_rnaseq:
    """
    We trimmed reads from the fastqs for each library with fastp
    """
    input:
        r1=lambda wc: config["TOTAL_RNASEQ"].get(wc.species).get(wc.tissue).get(wc.rep).get("r1"),
        r2=lambda wc: config["TOTAL_RNASEQ"].get(wc.species).get(wc.tissue).get(wc.rep).get("r2")
    output:
        r1 = "results/reads/total_rnaseq_fastp/{species}_{tissue}_{rep}_1.fq.gz",
        r2 = "results/reads/total_rnaseq_fastp/{species}_{tissue}_{rep}_2.fq.gz",
        html = "results/reads/total_rnaseq_fastp/{species}_{tissue}_{rep}_fastp.html",
        json = "results/reads/total_rnaseq_fastp/{species}_{tissue}_{rep}_fastp.json"
    threads:
        12
    resources:
        runtime=60,
        mem_mb=20000,
        cpus=12
    singularity:
        #"docker://quay.io/biocontainers/fastp:0.22.0--h2e03b76_0"
        config.get("FASTP_CONTAINER")
    shell:
        """
        fastp --in1 {input.r1} --in2 {input.r2} \
        --out1 {output.r1} --out2 {output.r2} \
        -j {output.json} -h {output.html} \
        -w {threads} -L -R {wildcards.species}_{wildcards.tissue}_{wildcards.rep}_fastp
        """

# ------------------------------------------------------------------------------
# generic concat/copying
# ------------------------------------------------------------------------------

rule cat_ultralong:
    """
    combine multiple ont ul runs into one file
    """
    input:
        fq = lambda wc: config["species"][wc.species].get("ultralong_male"),
    output:
        fq = "results/reads/ultralong_male/{species}.fastq.gz",
    resources:
        time=480,
    shell:
        """
        cat {input.fq} > {output.fq}
        """


