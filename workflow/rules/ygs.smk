
# see Carvalho and Clark, 2013 for details on the pipeline
# https://genome.cshlp.org/content/suppl/2013/09/24/gr.156034.113.DC1/Supplemental_Material_Ykmer_ms_SM.pdf

# and here for the script
#https://genome.cshlp.org/content/23/11/1894/suppl/DC1


# -----------------------------------------------------------------------------
# YGS rd 1 (pre-purge)
# -----------------------------------------------------------------------------


# ----------------
# get female kmers
# ----------------

rule ygs_filter_female_reads_0:
    """
    note that the order of the flags seems to be required to avoid error
    """
    input:
        raw=rules.fastp_trim_female_wgs.output.r1,
    output:
        #unzip=temp("results/assembly/ygs/{species}/female.fastq"),
        jelly="results/assembly/ygs/{species}/female.jelly"
    log:
        "results/logs/ygs_filter_female_short_reads_0/{species}.log"
    singularity:
        "docker://quay.io/biocontainers/kmer-jellyfish:2.3.1--h4ac6f70_1"
    params:
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=128000,
        cpus_per_task=64,
        runtime=180,
    shell:
        """
        jellyfish count --mer-len={params.k} --size=10G --output={output.jelly} --quality-start=33 -C \
            --min-quality=20 --counter-len=4 --threads={resources.cpus_per_task} \
            <(zcat {input.raw}) 2> {log}
        """


rule ygs_filter_female_reads:
    input:
        rules.ygs_filter_female_reads_0.output.jelly
    output:
        tmp = temp("results/assembly/ygs/{species}/female.fasta"),
        fasta = "results/assembly/ygs/{species}/female.fasta.gz",
    log:
        "results/logs/ygs_filter_female_short_reads/{species}.log"
    singularity:
        "docker://quay.io/biocontainers/kmer-jellyfish:2.3.1--h4ac6f70_1"
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=40,
    shell:
        """
        jellyfish dump --lower-count=5 {input} > {output.tmp} 2> {log}
        gzip -k {output.tmp}
        """

rule ygs_female_bit_array:
    input:
        rules.ygs_filter_female_reads.output.fasta,
    output:
        trace="results/assembly/ygs/{species}/female.trace.gz",
        partial="results/assembly/ygs/{species}/female.trace_result",
    conda:
        "../envs/ygs.yaml"
    params:
        ygspath = config.get("YGS_SCRIPT"),
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=40,
    shell:
        """
        YGSPATH=$(realpath {params.ygspath})
        fname=$(basename {input})
        cd $(dirname {input})
        perl $YGSPATH kmer_size={params.k} mode=trace trace=$fname 
        """


# ----------------------------
# male/validating bit array
# ----------------------------

rule ygs_filter_male_pb_reads_0:
    """
    note that the order of the flags seems to be required to avoid error
    """
    input:
        raw=rules.hifiadapterfilt.output.fq,
    output:
        jelly="results/assembly/ygs/{species}/male.jelly"
    log:
        "results/logs/ygs_filter_male_pb_reads_0/{species}.log"
    singularity:
        "docker://quay.io/biocontainers/kmer-jellyfish:2.3.1--h4ac6f70_1"
    params:
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=128000,
        cpus_per_task=64,
        runtime=360,
    shell:
        """
        jellyfish count --mer-len={params.k} --size=10G --output={output.jelly} --quality-start=33 -C \
            --min-quality=20 --counter-len=4 --threads={resources.cpus_per_task} \
            <(zcat {input.raw}) 2> {log}
        """


rule ygs_filter_male_pb_reads:
    """
    difference between here and female is lower-count param
    """
    input:
        rules.ygs_filter_male_pb_reads_0.output.jelly
    output:
        tmp = temp("results/assembly/ygs/{species}/male.fasta"),
        fasta = "results/assembly/ygs/{species}/male.fasta.gz",
    log:
        "results/logs/ygs_filter_male_pb_reads/{species}.log"
    singularity:
        "docker://quay.io/biocontainers/kmer-jellyfish:2.3.1--h4ac6f70_1"
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=40,
    shell:
        """
        jellyfish dump --lower-count=1 {input} > {output.tmp} 2> {log}
        gzip -k {output.tmp}
        """

rule ygs_validating_bit_array:
    input:
        rules.ygs_filter_male_pb_reads.output.fasta,
    output:
        trace="results/assembly/ygs/{species}/male.trace.gz",
        partial="results/assembly/ygs/{species}/male.trace_result",
    conda:
        "../envs/ygs.yaml"
    params:
        ygspath = config.get("YGS_SCRIPT"),
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=40,
    shell:
        """
        YGSPATH=$(realpath {params.ygspath})
        fname=$(basename {input})
        cd $(dirname {input})
        perl $YGSPATH kmer_size={params.k} mode=trace trace=$fname 
        """

# ----------------
# get repetitive bit array
# ----------------

rule ygs_repetitive_bit_array:
    """
    apparently slow on large contigs, but hasn't been an issue for me so far
    done on primary fa to avoid filtering out kmers that are present in both the primary and
    alternative contigs - if they're present in two copies (1 p + 1 a) they would not be considered
    in the final run step of ygs
    """
    input:
        rules.hifiasm.output.primary_fa,
    output:
        fa = "results/assembly/ygs/{species}/seqs.fa.gz",
        ctg="results/assembly/ygs/{species}/seqs.ctg_rep.gz",
        gen="results/assembly/ygs/{species}/seqs.gen_rep.gz",
        partial="results/assembly/ygs/{species}/seqs.contig_result",
    conda:
        "../envs/ygs.yaml"
    params:
        ygspath = config.get("YGS_SCRIPT"),
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=128000,
        cpus_per_task=1,
        runtime=180,
    shell:
        """
        gzip -c {input} > {output.fa}
        YGSPATH=$(realpath {params.ygspath})
        fname=$(basename {output.fa})
        cd $(dirname {output.fa})
        perl $YGSPATH kmer_size={params.k} mode=contig contig=$fname 
        """

# ----------------
# final run
# ----------------
rule ygs_final_run:
    input:
        contig = rules.hifiasm.output.primary_fa,
        # the whole post jbat asm contig = rules.ygs_repetitive_bit_array.output.fa,
        trace = rules.ygs_female_bit_array.output.trace,
        gen_rep = rules.ygs_repetitive_bit_array.output.gen,
        male_trace = rules.ygs_validating_bit_array.output.trace,
    output:
        final="results/assembly/ygs/{species}/asm_female_male.final_result",
        fa = "results/assembly/ygs/{species}/asm.fa",
    conda:
        "../envs/ygs.yaml"
    params:
        ygspath = config.get("YGS_SCRIPT"),
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=60*9,
    shell:
        """
        cp {input.contig} {output.fa}
        YGSPATH=$(realpath {params.ygspath})
        cd $(dirname {output.final})
        perl $YGSPATH kmer_size={params.k} mode=final_run contig=$(basename {output.fa}) trace=$(basename {input.trace}) gen_rep=$(basename {input.gen_rep}) male_trace=$(basename {input.male_trace})
        """

localrules: ygs_parse_final_run
rule ygs_parse_final_run:
    input:
        rules.ygs_final_run.output.final
    output:
        tsv = "results/assembly/ygs/{species}/{species}.ygs.tsv",
    shell:
        """
        echo 'ctg\ttotal_kmers\tP_SC_UK\tP_VSC_UK' > {output.tsv}
        grep ">" {input} | tr -d '>' | tr -s '[:blank:]' '\t' | cut -f 1,3,8,11 >> {output.tsv}
        """

rule separate_contigs_by_ygs:
    input:
        tsv = rules.ygs_parse_final_run.output.tsv,
        fa = rules.hifiasm.output.primary_fa,
    output:
        ytxt="results/assembly/ygs/{species}/y_linked.txt",
        y="results/assembly/ygs/{species}/y_linked.fasta",
        nony="results/assembly/ygs/{species}/non_y.fasta",
    params:
        cutoff = lambda wc: config.get("YGS_CUTOFF").get(wc.species)
    singularity:
        "docker://quay.io/biocontainers/seqkit:2.8.1--h9ee0642_0"
    resources:
        mem_mb=6000,
        cpus_per_task=1,
        runtime=10,
    shell:
        """
        awk -F'\t' '$4 >= {params.cutoff}' {input} | cut -f 1 > {output.ytxt}
        
        seqkit grep -r -n -f {output.ytxt} {input.fa} > {output.y}
        seqkit grep -v -r -n -f {output.ytxt} {input.fa} > {output.nony}
        """

