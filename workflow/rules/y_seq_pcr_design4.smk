rule get_runs_of_y_specific_kmers:
    input:
        bed = "results/kmer_multiplicity/kmer_occupancy_bed_runs/{species}.genome.y-specific_kmers.k18.runs.bed"
    output:
        bed = "results/y_seq_pcr_design4/{species}.y-specific-runs.bed"
    resources:
        mem_mb = 4000,
        cpus_per_task = 1,
        runtime = 5,
    shell:
        """
        awk 'BEGIN {{OFS=FS}} {{if($3-$2 > 100) print}}' {input.bed} > {output.bed}
        """

rule prep_primer3_from_bed:
    input:
        g = rules.finalize_assembly.output.fa,
        bed = rules.get_runs_of_y_specific_kmers.output.bed,
    output:
        boulder="results/y_seq_pcr_design4/boulders/{species}.txt",
    resources:
        mem_mb=10000,
        runtime=10,
        cpus_per_task=1
    threads: 1
    conda:
        "../envs/assembly.yaml"
    script:
        "../scripts/y_seq_pcr_design4/prep_primer3_from_bed.R"
        
rule primer3:
    input:
        boulder = rules.prep_primer3_from_bed.output.boulder,
    output:
        p3 = "results/y_seq_pcr_design4/primer3/{species}.p3"
    resources:
        mem_mb=10000,
        runtime=10,
        cpus_per_task=1
    threads: 1
    singularity:
        config.get("PRIMER3_CONTAINER")
    log:
        "results/logs/y_seq_pcr_design4/primer3/{species}.log"
    shell:
        """
        primer3_core --output={output.p3} --error={log} < {input.boulder}
        """

rule parse_primer3:
    input:
        p3 = rules.primer3.output,
    output:
        tsv = "results/y_seq_pcr_design4/primer3/{species}.tsv",
        ispcr_input = "results/y_seq_pcr_design4/ispcr/{species}.isPCR_input"
    resources:
        mem_mb=40000,
        runtime=40,
        cpus_per_task=1
    threads: 1
    conda:
        "../envs/assembly.yaml"
    script:
        "../scripts/y_seq_pcr_design4/parse_primer3.R"

rule ispcr:
    input:
        ispcr_input = rules.parse_primer3.output.ispcr_input,
        g = rules.finalize_assembly.output.fa
    output:
        bed = "results/y_seq_pcr_design4/ispcr/{species}.bed"
    resources:
        mem_mb=10000,
        runtime=10,
        cpus_per_task=1
    threads: 1
    singularity:
        config.get("ISPCR_CONTAINER")
    log:
        "results/logs/y_seq_pcr_design4/ispcr/{species}.log"
    shell:
        """
        isPcr -out=bed {input.g} {input.ispcr_input} {output.bed}
        """

rule get_ispcr_no_off_target:
    """
    gets ispcr predicted amplicons w/ no off target hits
    """
    input:
        ispcr = rules.ispcr.output.bed,
        g = rules.finalize_assembly.output.fa,
    output:
        bed = "results/y_seq_pcr_design4/ispcr-no-off-target/{species}.bed",
        fa = "results/y_seq_pcr_design4/ispcr-no-off-target/{species}.fa",
    resources:
        mem_mb=10000,
        runtime=20,
        cpus_per_task=1
    threads: 1
    conda:
        "../envs/assembly.yaml"
    script:
        "../scripts/y_seq_pcr_design4/get_ispcr_no_off_target.R"



rule select_y_primer_pairs:
    input:
        primers = rules.parse_primer3.output.tsv,
        ispcr = rules.get_ispcr_no_off_target.output.bed,
        mcov = lambda wc: expand(rules.hifi_coverage_bam_to_bigwig.output.bw,norm="None",species=wc.species),
    output:
        tsv = "results/y_seq_pcr_design4/final/{species}.y_primer_pairs.tsv",
        ispcr_input = "results/y_seq_pcr_design4/final/{species}.y_primer_pairs.isPCR_input"
    conda:
        "../envs/assembly.yaml"
    resources:
        mem_mb=10000,
        runtime=10,
        cpus_per_task=1
    script:
        "../scripts/y_seq_pcr_design4/select_y_primer_pairs.R"

use rule ispcr as ispcr_final with:
    input:
        ispcr_input = rules.select_y_primer_pairs.output.ispcr_input,
        g = rules.finalize_assembly.output.fa
    output:
        bed = "results/y_seq_pcr_design4/final/{species}.bed"
    log:
        "results/logs/y_seq_pcr_design4/ispcr-final/{species}.log"

rule collect_y_seq_pcr_design4:
    input:
        expand(rules.ispcr_final.output.bed, species=SP),


