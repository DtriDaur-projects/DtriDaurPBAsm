


# -----------------------------------------------------------------------------
# YGS rd 2 repetitive bit array
# -----------------------------------------------------------------------------

rule ygs_final_repetitive_bit_array:
    """
    apparently slow on large contigs, but hasn't been an issue for me so far
    done on primary fa to avoid filtering out kmers that are present in both the primary and
    alternative contigs - if they're present in two copies (1 p + 1 a) they would not be considered
    in the final run step of ygs
    """
    input:
        rules.finalize_assembly.output.fa,
    output:
        fa = "results/ygs-final/{species}/seqs.fa.gz",
        ctg="results/ygs-final/{species}/seqs.ctg_rep.gz",
        gen="results/ygs-final/{species}/seqs.gen_rep.gz",
        partial="results/ygs-final/{species}/seqs.contig_result",
    conda:
        "../envs/ygs.yaml"
    params:
        ygspath = config.get("YGS_SCRIPT"),
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=180,
    shell:
        """
        gzip -c {input} > {output.fa}
        YGSPATH=$(realpath {params.ygspath})
        fname=$(basename {output.fa})
        cd $(dirname {output.fa})
        perl $YGSPATH kmer_size=15 mode=contig contig=$fname 
        """


rule ygs_final_final_run:
    """
    
        cp {input.trace} {output.trace}
    """
    input:
        contig = rules.finalize_assembly.output.fa,
        trace = rules.ygs_female_bit_array.output.trace,
        gen_rep = rules.ygs_final_repetitive_bit_array.output.gen,
        male_trace = rules.ygs_validating_bit_array.output.trace,
    output:
        trace = "results/ygs-final/{species}/female.trace.gz",
        male_trace = "results/ygs-final/{species}/male.trace.gz",
        final="results/ygs-final/{species}/asm_female_male.final_result",
        fa = "results/ygs-final/{species}/asm.fa",
    conda:
        "../envs/ygs.yaml"
    params:
        ygspath = config.get("YGS_SCRIPT"),
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=60*9,
    shell:
        """
        cp {input.trace} {output.trace}
        cp {input.male_trace} {output.male_trace}
        cp {input.contig} {output.fa}
        YGSPATH=$(realpath {params.ygspath})
        cd $(dirname {output.final})
        perl $YGSPATH kmer_size=15 mode=final_run contig=$(basename {output.fa}) trace=$(basename {output.trace}) gen_rep=$(basename {input.gen_rep}) male_trace=$(basename {output.male_trace})
        """

localrules: ygs_final_parse_final_run
rule ygs_final_parse_final_run:
    input:
        rules.ygs_final_final_run.output.final
    output:
        tsv = "results/ygs-final/{species}/{species}.ygs.tsv",
    shell:
        """
        echo 'ctg\ttotal_kmers\tP_SC_UK\tP_VSC_UK' > {output.tsv}
        grep ">" {input} | tr -d '>' | tr -s '[:blank:]' '\t' | cut -f 1,3,8,11 >> {output.tsv}
        """

rule collect_ygs_final_results:
    input:
        expand(rules.ygs_final_parse_final_run.output,species=SP),
