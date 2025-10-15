rule bundle_cleaned_pb_reads:
    input:
        expand(rules.hifiadapterfilt.output.fq,species=SP),
        expand(rules.hifiadapterfilt.output.stats,species=SP),
        expand(rules.get_contaminant_reads.output.fq,species=SP),
        expand(rules.get_filtered_read_ids_by_kraken2.output,species=SP),
        expand(rules.kraken2_pacbio.output.report,species=SP),
    output:
        directory("results/DtriDaurPBAsm_bundle/hifi/")
    shell:
        """
        mkdir -p {output}
        cp {input} {output}
        """

# -----------------------------------------------------------------------------
# assembly, scaffolding, and reads
# -----------------------------------------------------------------------------
rule bundle_assembly:
    input:
        rules.hifiasm.output,
    output:
        directory("results/DtriDaurPBAsm_bundle/assembly/hifiasm/{species}")
    shell:
        """
        mkdir -p {output}
        cp {input} {output}
        """

rule bundle_scaffolding:
    input:
        rules.finalize_post_JBAT.output,
        rules.postJBAT_final_agp_to_bed.output,
        rules.get_JBAT_files_post_yahs.output,
        rules.get_JBAT_hic_post_yahs.output,
    output:
        directory("results/DtriDaurPBAsm_bundle/assembly/yahs/{species}")
    shell:
        """
        mkdir -p {output}
        cp {input} {output}
        """

rule bundle_final_haplotig_check:
    input:
        rules.align_nonplaced_to_muller.output,
        rules.align_y_to_muller.output,
        rules.align_nonplaced_to_y.output,
        rules.final_haplotig_sanity_check.output,
    output:
        directory("results/DtriDaurPBAsm_bundle/assembly/final_haplotig_sanity_check/{species}")
    shell:
        """
        mkdir -p {output}
        cp {input} {output}
        """

rule bundle_final_assemblies:
    input:
        rules.finalize_assembly.output,
        rules.get_contig_joinpoints.output,
    output:
        directory("results/DtriDaurPBAsm_bundle/assembly/final/{species}")
    shell:
        """
        mkdir -p {output}
        cp {input} {output}
        """


rule bundle_final_hic:
    input:
        "results/assembly/simple_hic/final-{species}_genome/{species}.hic"
    output:
        "results/DtriDaurPBAsm_bundle/assembly/hic/{species}.hic"
    shell:
        "cp {input} {output}"



rule bundle_final_ygs:
    input:
        rules.ygs_final_parse_final_run.output.tsv
    output:
        "results/DtriDaurPBAsm_bundle/assembly/ygs/{species}.ygs.tsv"
    shell:
        "cp {input} {output}"
        

# -----------------------------------------------------------------------------
# qc
# -----------------------------------------------------------------------------

rule bundle_pb_qc:
    input:
        rules.nanostat_pb_raw.output,
        rules.cramino_hifi.output,
    output:
        directory("results/DtriDaurPBAsm_bundle/qc/reads/{species}")
    shell:
        """
        mkdir -p {output}
        cp {input} {output}
        """

rule bundle_contiguity_qc:
    input:
        rules.seqfu2_stats.output.tsv,
    output:
        "results/DtriDaurPBAsm_bundle/qc/contiguity/{species}.seqfu2.tsv"
    shell:
        "cp {input} {output}"

rule bundle_completeness_qc:
    input:
        rules.compleasm_run.output,
    output:
        directory("results/DtriDaurPBAsm_bundle/qc/compleasm/{species}")
    shell:
        """
        mkdir -p {output}
        cp -r {input} {output}
        """
    
rule bundle_correctness_qc:
    input:
        final= rules.merqury.output.o,
        pa = rules.merqury_primary_alternate.output.o,
    output:
        final = directory("results/DtriDaurPBAsm_bundle/qc/merqury-final/{species}"),
        pa = directory("results/DtriDaurPBAsm_bundle/qc/merqury-pa/{species}")
    shell:
        """
        mkdir -p {output.final}
        mkdir -p {output.pa}
        rsync --exclude '*.meryl' {input.final}/* {output.final}
        rsync --exclude '*.meryl' {input.pa}/* {output.pa}
        """

rule bundle_coverage_qc:
    input:
       "results/qc/coverage/{species}.hifi.None.bw",
        "results/qc/coverage/{species}-{species}-female-vs-{species}.illumina.None.bw",
    output:
        directory("results/DtriDaurPBAsm_bundle/qc/coverage/{species}"),
    shell:
        """
        mkdir -p {output}
        cp {input} {output}
        """

# -----------------------------------------------------------------------------
# y pcr
# -----------------------------------------------------------------------------

rule bundle_y_pcr:
    input:
        rules.collect_y_seq_pcr_design4.input,
    output:
        directory("results/DtriDaurPBAsm_bundle/y_pcr/"),
    shell:
        "cp -r results/y_seq_pcr_design4 {output}"

rule bundle_kmer_multiplicity:
    input:
        expand("results/kmer_multiplicity/multiplicity_wig/{species}.genome.genome_kmers.k{k_for_mult}.bw",species=SP,k_for_mult=31),
        expand( "results/kmer_multiplicity/kmer_occupancy_bed_runs/{species}.genome.{x}_kmers.k{k_for_mult}.runs.bed",x=["y-specific"],species=SP,k_for_mult=18),
        expand(rules.summarise_kmer_counts.output,genome=list(config.get("OTHER_SPECIES_ASSEMBLIES").keys()) + SP,k_for_mult=K_FOR_MULT),
    output:
        directory("results/DtriDaurPBAsm_bundle/kmer_multiplicity/"),
    shell:
        """
        mkdir -p {output}
        cp {input} {output}
        """        

# -----------------------------------------------------------------------------
# mito
# -----------------------------------------------------------------------------

rule bundle_mitoz_results:
    input:
        rules.mitoz.output.odir,
    output:
        directory("results/DtriDaurPBAsm_bundle/mitoz/{species}")
    shell:
        """
        mkdir -p {output}
        cp -r {input} {output}
        """

localrules: rulegraph
rule rulegraph:
    output:
        "results/DtriDaurPBAsm_bundle/rulegraph.png"
    shell:
        """
        snakemake --rulegraph | dot -Gdpi=300 -Tpng > {output}
        """

rule bundle:
    input:
        rules.bundle_cleaned_pb_reads.output,
        rules.bundle_y_pcr.output,
        rules.bundle_kmer_multiplicity.output,
        expand(rules.bundle_assembly.output,species=SP),
        expand(rules.bundle_scaffolding.output,species=SP),
        expand(rules.bundle_final_haplotig_check.output,species=SP),
        expand(rules.bundle_final_hic.output,species=SP),
        expand(rules.bundle_final_assemblies.output,species=SP),
        expand(rules.bundle_final_ygs.output,species=SP),
        expand(rules.bundle_pb_qc.output,species=SP),
        expand(rules.bundle_contiguity_qc.output,species=SP),
        expand(rules.bundle_completeness_qc.output,species=SP),
        expand(rules.bundle_correctness_qc.output,species=SP),
        expand(rules.bundle_coverage_qc.output,species=SP),
        rules.rulegraph.output,
        expand(rules.bundle_mitoz_results.output,species=SP),
    output:
        "results/DtriDaurPBAsm_bundle.tar.gz"
    resources:
        mem_mb=16000,
        runtime=120,
        cpus_per_task=64
    threads:
        64
    shell:
        "tar -cf - results/$(basename {output} .tar.gz) | pigz -11 -p {threads} > {output}"