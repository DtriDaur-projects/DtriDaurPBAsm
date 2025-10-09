rule hifiasm:
    input:
        hifi = rules.hifiadapterfilt.output.fq,
        hic_r1 = "results/reads/hic_mixed/{species}_r1.trimmed.fastq.gz",
        hic_r2 = "results/reads/hic_mixed/{species}_r2.trimmed.fastq.gz",
        #ul = lambda wc: rules.filter_ultralong.output.fq if config["species"].get(wc.species).get("ultralong_male") else [''],
        ul = lambda wc:  branch(config["species"].get(wc.species).get("ultralong_male"),rules.cat_ultralong.output.fq,None),
    output:
        primary = "results/assembly/hifiasm/{species}/asm.hic.p_ctg.gfa",
        alternate = "results/assembly/hifiasm/{species}/asm.hic.a_ctg.gfa",
        hap1 = "results/assembly/hifiasm/{species}/asm.hic.hap1.p_ctg.gfa",
        hap2 = "results/assembly/hifiasm/{species}/asm.hic.hap2.p_ctg.gfa",
        primary_fa = "results/assembly/hifiasm/{species}/asm.hic.p_ctg.fasta",
        alternate_fa = "results/assembly/hifiasm/{species}/asm.hic.a_ctg.fasta",
        pa_fasta = "results/assembly/hifiasm/{species}/asm.hic.pa_ctg.fasta",
        hap1_fa = "results/assembly/hifiasm/{species}/asm.hic.hap1.p_ctg.fasta",
        hap2_fa = "results/assembly/hifiasm/{species}/asm.hic.hap2.p_ctg.fasta",
    params:
        args = lambda wc: config["extra_tool_args"].get("hifiasm"),
        opfx = "results/assembly/hifiasm/{species}",
        ul = lambda wc: "--ul results/reads/ultralong_male/{s}.fastq.gz".format(s=wc.species) if config["species"].get(wc.species).get("ultralong_male") else ""
    threads: 48
    resources:
        runtime=840,
        mem_mb=128000,
        cpus_per_task=48
    singularity:
        config.get("HIFIASM_CONTAINER")
    log:
        out = "results/logs/hifiasm.{species}.out",
        err = "results/logs/hifiasm.{species}.err"
    shell:
        """
        mkdir -p {params.opfx} &&

        hifiasm -o {params.opfx}/asm \
            --primary \
            -t {threads} \
            {params.ul} \
            --h1 {input.hic_r1} --h2 {input.hic_r2} \
            {params.args} \
            {input.hifi} > \
            {log.out} 2> {log.err} &&

        awk '/^S/{{print ">"$2;print $3}}' {output.primary} > {output.primary_fa} &&
        awk '/^S/{{print ">"$2;print $3}}' {output.alternate} > {output.alternate_fa} &&
        awk '/^S/{{print ">"$2;print $3}}' {output.hap1} > {output.hap1_fa} &&
        awk '/^S/{{print ">"$2;print $3}}' {output.hap2} > {output.hap2_fa} &&
        cat {output.primary_fa} {output.alternate_fa} > {output.pa_fasta}
        """
# ------------------------------------------------------------------------------
# ygs for y chrom classification
# ------------------------------------------------------------------------------

"""
see long pipeline for ygs is in ygs.smk
"""
include: "ygs.smk"

# ------------------------------------------------------------------------------
# purging
# ------------------------------------------------------------------------------

"""
see long pipeline for multiple rounds of purging in purge.smk
"""
include: "purge.smk"


# ------------------------------------------------------------------------------
# combine purged + ylinked
# ------------------------------------------------------------------------------

# def has_misjoins(wildcards):
#     fl = checkpoints.coarse_misjoins_in_purged_NY1.get(species=wildcards.species).output.misjoins
#     with open(fl) as f:
#         return len(f.readlines()) > 0

localrules: combine_purged_ylinked

rule combine_purged_ylinked:
    input:
        nony = "results/assembly/purge_haplotigs/NY1/{species}/split.fasta",
        ylinked = "results/assembly/purge_haplotigs/Y/{species}/purged.fasta",
    output:
        fa = "results/assembly/combined_purged_ylinked/{species}/y_and_other_ctgs.fasta"
    shell:
        """
        cat {input.nony} {input.ylinked} > {output.fa}
        """



# ------------------------------------------------------------------------------
# run yahs on purged assembly
# ------------------------------------------------------------------------------



rule yahs_scaffold:
    input:
        fa = rules.combine_purged_ylinked.output.fa,
        fai = rules.combine_purged_ylinked.output.fa + ".fai",
        bam = "results/assembly/simple_hic/combined_purged_ylinked-y_and_other_ctgs/{species}.nsorted.markdup.bam",
    output:
        multiext(f"results/assembly/yahs/{{species}}/scaffolded",".bin",".fasta","_scaffolds_final.agp")
        #odir = directory("results/assembly/yahs/{species}/"),
    params:
        pfx = "results/assembly/yahs/{species}/scaffolded",
        q = lambda wc: config.get("YAHS_QUALITY_CUTOFF").get(wc.species),
    threads:
        2
    resources:
        runtime=60,
        mem_mb=24000,
        cpus_per_task=2
    log:
        out = "results/logs/yahs.{species}.out",
        err = "results/logs/yahs.{species}.err"
    singularity:
        config.get("YAHS_CONTAINER")
    shell:
        """
        mkdir -p $(dirname {params.pfx}) &&
        yahs {input.fa} {input.bam} -o {params.pfx} -q {params.q} > {log.out} 2> {log.err} &&
        cp {params.pfx}_scaffolds_final.fa {output[1]}
        """

# ------------------------------------------------------------------------------
# set up JBAT files for manual curation
# in theory, if everything above this is deteministic, this wont need to be rerun
# because the subsequent finalization step will only use the yahs assembly
# and the .assembly file created via Juicebox assembly tools (JBAT) manually
# ------------------------------------------------------------------------------

rule get_JBAT_files_post_yahs:
    """
    make files for local manual curation with juicebox
    """
    input:
        fa = rules.combine_purged_ylinked.output.fa,
        fai = rules.combine_purged_ylinked.output.fa + ".fai",
        agp = rules.yahs_scaffold.output[2],
        binfile = rules.yahs_scaffold.output[0],
    output:
        assembly = "results/assembly/JBAT_post_yahs/{species}/{species}_postYAHS.assembly",
        assemblyagp = "results/assembly/JBAT_post_yahs/{species}/{species}_postYAHS.assembly.agp",
        liftoveragp = "results/assembly/JBAT_post_yahs/{species}/{species}_postYAHS.liftover.agp",
        pairs = "results/assembly/JBAT_post_yahs/{species}/{species}_postYAHS.txt",
        log ="results/assembly/JBAT_post_yahs/{species}/{species}_postYAHS.log"
    params:
        odir = "results/assembly/JBAT_post_yahs/{species}/"
    resources:
        runtime=40,
        mem_mb=24000,
        cpus_per_task=1
    threads:
        1
    singularity:
        config.get("YAHS_CONTAINER")
    shell:
        """
        mkdir -p {params.odir} &&
        juicer pre -a -o {params.odir}/{wildcards.species}_postYAHS {input.binfile} {input.agp} {input.fai} > \
            {output.log} 2>&1
        """

rule get_JBAT_hic_post_yahs:
    """
    make a .hic file for manual curation - distinction here is that everything is on one megascaffold
    this may require old juicertools: https://github.com/c-zhou/yahs/issues/81
    https://github.com/aidenlab/juicer/wiki/Download#version-199
    """
    input:
        fai = rules.combine_purged_ylinked.output.fa + ".fai",
        log = rules.get_JBAT_files_post_yahs.output.log,
        pairs = rules.get_JBAT_files_post_yahs.output.pairs,
    output:
        hic = "results/assembly/JBAT_post_yahs/{species}/{species}_forJBAT.hic",
    threads:
        64
    resources:
        runtime=40,
        mem_mb=32000,
        cpus_per_task=64
    envmodules:
        "java/1.8.0_362",
    params:
        juicertools = config.get("JUICERTOOLS_NEW"),
    shell:
        """
        java -Xmx92g -jar {params.juicertools} pre \
            -j {threads} \
            {input.pairs} \
            {output.hic} \
            <(cat {input.log} | grep PRE_C_SIZE | awk '{{print $2" "$3}}')
        """

# ------------------------------------------------------------------------------
# finalize assembly
# ------------------------------------------------------------------------------

rule finalize_post_JBAT:
    """
    make a post-manual review assembly
    requires the .assembly file from JBAT
    the path can be specified in config/config.yaml and should be in resources/
    """
    input:
        contigfa = rules.combine_purged_ylinked.output.fa,
        yahsfa = rules.yahs_scaffold.output[1],
        agp = rules.yahs_scaffold.output[2],
        hic = rules.get_JBAT_hic_post_yahs.output.hic,
        assembly = rules.get_JBAT_files_post_yahs.output.assembly,
        assemblyagp = rules.get_JBAT_files_post_yahs.output.assemblyagp,
        liftoveragp = rules.get_JBAT_files_post_yahs.output.liftoveragp,
        reviewassembly = lambda wc: config.get("JBAT_REVIEW_ASSEMBLY").get(wc.species),
    output:
        finalagp = "results/assembly/JBAT_post_yahs/{species}/postJBAT.agp",
        finalfa = "results/assembly/JBAT_post_yahs/{species}/postJBAT.fasta",
    params:
        odir = "results/assembly/JBAT_post_yahs/{species}/"
    resources:
        runtime=20,
        mem_mb=16000,
        cpus_per_task=1
    singularity:
        config.get("YAHS_CONTAINER")
    shell:
        """
        juicer post -o {params.odir}/{wildcards.species} {input.reviewassembly} {input.liftoveragp} {input.contigfa} &&
        mv {params.odir}/{wildcards.species}.FINAL.fa {output.finalfa} &&
        mv {params.odir}/{wildcards.species}.FINAL.agp {output.finalagp}
        """

localrules: postJBAT_final_agp_to_bed
rule postJBAT_final_agp_to_bed:
    input:
        agp = rules.finalize_post_JBAT.output.finalagp,
    output:
        bed = "results/assembly/JBAT_post_yahs/{species}/{species}.postJBAT.agp.bed"
    shell:
        """
        awk '$5 != "N" {{$2=$2 - 1; $4=$9; $5=$5 "_" $6 "_" $7 "_" $8 ;OFS="\t";print $1,$2,$3,$5,$4}}' \
        {input.agp} \
        > {output.bed}
        """

# ------------------------------------------------------------------------------
# get probably y-linked scaffolds
# ------------------------------------------------------------------------------

include: "ygs-rd2.smk"
# purging will also run again here


rule combine_purged_ylinked_final:
    input:
        nony = "results/assembly/purge_haplotigs/NYF/{species}/purged.fasta",
        ylinked = "results/assembly/purge_haplotigs/YF/{species}/purged.fasta",
    output:
        fa = "results/assembly/combined_purged_ylinked_final/{species}/y_and_other_scaffs.fasta"
    shell:
        """
        cat {input.nony} {input.ylinked} > {output.fa}
        """



# ------------------------------------------------------------------------------
# initial qc and breakpoint id with inspector
# ------------------------------------------------------------------------------

rule inspector:
    """
    Add the following to use prior assemblies
    --ref {input.prior_assembly}
    prior_assembly = lambda wc: config.get("PRIOR_ASSEMBLIES").get(wc.species),
    conda rqd if using prior assemblies
    """
    input:
        cand = rules.combine_purged_ylinked_final.output.fa,
        longreads = rules.hifiadapterfilt.output.fq,
    output:
        inspector = multiext(f"results/assembly/inspector/{{species}}/","summary_statistics","structural_error.bed","Inspector.log"),
        txt = "results/assembly/inspector/{species}/summary_statistics.txt",
        bed = "results/assembly/inspector/{species}/structural_error.simple.bed",
    threads:
        64
    resources:
        runtime=480,
        mem_mb=128000,
        cpus_per_task=64
    singularity:
        config.get("INSPECTOR_CONTAINER")
    log:
        out = "results/logs/inspector.{species}.out",
        err = "results/logs/inspector.{species}.err"
    shell:
        """
        inspector.py -c {input.cand} \
            -t {threads} \
            -r {input.longreads} \
            -d hifi \
            --min_contig_length 10000 \
            --min_contig_length_assemblyerror 1000000 \
            -o $(dirname {output[0]}) > {log.out} 2> {log.err} &&
        cat {output.inspector[0]} | \
            grep -v ":" | \
            grep "\\S" | \
            awk -v OFS='\t' '{{print $0, "{wildcards.species}"}}' | \
            awk -v OFS='\t' '{{print $0, "{input.cand}"}}' > {output.txt}

        cut -f 1,2,3 {output.inspector[1]} > {output.bed}
        """


rule inspector_correct:
    input:
        inspector = rules.inspector.output.inspector,
    output:
        corrected = "results/assembly/inspector/{species}/contig_corrected.fasta",
    resources:
        runtime=480,
        mem_mb=128000,
        cpus_per_task=64
    singularity:
        config.get("INSPECTOR_CONTAINER")
    shell:
        """
        inspector-correct.py -i $(dirname {input.inspector[0]}) \
            -o $(dirname {input.inspector[0]}) \
            -t {resources.cpus_per_task} \
            --datatype pacbio-hifi
        mv results/assembly/inspector/{wildcards.species}/contig_corrected.fa {output.corrected}
        """



# ------------------------------------------------------------------------------
# rename scaffolds to muller elements
# ------------------------------------------------------------------------------

rule promer_draft_vs_nicole_dtri:
    input:
        fa = rules.inspector_correct.output.corrected,
        ref = config.get("PRIOR_ASSEMBLIES").get("dtri"),
    output:
        delta = "results/assembly/rename_as_muller/promer/{species}-purged_vs_nicole.delta",
        coords = "results/assembly/rename_as_muller/promer/{species}-purged_vs_nicole.coords_for_homology.tsv"
    params:
        min_promer_sim_for_mullers = 90, # TODO: put in config.yaml, though I don't think I'll want to change this
        mincluster = 80, # TODO: put in config.yaml, though I don't think I'll want to change this
        breaklen = 10,
        minmatch = 50,
        opfx = "results/assembly/rename_as_muller/promer/{species}-purged_vs_nicole",
    singularity:
        config.get("MUMMER4_CONTAINER")
    threads:
        1
    resources:
        runtime=480,
        mem_mb=64000,
        cpus_per_task=1
    shell:
        """
        mkdir -p $(dirname {output.delta}) &&
        promer --mum -b {params.breaklen} -l {params.minmatch} -c {params.mincluster} -p {params.opfx} {input.ref} {input.fa} &&
        show-coords -T {output.delta} -I {params.min_promer_sim_for_mullers} > {output.coords}
        """


rule rename_scaffs_with_nicole_dtri:
    input:
        coords = rules.promer_draft_vs_nicole_dtri.output.coords,
        genome = rules.inspector_correct.output.corrected,
        y= rules.separate_contigs_by_ygs_rd2.output.ytxt,
    output:
        tsv = "results/assembly/rename_as_muller/{species}/purged_renamed_scaffs_info.tsv",
        fasta = "results/assembly/rename_as_muller/{species}/purged.renamed.fasta",
        nonPanSN = "results/assembly/rename_as_muller/{species}/purged.renamed.nonPanSN.fasta",
    threads:
        1
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1
    params:
        species = "{species}",
    conda:
        "../envs/assembly.yaml"
    script:
        "../scripts/renaming/rename_scaffs_with_promer_results.R"


rule separate_y_linked_scaffolds:
    input:
        rules.rename_scaffs_with_nicole_dtri.output.fasta
    output:
        y = "results/final_haplotig_check/sequence/{species}.y_linked_scaffolds.fa",
        unplaced = "results/final_haplotig_check/sequence/{species}.unplaced_scaffolds.fa",
        muller = "results/final_haplotig_check/sequence/{species}.muller_linked_scaffolds.fa"
    singularity:
        config.get("SEQKIT_CONTAINER")
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=10,
    shell:
        """
        seqkit grep -r -p "Y_" {input} > {output.y}
        seqkit grep -r -v -p "Y_" {input} | seqkit grep -r -v -p "Muller" > {output.unplaced}
        seqkit grep -r -p "Muller_" {input} > {output.muller}
        """

rule align_y_to_muller:
    input:
        y = rules.separate_y_linked_scaffolds.output.y,
        muller = rules.separate_y_linked_scaffolds.output.muller,
    output:
        paf = "results/final_haplotig_check/cross_category_aln/{species}.y_to_muller.paf",
    singularity:
        config.get("MINIMAP2_CONTAINER")
    resources:
        mem_mb=24000,
        cpus_per_task=12,
        runtime=10,
    threads: 12
    shell:
        """
        minimap2 -t {threads} -z 500 --mask-len 5000 --secondary=no -x asm5 {input.muller} {input.y} > {output.paf}
        """

rule align_nonplaced_to_muller:
    input:
        unplaced = rules.separate_y_linked_scaffolds.output.unplaced,
        muller = rules.separate_y_linked_scaffolds.output.muller,
    output:
        paf = "results/final_haplotig_check/cross_category_aln/{species}.nonplaced_to_muller.paf",
    singularity:
        config.get("MINIMAP2_CONTAINER")
    resources:
        mem_mb=24000,
        cpus_per_task=12,
        runtime=20,
    threads: 12
    shell:
        """
        minimap2 -t {threads} -z 500 --mask-len 5000 --secondary=no -x asm5 {input.muller} {input.unplaced} > {output.paf}
        """

rule align_nonplaced_to_y:
    input:
        unplaced = rules.separate_y_linked_scaffolds.output.unplaced,
        y = rules.separate_y_linked_scaffolds.output.y,
    output:
        paf = "results/final_haplotig_check/cross_category_aln/{species}.nonplaced_to_y.paf",
    singularity:
        config.get("MINIMAP2_CONTAINER")
    resources:
        mem_mb=24000,
        cpus_per_task=12,
        runtime=10,
    threads: 12
    shell:
        """
        minimap2 -t {threads} -z 500 --mask-len 5000 --secondary=no -x asm5 {input.y} {input.unplaced} > {output.paf}
        """

rule final_haplotig_sanity_check:
    input:
        y_to_muller = rules.align_y_to_muller.output.paf,
        nonplaced_to_muller = rules.align_nonplaced_to_muller.output.paf,
        nonplaced_to_y = rules.align_nonplaced_to_y.output.paf,
    output:
        txt = "results/assembly/final_haplotig_check/{species}.final_probable_haplotigs.txt",
        txt_nonpansn = "results/assembly/final_haplotig_check/{species}.final_probable_haplotigs.nonPanSN.txt",
        paf = "results/assembly/final_haplotig_check/{species}.final_probable_haplotigs.paf",
        gg = "results/assembly/final_haplotig_check/{species}.final_probable_haplotigs.gg.rds",
        pdf = "results/assembly/final_haplotig_check/{species}.final_probable_haplotigs.pdf",
    conda:
        "../envs/assembly.yaml"
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=10,
    script:
        "../scripts/tweak_assembly/filter_paf_for_full_length_for_final_haplotig_removal.R"

# ------------------------------------------------------------------------------
# final assembly results
# ------------------------------------------------------------------------------
ruleorder: finalize_assembly > fasta_index
localrules: finalize_assembly
rule finalize_assembly:
    input:
        f = rules.final_haplotig_sanity_check.output.txt,
        f_nonpansn = rules.final_haplotig_sanity_check.output.txt_nonpansn,
        fa = rules.rename_scaffs_with_nicole_dtri.output.fasta,
        nonPanSN = rules.rename_scaffs_with_nicole_dtri.output.nonPanSN,
    output:
        fa = "results/assembly/final/{species}/{species}_genome.fasta",
        nonPanSN = "results/assembly/final/{species}/{species}_genome.nonPanSN.fasta",
        probably_haplotigs = "results/assembly/final_haplotig_check/{species}.final_probable_haplotigs.fasta",
        fai = "results/assembly/final/{species}/{species}_genome.fasta.fai",
        nonPanSN_fai = "results/assembly/final/{species}/{species}_genome.nonPanSN.fasta.fai",
        probably_haplotigs_fai = "results/assembly/final_haplotig_check/{species}.final_probable_haplotigs.fasta.fai",
    singularity:
        config.get("SEQKIT_CONTAINER")
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=10,
    shell:
        """
        seqkit grep -v -f {input.f} {input.fa} > {output.fa}
        seqkit grep -v -f {input.f_nonpansn} {input.nonPanSN} > {output.nonPanSN}
        seqkit grep -f {input.f} {input.fa} > {output.probably_haplotigs}

        seqkit faidx {output.fa}
        seqkit faidx {output.nonPanSN}
        seqkit faidx {output.probably_haplotigs}
        """

rule get_contig_joinpoints:
    """
    YAHS introduces 200bp gaps. Scaffolding by yahs introduces 200 bp gaps in the assembly · Issue #87 · c-zhou/yahs

    We can find them by looking for runs of Ns (or possibly Us depending on yahs version) if we don't want to use the agp. 
    This is most flexible and will find gaps of anything at least the agp standard of 100 and identified by Ns or Us
    """
    input:
        fa = rules.finalize_assembly.output.fa,
    output:
        bed = "results/assembly/final/{species}/{species}_genome.joinpoints.bed",
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=6,
    singularity:
        config.get("SEQKIT_CONTAINER")
    shell:
        """
        seqkit locate -G --bed -r -P -p '"[NU]{{99,}}"' {input.fa} > {output.bed}
        """

localrules: final_assembly_results
rule final_assembly_results:
    input:
        expand("results/assembly/final/{species}/{species}_genome.fasta",species=SP),
        expand("results/assembly/final/{species}/{species}_genome.nonPanSN.fasta",species=SP),
        expand("results/assembly/simple_hic/final-{species}_genome/{species}.hic",species=SP),
        expand("results/assembly/final/{species}/{species}_genome.joinpoints.bed",species=SP),



    
