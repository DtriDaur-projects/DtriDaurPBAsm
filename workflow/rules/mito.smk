rule mitoz:
    """
    see below for details about filtering choices and kmer choices
    https://github.com/linzhi2013/MitoZ
    """
    input:
        r1=lambda wc: config.get("species")[wc.species].get("wgs_female").get("r1"),
        r2=lambda wc: config.get("species")[wc.species].get("wgs_female").get("r2"),
    output:
        odir = directory("results/mito/mitoz/{species}"),
    shadow:
        "minimal"
    resources:
        runtime=60*6,
        mem_mb=64000,
        mem =64,
        cpus=48
    singularity:
        config.get("MITOZ_CONTAINER")
    params:
        sp = lambda wc: {"daur":"Drosophila auraria","dtri":"Drosophila triauraria"}[wc.species]
    threads:
        48
    shell:
        """
        mkdir -p {output.odir}
        mitoz all \
            --outprefix {wildcards.species} \
            --workdir {output.odir} \
            --fq1 {input.r1} \
            --fq2 {input.r2} \
            --fastq_read_length 150 \
            --thread_number {threads} \
            --memory {resources.mem} \
            --clade Arthropoda \
            --requiring_taxa Arthropoda \
            --genetic_code auto \
            --species_name "{params.sp}" \
            --data_size_for_mt_assembly 0.3,0 \
            --assembler megahit \
            --kmers_megahit 43 71 99
        """
        
rule collect_mito_results:
    input:
        expand(rules.mitoz.output.odir,species=SP),