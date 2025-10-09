rule fasta_index:
    input:
        "{some_path}.fasta"
    output:
        fai = "{some_path}.fasta.fai",
    singularity:
        "docker://quay.io/biocontainers/samtools:1.13--h8c37831_0"
    shell:
        """
        samtools faidx {input}
        """

rule fasta_sizes:
    input:
        fa = "{some_path}.fasta",
        fai = "{some_path}.fasta.fai",
    output:
        sizes = "{some_path}.fasta.sizes"
    shell:
        """
        awk '{{print $1,$2}}' {input.fai} > {output.sizes}
        """

rule sort_index_vcf:
    input:
        vcf = "{some_path}.vcf"
    output:
        vcfgz = "{some_path}.vcf.gz",
        csi = "{some_path}.vcf.gz.csi",
    singularity:
        "docker://quay.io/biocontainers/bcftools:1.21--h8b25389_0"
    resources:
        runtime=20,
        mem_mb=64000,
        cpus_per_task=1
    shell:
        """
        bcftools sort -o {output.vcfgz} -O z {input.vcf}
        bcftools index --csi {output.vcfgz}
        """

rule tbi_index_vcf:
    input:
        vcf = "{some_path}.vcf.gz",
        csi = "{some_path}.vcf.gz.csi",
    output:
        tbi = "{some_path}.vcf.gz.tbi",
    singularity:
        "docker://quay.io/biocontainers/bcftools:1.21--h8b25389_0"
    resources:
        runtime=30,
        mem_mb=10000,
        cpus_per_task=1
    shell:
        """
        bcftools index --tbi {input.vcf}
        """

rule get_per_sample_mean_depth_vcf:
    input:
        vcf = "{some_path}.vcf.gz",
        csi = "{some_path}.vcf.gz.csi",
    output:
        depth = "{some_path}.vcf.gz.idepth"
    singularity:
        config.get("VCFTOOLS_CONTAINER")
    resources:
        runtime=10,
        mem_mb=10000,
        cpus_per_task=1
    shadow: "minimal"
    shell:
        """
        vcftools --gzvcf {input.vcf} --depth -c > {output.depth}
        """


rule biallelic_filter:
    input:
        vcf = "{some_path}.vcf.gz",
        csi = "{some_path}.vcf.gz.csi",
    output:
        vcf = "{some_path}.biallelic.vcf.gz",
        csi = "{some_path}.biallelic.vcf.gz.csi",
    singularity:
        config.get("BCFTOOLS_CONTAINER")
    resources:
        runtime=10,
        mem_mb=10000,
        cpus_per_task=1
    shell:
        """
        bcftools view -m2 -M2 {input.vcf} | bcftools view -O z -Wcsi -o {output.vcf}
        """

rule snps_only_filter:
    input:
        vcf = "{some_path}.vcf.gz",
        csi = "{some_path}.vcf.gz.csi",
    output:
        vcf = "{some_path}.snps.vcf.gz",
        csi = "{some_path}.snps.vcf.gz.csi",
    singularity:
        config.get("BCFTOOLS_CONTAINER")
    resources:
        runtime=10,
        mem_mb=10000,
        cpus_per_task=1
    shell:
        """
        bcftools view -v snps {input.vcf} | bcftools view -O z -Wcsi -o {output.vcf}
        """

rule index_bam:
    input:
        bam = "{some_path}.bam"
    output:
        bai = "{some_path}.bam.bai",
    singularity:
        "docker://quay.io/biocontainers/samtools:1.20--h50ea8bc_0"
    resources:
        runtime=10,
        mem_mb=10000,
        cpus_per_task=1
    shell:
        """
        samtools index {input}
        """

#for easy plotting wih pafr, vis on igv, etc
rule delta_to_paf:
    input:
        delta = "{some_path}.delta"
    output:
        paf = "{some_path}.paf"
    singularity:
        config.get("MINIMAP2_CONTAINER")
    threads:
        1
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1
    shell:
        """
        paftools.js delta2paf {input.delta} > {output.paf}
        """

rule namesort_bam:
    input:
        bam = "{some_path}.bam"
    output:
        bam = "{some_path}.namesorted.bam",
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    resources:
        runtime=20,
        mem_mb=64000,
        cpus_per_task=64
    threads:
        64
    shell:
        """
        samtools sort -@ {threads} -n -o {output.bam} {input.bam}
        """

rule dustmasker:
    input:
        fasta = "{some_path}.{ext}"
    output:
        dust = "{some_path}.{ext}.dust"
    singularity:
        config.get("BLAST_CONTAINER")
    threads:
        1
    wildcard_constraints: # must end in fa, fasta, fna, or faa
        #some_path = r".*\.(fa|fasta|fna|faa)$"
        ext="fa|faa|fna|fasta"
    resources:
        runtime=30,
        mem_mb=16000,
        cpus_per_task=1
    shell:
        """
        dustmasker -in {input.fasta} -out {output.dust} -outfmt fasta
        """

rule dustmasker_hard:
    input:
        fasta = "{some_path}.{ext}"
    output:
        dust = "{some_path}.{ext}.harddust"
    singularity:
        config.get("BLAST_CONTAINER")
    threads:
        1
    wildcard_constraints: # must end in fa, fasta, fna, or faa
        #some_path = r".*\.(fa|fasta|fna|faa)$"
        ext="fa|faa|fna|fasta"
    resources:
        runtime=30,
        mem_mb=16000,
        cpus_per_task=1
    shell:
        """
        dustmasker -in {input.fasta} -out {output.dust} -hard_masking -outfmt fasta
        """        