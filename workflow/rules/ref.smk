rule get_genome:
    output:
        genome,
    log:
        "logs/get-genome.log",
    cache: "omit-software"
    params:
        species=config["ref"]["species"],
        datatype="dna",
        build=config["ref"]["build"],
        release=config["ref"]["release"],
        chromosome=config["ref"].get("chromosome"),
    wrapper:
        "v7.3.0/bio/reference/ensembl-sequence"


rule genome_faidx:
    input:
        genome,
    output:
        genome_fai,
    log:
        "logs/genome-faidx.log",
    cache: "omit-software"
    wrapper:
        "v9.15.0/bio/samtools/faidx"


rule genome_dict:
    input:
        genome,
    output:
        genome_dict,
    log:
        "logs/samtools/create_dict.log",
    cache: "omit-software"
    conda:
        "../envs/samtools.yaml"
    shell:
        "samtools dict {input} > {output} 2> {log} "


rule get_known_variants:
    input:
        # use fai to annotate contig lengths for GATK BQSR
        fai=genome_fai,
    output:
        vcf="resources/variation.vcf.gz",
    log:
        "logs/get-known-variants.log",
    cache: "omit-software"
    params:
        species=config["ref"]["species"],
        release=config["ref"]["release"],
        build=config["ref"]["build"],
        type="all",
        chromosome=config["ref"].get("chromosome"),
    wrapper:
        "v7.5.0/bio/reference/ensembl-variation"


rule get_annotation:
    output:
        "resources/annotation.gtf",
    log:
        "logs/get_annotation.log",
    cache: "omit-software"  # save space and time with between workflow caching (see docs)
    params:
        species=config["ref"]["species"],
        release=config["ref"]["release"],
        build=config["ref"]["build"],
        flavor="",  # optional, e.g. chr_patch_hapl_scaff, see Ensembl FTP.
    wrapper:
        "v7.5.0/bio/reference/ensembl-annotation"


rule determine_coding_regions:
    input:
        "resources/annotation.gtf",
    output:
        "resources/coding_regions.bed.gz",
    log:
        "logs/determine_coding_regions.log",
    cache: "omit-software"  # save space and time with between workflow caching (see docs)
    conda:
        "../envs/awk.yaml"
    shell:
        # filter for `exon` entries, but unclear how to exclude pseudogene exons...
        """
        (
            cat {input} | \\
            awk 'BEGIN {{ IFS = "\\t"}} {{ if ($3 == "exon") {{ print $0 }} }}' | \\
            grep 'transcript_biotype "protein_coding"' | \\
            grep 'gene_biotype "protein_coding"' | \\
            awk 'BEGIN {{ IFS = "\\t"; OFS = "\\t"}}  {{ print $1,$4-1,$5 }}' | \\
            gzip >{output} \\
        ) 2>{log}
        """


rule remove_iupac_codes:
    input:
        "resources/variation.vcf.gz",
    output:
        "resources/variation.noiupac.vcf.gz",
    log:
        "logs/fix-iupac-alleles.log",
    cache: "omit-software"
    conda:
        "../envs/rbt.yaml"
    shell:
        "(rbt vcf-fix-iupac-alleles < {input} | bcftools view -Oz > {output}) 2> {log}"


rule bwa_index:
    input:
        genome,
    output:
        idx=multiext(genome, ".amb", ".ann", ".bwt", ".pac", ".sa"),
    log:
        "logs/bwa_index.log",
    cache: True
    wrapper:
        "v2.3.2/bio/bwa/index"


rule get_vep_cache:
    output:
        directory("resources/vep/cache"),
    log:
        "logs/vep/cache.log",
    cache: "omit-software"
    params:
        species=config["ref"]["species"],
        build=config["ref"]["build"],
        release=config["ref"]["release"],
    wrapper:
        "v8.0.0/bio/vep/cache"


rule get_vep_plugins:
    output:
        directory("resources/vep/plugins"),
    log:
        "logs/vep/plugins.log",
    params:
        release=config["ref"]["release"],
    wrapper:
        "v8.0.0/bio/vep/plugins"


if is_activated("ref/pangenome"):

    rule get_pangenome:
        output:
            f"{pangenome_prefix}.gbz",
        log:
            "logs/get_pangenome.log",
        cache: "omit-software"
        params:
            url=get_pangenome_url(),
        shell:
            "curl -fSL -o {output} {params.url} 2> {log}"

    rule pangenome_autoindex:
        input:
            f"{pangenome_prefix}.gbz",
        output:
            multiext(
                pangenome_prefix,
                ".dist",
                ".shortread.withzip.min",
                ".longread.withzip.min",
                ".shortread.zipcodes",
                ".longread.zipcodes",
            ),
        log:
            "logs/vg_autoindex.log",
        cache: True
        conda:
            "../envs/vg.yaml"
        threads: 64
        resources:
            mem="120GB",
        params:
            prefix=subpath(output[0], strip_suffix=".dist"),
            target_mem=lambda wildcards, resources: max(resources.mem_mb - 10000, 20000)
        shell:
            "vg autoindex --workflow sr-giraffe --workflow lr-giraffe --threads {threads} "
            "--gbz {input} --target-mem {params.target_mem} --prefix {params.prefix} {output} {input} 2> {log}"

    rule get_reference_paths:
        input:
            f"{pangenome_prefix}.gbz",
        output:
            f"{pangenome_prefix}.ref_paths.txt",
        log:
            "logs/reference/paths.log",
        conda:
            "../envs/vg.yaml"
        params:
            build=config["ref"]["build"],
        shell:
            "(vg paths -x {input} -L --paths-by {params.build}"
            " | grep -v '_random'"
            " | grep -v 'chrUn_'"
            " | grep -v '_decoy'"
            " | grep -v 'EBV') > {output} 2> {log}"
