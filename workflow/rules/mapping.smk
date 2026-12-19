rule map_reads_bwa:
    input:
        reads=get_map_reads_input,
        idx=access.random(rules.bwa_index.output),
    output:
        temp("results/mapped/bwa/{sample}.bam"),
    log:
        "logs/bwa_mem/{sample}.log",
    group:
        "mapping"
    threads: 8
    params:
        extra=get_read_group("-R "),
        sorting="none",
    wrapper:
        "v3.8.0/bio/bwa/mem"


rule map_reads_vg:
    input:
        access.random(f"{pangenome_prefix}.dist"),
        f"{pangenome_prefix}.shortread.withzip.min",
        f"{pangenome_prefix}.longread.withzip.min",
        f"{pangenome_prefix}.shortread.zipcodes",
        f"{pangenome_prefix}.longread.zipcodes",
        reads=get_map_reads_input,
        graph=f"{pangenome_prefix}.gbz",
        paths=f"{pangenome_prefix}.ref_paths.txt",
    output:
        bam=temp("results/mapped/vg/{sample}.raw.bam"),
    log:
        "logs/mapped/vg/{sample}.log",
    benchmark:
        "benchmarks/vg_giraffe/{sample}.tsv"
    group:
        "mapping"
    threads: 64
    resources:
        mem="200GB",
    params:
        # TODO replace with join_params once released
        extra=get_giraffe_extra,
        sorting="none",
    wrapper:
        "v9.19.5/bio/vg/giraffe"


rule postprocess_vg_alignments:
    input:
        "results/mapped/vg/{sample}.raw.bam",
    output:
        pipe("results/mapped/vg/{sample}.bam"),
    log:
        "logs/reheader/{sample}.log",
    group:
        "mapping-postprocess"
    conda:
        "../envs/samtools.yaml"
    params:
        build=config["ref"]["build"],
        read_group=get_read_group(""),
    shell:
        "(samtools view {input} -H |"
        " sed -E 's/(SN:{params.build}#0#chr)/SN:/; s/SN:M/SN:MT/' |"
        " samtools reheader - {input} |"
        " samtools fixmate - - |"
        " samtools addreplacerg - -r {params.read_group}"
        ") > {output} 2> {log}"


rule sort_alignments:
    input:
        "results/mapped/{aligner}/{sample}.bam",
    output:
        temp("results/mapped/{aligner}/{sample}.sorted.bam"),
    log:
        "logs/sort/{aligner}/{sample}.log",
    group:
        "mapping-postprocess"
    threads: 16
    resources:
        mem_mb=32000,
    wrapper:
        "v9.15.0/bio/samtools/sort"


rule bam_index:
    input:
        "{prefix}.bam",
    output:
        temp("{prefix}.bai"),
    log:
        "logs/bam-index/{prefix}.log",
    group:
        "mapping-postprocess"
    wrapper:
        "v9.15.0/bio/samtools/index"


rule annotate_umis:
    input:
        bam="results/mapped/{aligner}/{sample}.sorted.bam",
        idx="results/mapped/{aligner}/{sample}.sorted.bai",
    output:
        temp("results/mapped/{aligner}/{sample}.annotated.bam"),
    log:
        "logs/annotate_bam/{aligner}/{sample}.log",
    group:
        "mapping-postprocess"
    conda:
        "../envs/umi_tools.yaml"
    shell:
        "umi_tools group -I {input.bam} --paired --umi-separator : --output-bam -S {output} &> {log}"


rule mark_duplicates:
    input:
        bams=get_markduplicates_input,
    output:
        bam=temp("results/dedup/{sample}.bam"),
        metrics="results/qc/dedup/{sample}.metrics.txt",
    log:
        "logs/picard/dedup/{sample}.log",
    group:
        "mapping-postprocess"
    resources:
        #https://broadinstitute.github.io/picard/faq.html
        mem_mb=3000,
    params:
        extra=get_markduplicates_extra,
    wrapper:
        "v2.5.0/bio/picard/markduplicates"


rule calc_consensus_reads:
    input:
        get_consensus_input,
    output:
        consensus_r1=temp("results/consensus/fastq/{sample}.1.fq"),
        consensus_r2=temp("results/consensus/fastq/{sample}.2.fq"),
        consensus_se=temp("results/consensus/fastq/{sample}.se.fq"),
        skipped=temp("results/consensus/{sample}.skipped.bam"),
    log:
        "logs/consensus/{sample}.log",
    group:
        "mapping-postprocess"
    conda:
        "../envs/rbt.yaml"
    shell:
        "rbt collapse-reads-to-fragments bam {input} {output} &> {log}"


rule map_consensus_reads:
    input:
        reads=get_processed_consensus_input,
        idx=access.random(rules.bwa_index.output),
    output:
        temp("results/consensus/{sample}.consensus.{read_type}.mapped.bam"),
    log:
        "logs/bwa_mem/{sample}.{read_type}.consensus.log",
    wildcard_constraints:
        read_type="pe|se",
    group:
        "mapping-postprocess"
    threads: 8
    params:
        index=lambda w, input: os.path.splitext(input.idx[0])[0],
        extra=lambda w: f"-C {get_read_group('-R')(w)}",
        sort="samtools",
        sort_order="coordinate",
    wrapper:
        "v2.3.2/bio/bwa/mem"


rule merge_consensus_reads:
    input:
        "results/consensus/{sample}.skipped.bam",
        "results/consensus/{sample}.consensus.se.mapped.bam",
        "results/consensus/{sample}.consensus.pe.mapped.bam",
    output:
        temp("results/consensus/{sample}.merged.bam"),
    log:
        "logs/samtools_merge/{sample}.log",
    group:
        "mapping-postprocess"
    threads: 8
    wrapper:
        "v9.15.0/bio/samtools/merge"


rule sort_consensus_reads:
    input:
        "results/consensus/{sample}.merged.bam",
    output:
        temp("results/consensus/{sample}.bam"),
    log:
        "logs/samtools_sort/{sample}.log",
    group:
        "mapping-postprocess"
    threads: 16
    resources:
        mem=64000,
    wrapper:
        "v9.15.0/bio/samtools/sort"


# TODO Does not use consensus reads
rule splitncigarreads:
    input:
        bam=lambda wc: (
            "results/dedup/{sample}.bam"
            if is_activated("remove_duplicates")
            else "results/mapped/star/{sample}.bam"
        ),
        ref=genome,
    output:
        temp("results/split/{sample}.bam"),
    log:
        "logs/gatk/splitNCIGARreads/{sample}.log",
    group:
        "mapping-postprocess"
    resources:
        mem_mb=1024,
    params:
        extra="",  # optional
        java_opts="",  # optional
    wrapper:
        "v3.1.0/bio/gatk/splitncigarreads"


rule recalibrate_base_qualities:
    input:
        bam=get_recalibrate_quality_input,
        bai=lambda w: get_recalibrate_quality_input(w, bai=True),
        ref=genome,
        ref_dict=genome_dict,
        ref_fai=genome_fai,
        known="resources/variation.noiupac.vcf.gz",
        tbi="resources/variation.noiupac.vcf.gz.tbi",
    output:
        recal_table=temp("results/recal/{sample}.grp"),
    log:
        "logs/gatk/baserecalibrator/{sample}.log",
    group:
        "mapping-postprocess"
    threads: 8
    resources:
        mem_mb=1024,
    params:
        extra=config["params"]["gatk"]["BaseRecalibrator"],
        java_opts="",
    wrapper:
        "v1.25.0/bio/gatk/baserecalibratorspark"


ruleorder: apply_bqsr > bam_index


rule apply_bqsr:
    input:
        bam=get_recalibrate_quality_input,
        bai=lambda w: get_recalibrate_quality_input(w, bai=True),
        ref=genome,
        ref_dict=genome_dict,
        ref_fai=genome_fai,
        recal_table="results/recal/{sample}.grp",
    output:
        bam=protected("results/recal/{sample}.bam"),
        bai="results/recal/{sample}.bai",
    log:
        "logs/gatk/gatk_applybqsr/{sample}.log",
    group:
        "mapping-postprocess"
    params:
        extra=config["params"]["gatk"]["applyBQSR"],  # optional
        java_opts="",  # optional
    wrapper:
        "v2.3.2/bio/gatk/applybqsr"
