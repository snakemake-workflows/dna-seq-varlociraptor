rule freebayes:
    input:
        ref=access.random(genome),
        ref_idx=genome_fai,
        regions="results/regions/{group}.expanded_regions.filtered.bed",
        # you can have a list of samples here
        alns=access.random(lambda w: get_group_bams(w)),
        idxs=lambda w: get_group_bams(w, bai=True),
    output:
        "results/candidate-calls/freebayes/{group}/{group}.bcf",
    log:
        "logs/freebayes/{group}.log",
    group:
        "freebayes"
    threads: 96  # with more cores, we expect freebayes to become too IO bound and memory hungry
    resources:
        mem_mb=lambda wildcards, threads: threads * 1000,
    params:
        # genotyping is performed by varlociraptor, hence we deactivate it in freebayes by
        # always setting --pooled-continuous
        extra="--pooled-continuous --min-alternate-count {} --min-alternate-fraction {} {} {}".format(
            1 if is_activated("calc_consensus_reads") else 2,
            config["params"]["freebayes"].get("min_alternate_fraction", "0.05"),
            get_freebayes_use_best_n_alleles(),
            config["params"]["freebayes"].get("extra", ""),
        ),
    wrapper:
        "v2.7.0/bio/freebayes"


rule freebayes_atomize:
    input:
        "results/candidate-calls/freebayes/{group}/{group}.bcf",
        ref=access.random(genome),
    output:
        pipe("results/atomized-candidate-calls/freebayes/{group}/{group}.unsorted.bcf"),
    log:
        "logs/atomize/freebayes/{group}/{group}.log",
    group:
        "freebayes"
    params:
        extra="--atomize --check-ref s --rm-dup exact -m-any --atom-overlaps .",
    wrapper:
        "v9.15.0/bio/bcftools/norm"


rule freebayes_atomize_sort:
    input:
        "results/atomized-candidate-calls/freebayes/{group}/{group}.unsorted.bcf",
    output:
        "results/atomized-candidate-calls/freebayes/{group}/{group}.bcf",
    log:
        "logs/bcftools/sort-atomized/freebayes/{group}/{group}.log",
    group:
        "freebayes"
    resources:
        mem_mb=8000,
    wrapper:
        "v9.15.0/bio/bcftools/sort"


rule delly:
    input:
        ref=access.random(genome),
        ref_idx=genome_fai,
        alns=access.random(lambda w: get_group_bams(w)),
        index=lambda w: get_group_bams(w, bai=True),
        exclude=get_delly_excluded_regions(),
    output:
        "results/candidate-calls/delly/{group}/{group}.bcf",
    log:
        "logs/delly/{group}.log",
    group:
        "delly"
    threads: lambda _, input: len(input.alns)  # delly parallelizes over the number of samples
    params:
        extra=config["params"].get("delly", ""),
    wrapper:
        "v2.3.2/bio/delly"


# Delly breakends lead to invalid BCFs after VEP annotation (invalid RLEN). Therefore we exclude them for now.
rule fix_delly_calls:
    input:
        "results/candidate-calls/delly/{group}/{group}.bcf",
    output:
        "results/candidate-calls/delly/{group}/{group}.no_bnds.bcf",
    log:
        "logs/fix_delly_calls/{group}.log",
    group:
        "delly"
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        bcftools view -e 'INFO/SVTYPE="BND"' {input} -Ob >{output} 2>{log}
        """


rule filter_offtarget_variants:
    input:
        calls=get_fixed_candidate_calls("bcf"),
        index=get_fixed_candidate_calls("bcf.csi"),
        regions="resources/target_regions/target_regions.bed",
    output:
        "results/candidate-calls/{caller}/filtered/{group}/{group}.bcf",
    log:
        "logs/filter_offtarget_variants/{group}/{group}.{caller}.log",
    group:
        "{caller}"
    params:
        extra="",
    wrapper:
        "v2.3.2/bio/bcftools/filter"


rule scatter_candidates:
    input:
        "results/candidate-calls/{caller}/filtered/{group}/{group}.bcf"
        if lookup("target_regions", within=config, default=None)
        else get_fixed_candidate_calls("bcf"),
    output:
        scatter.calling(
            "results/candidate-calls/{{caller}}/{{group}}/{{group}}.{scatteritem}.bcf"
        ),
    log:
        "logs/scatter-candidates/{caller}/{group}/{group}.log",
    group:
        "varlociraptor-preprocess-{group}"
    conda:
        "../envs/rbt.yaml"
    shell:
        "rbt vcf-split {input} {output}"
