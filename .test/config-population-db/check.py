"""Check the population annotation of process-call-tables.py.

The fixture puts several variants, and several ANN entries per variant, in
the same 1 kb window of the population database, with the canonical entry
after a non-canonical one. Every canonical row must get the annotation of
its own variant.
"""

import sys

import pandas as pd

# Written by hand from population.vcf: samples with an AF above 0 for the
# exact position, reference and alternative allele, as "sample:AF".
EXPECTED = {
    ("1", 100, "C", "T"): "P1:0.25,P2:0.50",
    # no entry at 150; the entry at 120 has the same alternative allele
    ("1", 150, "C", "A"): None,
    # P2 has an AF of 0
    ("1", 200, "A", "G"): "P1:0.75",
    # second record at the same position, with another alternative allele
    ("1", 200, "A", "T"): "P2:0.25",
    # same position and alternative allele, different reference allele
    ("1", 400, "CT", "A"): "P1:0.25",
    ("1", 400, "C", "A"): "P2:0.75",
    ("1", 1500, "G", "C"): "P1:0.50",
    # every AF is missing
    ("1", 1600, "T", "C"): None,
    ("2", 100, "G", "A"): "P2:1.00",
}


def read_population_vcf(path):
    """Annotation per variant, read from the VCF text without htslib."""
    annotations = {}
    with open(path) as vcf:
        for line in vcf:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = fields[9:]
                continue
            chrom, pos, _, ref, alt = fields[:5]
            af_index = fields[8].split(":").index("AF")
            entries = []
            for name, sample in zip(samples, fields[9:]):
                af = sample.split(":")[af_index]
                if af != "." and float(af) > 0:
                    entries.append(f"{name}:{float(af):.2f}")
            annotations[(chrom, int(pos), ref, alt)] = ",".join(entries) or None
    return annotations


calls = pd.read_parquet(snakemake.input.calls)
population = read_population_vcf(snakemake.input.population)

errors = []
seen = set()
for _, row in calls.iterrows():
    key = (
        row["chromosome"],
        row["position"],
        row["reference allele"],
        row["alternative allele"],
    )
    seen.add(key)
    observed = row.get("population")
    observed = None if pd.isna(observed) else observed
    if observed != EXPECTED.get(key):
        errors.append(f"{key}: got {observed!r}, expected {EXPECTED.get(key)!r}")
    if EXPECTED.get(key) != population.get(key):
        errors.append(f"{key}: EXPECTED disagrees with population.vcf")
if seen != set(EXPECTED):
    errors.append(f"rows differ from the fixture: {sorted(seen ^ set(EXPECTED))}")

if errors:
    sys.exit("wrong population annotation:\n" + "\n".join(errors))
print("OK:", len(seen), "variants")
