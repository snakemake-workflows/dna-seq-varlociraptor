"""Turn the text fixtures into the inputs of process-call-tables.py.

The call table mimics the parquet written by `vembrane table`: one row per
ANN entry, list-valued columns, `canonical` set to True or missing.
"""

import pandas as pd
import pysam
import pysam.bcftools

LIST_COLUMNS = ["consequence", "clinical significance", "protein alteration (short)"]

calls = pd.read_csv(
    snakemake.input.calls,
    sep="\t",
    dtype={"chromosome": str},
    keep_default_na=False,
)
for col in LIST_COLUMNS:
    calls[col] = calls[col].apply(lambda value: value.split("|") if value else [])
calls["canonical"] = calls["canonical"].map({"True": True, "": None})
calls["mane_plus_clinical"] = calls["mane_plus_clinical"].replace("", None)
calls["hgvsp"] = calls["hgvsp"].replace("", None)
calls.to_parquet(snakemake.output.calls, index=False)

with pysam.VariantFile(snakemake.input.population) as vcf:
    with pysam.VariantFile(
        snakemake.output.population_db, "wb", header=vcf.header
    ) as bcf:
        for record in vcf:
            bcf.write(record)
pysam.bcftools.index(snakemake.output.population_db)
