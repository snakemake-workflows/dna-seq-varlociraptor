"""Check the candidate filter of config/config.yaml on annotated calls.

The .test configs define their own filters, hence the workflow tests do not
exercise the defaults that users start from.
"""

from pathlib import Path
import subprocess
import sys
import tempfile

import yaml

CALLS = snakemake.input.calls

MUST_BE_KEPT = {"high_modifier", "moderate", "high_moderate", "high_ddb2"}
EXPECTED_REMOVED = {"low", "modifier", "low_modifier"}


def get_expression(entry):
    """Return the vembrane expression of a filter entry of the config."""
    return entry if isinstance(entry, str) else entry["expression"]


def get_aux_files(entry):
    """Return the aux files of a filter entry of the config, by name."""
    return {} if isinstance(entry, str) else dict(entry.get("aux-files", {}))


def run_filter(expression, aux_files=None):
    """Apply the expression to the fixture and return the IDs of the kept records."""
    aux = [
        arg
        for name, path in (aux_files or {}).items()
        for arg in ("--aux", f"{name}={path}")
    ]
    filtered = subprocess.run(
        ["vembrane", "filter", *aux, expression, CALLS],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    return {
        line.split("\t")[2]
        for line in filtered.stdout.splitlines()
        if not line.startswith("#")
    }


def check_entries(label, expression, aux_files):
    """Report every entry of the aux files that keeps no record on its own.

    Entries are read as vembrane reads them: trailing whitespace is removed,
    leading whitespace is kept.
    """
    for aux, path in aux_files.items():
        for line in Path(path).read_text().splitlines():
            entry = line.rstrip()
            if not entry:
                continue
            with tempfile.NamedTemporaryFile("w", suffix=".tsv") as single:
                single.write(entry + "\n")
                single.flush()
                if not run_filter(expression, {**aux_files, aux: single.name}):
                    errors.append(
                        f"{label}: entry {entry!r} of {path} keeps no variant. "
                        "Fix the entry, or add a record to the fixture with the "
                        "value VEP writes for it."
                    )


config = yaml.safe_load(Path(snakemake.input.config).read_text())
filters = config["calling"]["filter"]
errors = []

candidates_expression = get_expression(filters["candidates"])
candidates_aux = get_aux_files(filters["candidates"])
candidates = run_filter(candidates_expression, candidates_aux)
# Check every entry of the gene lists on its own, so that one wrong entry
# is caught even when the others match.
check_entries("candidates", candidates_expression, candidates_aux)

if MUST_BE_KEPT - candidates:
    errors.append(
        f"candidates removes HIGH or MODERATE variants: {sorted(MUST_BE_KEPT - candidates)}"
    )
if EXPECTED_REMOVED & candidates:
    errors.append(
        "candidates keeps variants with only LOW or MODIFIER annotations: "
        f"{sorted(EXPECTED_REMOVED & candidates)}. "
        "If this is intended, update EXPECTED_REMOVED."
    )

for name, event in config["calling"]["fdr-control"]["events"].items():
    entry = event.get("filter", [])
    names = [entry] if isinstance(entry, str) else entry
    if not names:
        continue
    expression = " and ".join(f"({get_expression(filters[f])})" for f in names)
    aux_files = {
        aux: path for f in names for aux, path in get_aux_files(filters[f]).items()
    }
    kept = run_filter(expression, aux_files)
    if not kept:
        errors.append(f"event {name} keeps no variant of the fixture")
    check_entries(f"event {name}", expression, aux_files)
    if kept - candidates:
        errors.append(
            f"candidates removes variants that event {name} accepts: {sorted(kept - candidates)}"
        )

if errors:
    sys.exit("\n".join(errors))
print("OK:", sorted(candidates))
