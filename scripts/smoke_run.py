#!/usr/bin/env python3
"""Headless smoke run of the core package on the synthetic demo data.

Exercises data loading, group comparison, Kaplan-Meier, the log-rank
test and mutation frequencies without starting Streamlit, and writes
SVG figures to the output directory (default: outputs/).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hgsoc_explorer.data import (  # noqa: E402
    align_cohort,
    load_clinical,
    load_expression,
    load_mutations,
)
from hgsoc_explorer.plots import (  # noqa: E402
    expression_plot,
    kaplan_meier_plot,
    mutation_frequency_plot,
)
from hgsoc_explorer.stats import (  # noqa: E402
    expression_by_group,
    median_split,
    mutation_frequency,
)
from hgsoc_explorer.survival import (  # noqa: E402
    kaplan_meier,
    logrank_test,
    median_survival,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene", default="CCNE1")
    parser.add_argument("--output-dir", default=str(ROOT / "outputs"))
    args = parser.parse_args()

    demo = ROOT / "data" / "demo"
    expression = load_expression(demo / "synthetic_expression.csv")
    clinical = load_clinical(demo / "synthetic_clinical.csv")
    mutations = load_mutations(demo / "synthetic_mutations.csv")
    cohort, report = align_cohort(expression, clinical)

    comparison = expression_by_group(cohort, args.gene, "group")
    labels, median_value = median_split(cohort[args.gene].to_numpy())
    cohort = cohort.assign(expression_group=labels)
    km_by_group = {
        label: kaplan_meier(
            cohort.loc[cohort["expression_group"] == label, "os_months"],
            cohort.loc[cohort["expression_group"] == label, "os_event"],
        )
        for label in ("Low", "High")
    }
    logrank = logrank_test(
        cohort["os_months"], cohort["os_event"], cohort["expression_group"]
    )
    frequencies = mutation_frequency(mutations, total_samples=len(cohort))

    output = Path(args.output_dir)
    output.mkdir(parents=True, exist_ok=True)
    expression_plot(cohort, args.gene, "group").savefig(
        output / "expression_by_group.svg", format="svg")
    kaplan_meier_plot(km_by_group, args.gene, median_value).savefig(
        output / "kaplan_meier.svg", format="svg")
    mutation_frequency_plot(frequencies).savefig(
        output / "mutation_frequency.svg", format="svg")

    summary = {
        "data": "SYNTHETIC demo data (simulated; not real patients, not TCGA)",
        "alignment": report,
        "gene": args.gene,
        "group_comparison": {
            "test": comparison["test"],
            "p_value": comparison["p_value"],
            "effect_size": comparison["effect_size"],
            "effect_size_name": comparison["effect_size_name"],
        },
        "median_split_value": median_value,
        "median_os_months": {
            label: median_survival(km) for label, km in km_by_group.items()
        },
        "logrank": logrank,
        "top_mutated_genes": frequencies.head(5).to_dict("records"),
        "figures_written_to": str(output),
    }
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
