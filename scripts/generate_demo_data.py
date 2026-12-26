#!/usr/bin/env python3
"""Generate the bundled SYNTHETIC demo cohort.

Every value is simulated from simple distributions with a fixed seed.
These are not real patients, not TCGA-OV data, and must never be
presented as such. The demo exists only so the app and tests run
out of the box; replace it with your own exported cohort data.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

GENES = [
    "TP53", "BRCA1", "BRCA2", "CDK12", "PKMYT1", "CCNE1", "PAX8", "WT1",
    "MUC16", "WFDC2", "ESR1", "FOXM1", "MYC", "RB1", "NF1", "ARID1A",
]
SUBTYPES = ["Immunoreactive", "Differentiated", "Proliferative", "Mesenchymal"]
# Synthetic per-gene mutation probabilities (illustrative only).
MUTATION_PROBABILITY = {
    "TP53": 0.85, "BRCA1": 0.08, "BRCA2": 0.07, "CDK12": 0.03,
    "PKMYT1": 0.02, "CCNE1": 0.05, "RB1": 0.06, "NF1": 0.05,
    "ARID1A": 0.04, "MYC": 0.03,
}
VARIANT_CLASSES = [
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
    "Frame_Shift_Ins", "Splice_Site",
]


def generate(n_samples: int = 180, seed: int = 42):
    rng = np.random.default_rng(seed)
    sample_ids = [f"SYN-{i:03d}" for i in range(1, n_samples + 1)]
    stage = rng.choice(["I", "II", "III", "IV"], size=n_samples,
                       p=[0.08, 0.12, 0.55, 0.25])
    subtype = rng.choice(SUBTYPES, size=n_samples)
    age = np.clip(rng.normal(60, 10, n_samples), 30, 90).round(0)

    expression = {}
    for gene in GENES:
        values = rng.normal(6.0, 1.1, n_samples)
        if gene in {"CCNE1", "FOXM1", "MYC"}:  # proliferative signal
            values += np.where(subtype == "Proliferative", 1.2, 0.0)
        if gene in {"PAX8", "WT1", "MUC16"}:  # lineage markers
            values += 1.5
        if gene == "WFDC2":
            values += np.where(np.isin(stage, ["III", "IV"]), 0.8, 0.0)
        expression[gene] = np.round(values, 3)

    # Synthetic survival: hazard rises with stage, age and CCNE1/FOXM1.
    log_hazard = (
        0.55 * np.isin(stage, ["III", "IV"])
        + 0.02 * (age - 60)
        + 0.35 * (expression["CCNE1"] - 6.0)
        + 0.25 * (expression["FOXM1"] - 6.0)
    )
    scale = 55.0 / np.exp(log_hazard)
    true_os = rng.exponential(scale)
    censoring = rng.uniform(18, 96, n_samples)
    os_months = np.round(np.minimum(true_os, censoring), 1)
    os_event = (true_os <= censoring).astype(int)

    clinical = pd.DataFrame({
        "sample_id": sample_ids,
        "stage": stage,
        "age": age.astype(int),
        "os_months": os_months,
        "os_event": os_event,
        "group": subtype,
    })
    expression_df = pd.DataFrame({"sample_id": sample_ids, **expression})

    rows = []
    for sample_id in sample_ids:
        for gene, probability in MUTATION_PROBABILITY.items():
            if rng.random() < probability:
                rows.append({
                    "sample_id": sample_id,
                    "gene": gene,
                    "variant_classification": rng.choice(VARIANT_CLASSES),
                })
    mutations = pd.DataFrame(rows)
    return expression_df, clinical, mutations


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        default=str(Path(__file__).resolve().parents[1] / "data" / "demo"),
        help="Directory for the synthetic CSV files.",
    )
    parser.add_argument("--n-samples", type=int, default=180)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    output = Path(args.output_dir)
    output.mkdir(parents=True, exist_ok=True)
    expression, clinical, mutations = generate(args.n_samples, args.seed)
    expression.to_csv(output / "synthetic_expression.csv", index=False)
    clinical.to_csv(output / "synthetic_clinical.csv", index=False)
    mutations.to_csv(output / "synthetic_mutations.csv", index=False)
    print(
        f"Wrote SYNTHETIC demo data ({len(clinical)} simulated samples) to {output}. "
        "These are not real patients and not TCGA data."
    )


if __name__ == "__main__":
    main()
