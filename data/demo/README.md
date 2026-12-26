# Synthetic demo data

The CSV files in this directory are **fully simulated** by
`scripts/generate_demo_data.py` (fixed seed 42): 180 invented samples
(`SYN-001` … `SYN-180`), 16 genes, and survival times drawn from a simple
hazard model with deliberately built-in effects.

They are **not real patients, not TCGA-OV data, and not research results**.
They exist only so the application and tests run out of the box. To analyse
a real cohort, export your data into the schema documented in the project
README and upload it through the app; do not commit real cohort CSVs to
this repository (see `.gitignore`).
