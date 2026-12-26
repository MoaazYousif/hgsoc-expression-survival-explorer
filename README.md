# HGSOC Expression & Survival Explorer

An interactive, exploratory tool for examining gene expression, stage/group
differences, mutation frequency and overall survival in high-grade serous
ovarian cancer (HGSOC) cohorts. It is designed for real exported cohort data
(for example TCGA-OV obtained through the NCI Genomic Data Commons or
cBioPortal) in a simple documented CSV schema, and it ships with a clearly
labelled **synthetic** demo cohort so it runs out of the box.

> **Exploratory research tool only.** This software is not a diagnostic,
> prognostic or clinical decision-making device. Single-gene, unadjusted
> associations — especially median-split survival curves — are
> hypothesis-generating and require independent validation before any
> biological or clinical interpretation.

## Features

- **Gene search/select** across all genes in the uploaded expression table.
- **Expression by stage or group**: box plot with individual samples,
  per-group n/median/IQR, Mann-Whitney U (two groups) or Kruskal-Wallis
  (three or more groups), with an effect size (rank-biserial correlation or
  epsilon-squared) reported alongside the p-value.
- **Survival by median-split expression**: Kaplan-Meier curves with 95%
  confidence intervals (Greenwood variance, log-log transform), median
  overall survival per group, and a two-group log-rank test. The
  Kaplan-Meier estimator and log-rank test are implemented in this
  repository and unit-tested against hand-checkable cases.
- **Optional Cox proportional-hazards model** (expression group + age +
  stage) when the `lifelines` package is installed.
- **Mutation frequency** bar chart: percentage of cohort samples with at
  least one variant per gene (a sample with several variants in one gene
  counts once).
- **Upload your own cohort** CSVs, or explore the bundled synthetic demo.
- **Downloadable analysis summary** (CSV) recording the gene, tests,
  effect sizes, median split and survival results.
- A Streamlit-free core package (`hgsoc_explorer`) so every analysis can
  also be run and tested headlessly from scripts.

## Demo data vs. real data

The files in `data/demo/` (`synthetic_expression.csv`,
`synthetic_clinical.csv`, `synthetic_mutations.csv`) are **fully simulated**
by `scripts/generate_demo_data.py` with a fixed random seed: 180 invented
samples (`SYN-001` … `SYN-180`), 16 genes, and survival times drawn from a
simple hazard model in which stage, age and CCNE1/FOXM1 expression were
deliberately given an effect. They are **not real patients and not TCGA
data**, and no result obtained from them is a scientific finding. They exist
only to demonstrate the interface and to exercise the tests.

To analyse a real cohort, export your data into the schema below and use
the "Upload my cohort CSVs" option in the app. Nothing is uploaded to any
server by this code; files are processed in the local Streamlit session.

### Obtaining TCGA-OV data (general steps)

1. **Genomic Data Commons (GDC):** select the TCGA-OV project, choose
   RNA-seq gene expression (for example STAR-counts-derived TPM/FPKM) and
   clinical data, add the files to your cart and download them, respecting
   the GDC data-use terms. Aggregate the per-sample expression files into
   one matrix, keep primary-tumour samples, log2-transform TPM/FPKM
   (typically `log2(x + 1)`), and reshape to the schema below.
2. **cBioPortal:** open the ovarian serous cystadenocarcinoma (TCGA)
   study, use the download options for mRNA expression, clinical data and
   mutations, then reshape the downloaded tables to the schema below
   (sample IDs must match exactly across files).
3. Derive `os_months` from overall-survival days (days / 30.44) and code
   `os_event` as 1 for death and 0 for censoring at last follow-up.
4. Check the cohort definition you actually downloaded (sample type,
   duplicates, missing stage/survival) and record it in your own analysis
   notes; this tool reports how many samples failed to match across files
   rather than silently dropping them.

Access terms, cohort composition and available fields change over time;
always follow the current documentation and data-use agreements of the
source you download from.

## Input schemas

### Expression CSV

| Column | Meaning |
|---|---|
| `sample_id` | Unique sample identifier, matching the clinical file |
| one column per gene | Numeric expression, already on a log2 scale (e.g. log2 TPM or log2 FPKM) |

Raw counts are **not** normalised by this tool; normalise and transform
before upload.

### Clinical CSV

| Column | Meaning |
|---|---|
| `sample_id` | Unique sample identifier |
| `stage` | FIGO stage label (e.g. `I`, `II`, `III`, `IV`) |
| `age` | Age at diagnosis in years (numeric) |
| `os_months` | Overall-survival time in months (numeric, ≥ 0) |
| `os_event` | `1` = death, `0` = censored at `os_months` |
| `group` | Any grouping label (e.g. molecular subtype or cohort) |

### Mutations CSV (optional)

| Column | Meaning |
|---|---|
| `sample_id` | Sample with the variant |
| `gene` | Gene symbol |
| `variant_classification` | e.g. `Missense_Mutation`, `Nonsense_Mutation`, `Frame_Shift_Del` |

One row per variant call; a sample may appear many times. Mutation
frequencies use the full matched cohort as the denominator.

## Installation and use

Requires Python 3.10 or newer.

```bash
git clone <this-repository>
cd hgsoc-expression-survival-explorer
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
streamlit run app.py
```

Headless use of the core package (no Streamlit):

```bash
pip install -e .
python scripts/smoke_run.py      # runs the full pipeline on the synthetic demo, writes SVG figures to outputs/
pytest                           # unit tests
python scripts/generate_demo_data.py   # regenerate the synthetic demo cohort
```

Example:

```python
from hgsoc_explorer.data import load_expression, load_clinical, align_cohort
from hgsoc_explorer.stats import expression_by_group, median_split
from hgsoc_explorer.survival import kaplan_meier, logrank_test

cohort, report = align_cohort(
    load_expression("expression.csv"), load_clinical("clinical.csv"))
print(expression_by_group(cohort, "CCNE1", "stage"))
labels, median = median_split(cohort["CCNE1"].to_numpy())
print(logrank_test(cohort["os_months"], cohort["os_event"], labels))
```

## Methods and caveats

- **Median splits** dichotomise a continuous measurement at a
  cohort-specific cut-point. This discards information, reduces power,
  makes results hard to transport to other cohorts, and can exaggerate
  group separation. Prefer continuous modelling (for example Cox
  regression on log2 expression) for any follow-up analysis, and never
  choose the cut-point by optimising the p-value.
- **Multiple testing:** the app tests one gene at a time and applies no
  correction. Screening many genes and reporting only the smallest
  p-value will produce false positives; pre-specify genes of interest or
  correct for the number examined.
- **Confounding:** expression-by-stage and unadjusted survival comparisons
  do not account for age, stage, residual disease, treatment, BRCA/HRD
  status or batch effects. The optional Cox model adjusts only for the
  covariates shown, and proportional-hazards assumptions are not checked
  automatically.
- **Censoring** is assumed non-informative, as in standard Kaplan-Meier
  and log-rank analysis. Individuals censored at time *t* are treated as
  at risk at *t*.
- **Expression scale:** values are assumed to be comparable log2 TPM/FPKM
  across samples. Mixing normalisation methods or cohorts without batch
  correction invalidates group comparisons.
- **Mutation frequency** depends on the variant-calling and filtering
  pipeline behind the uploaded file; frequencies are not comparable
  across differently processed cohorts.
- Findings from any single cohort, including TCGA-OV, need **external
  validation** in an independent cohort before they can support a
  biomarker claim.

## Project structure

```
app.py                          Streamlit interface
src/hgsoc_explorer/
  data.py                       loading + schema validation
  stats.py                      group comparisons, median split, mutation frequency
  survival.py                   Kaplan-Meier, log-rank, optional Cox model
  plots.py                      matplotlib figures (SVG)
scripts/
  generate_demo_data.py         synthetic demo cohort generator
  smoke_run.py                  headless end-to-end run on the demo data
data/demo/                      synthetic demo CSVs (simulated, not patients)
tests/                          pytest suite
```

## Citation

If you use this software, please cite it using the metadata in
[`CITATION.cff`](CITATION.cff).

## Author

**Moaaz M. Saadaldin** — bioinformatics researcher working on computational
discovery and validation of molecular biomarkers for early detection of
high-grade serous ovarian cancer. ORCID: 0000-0002-0491-661X.

## Licence

MIT — see [`LICENSE`](LICENSE).
