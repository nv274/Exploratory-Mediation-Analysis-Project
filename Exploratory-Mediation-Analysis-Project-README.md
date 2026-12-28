# High-Dimensional Mediation Analysis in R

An exploratory statistical study of how intermediate variables explain the relationship between an exposure and an outcome, using the five example datasets from the **HIMA (High-Dimensional Mediation Analysis)** R package.

[Analysis report (HTML)](HimaDemo.html) · [R Markdown source](HimaDemo.Rmd)

## Research Questions

- Can high-dimensional mediation methods recover the underlying mediators from a large candidate set?
- How do mediator-adjusted models compare with baseline models that account only for treatment and covariates?
- How do estimated direct and indirect contributions vary with outcome type, treatment, age, and other covariates?

## Methodology

The study compares six HIMA methods and an MCP-penalized fit across different statistical settings.

| Example | Statistical setting | Methods examined |
| --- | --- | --- |
| 1 | Continuous outcome and binary treatment | Classic HIMA, debiased Lasso HIMA, MCP, eHIMA |
| 2 | Binary disease outcome | Classic HIMA, MCP |
| 3 | Time-to-event outcome | Survival HIMA |
| 4 | Compositional microbiome mediators | Microbiome HIMA |
| 5 | Continuous exposure and outcome | Quantile HIMA at the 30th, 50th, and 70th percentiles |

The analysis examines how screening, penalized regression, and multiple-testing procedures identify mediators. For each selected mediator, the product of the estimated exposure-to-mediator and mediator-to-outcome coefficients (alpha × beta) represents a model-based indirect-effect estimate.

### Analysis workflow

1. Load the five example datasets and examine distributions and covariates.
2. Fit baseline outcome models and identify candidate mediators with HIMA.
3. Estimate direct and indirect contributions using reusable R functions.
4. Visualize adjusted predictions, effect distributions, and residuals.
5. Investigate associations and subgroup differences using rank correlation, normality checks, Kruskal–Wallis tests, and bootstrap resampling.

## Selected observations

- In Example 1, the compared methods recovered the same three simulated mediators (M1, M2, and M3), with closely matching mediator-to-outcome coefficient estimates.
- In Example 2, classic HIMA and the MCP fit recovered the same three mediators; the report compares binary outcome predictions using log loss, confusion matrices, and the Matthews correlation coefficient.
- The survival, microbiome, and quantile examples illustrate how the mediation workflow changes with the structure of the data and outcome.

These observations come from the exploratory report, not an independent benchmark. They do not establish causal identification or out-of-sample predictive performance; those require additional assumptions and validation.

## Repository structure

| File | Purpose |
| --- | --- |
| [HimaDemo.Rmd](HimaDemo.Rmd) | Main analysis and methodological explanations |
| [HimaDemo.html](HimaDemo.html) | Rendered report with figures and results |
| [functions.pck](functions.pck) | Reusable effect-estimation, plotting, and statistical-testing functions |
| [HIMA Demo 10-28 Update.R](HIMA%20Demo%2010-28%20Update.R) | Exploratory R analysis script |
| [Hima Demo Data Analysis.R](Hima%20Demo%20Data%20Analysis.R) | Additional analysis script |
| [HIMA Test.Rproj](HIMA%20Test.Rproj) | RStudio project configuration |

## Getting started

Clone the repository and open the RStudio project.

```bash
git clone https://github.com/nv274/Exploratory-Mediation-Analysis-Project.git
cd Exploratory-Mediation-Analysis-Project
```

Install the packages imported by the report:

```r
install.packages(c(
  "HIMA", "ggplot2", "survival", "FSA", "broom",
  "boot", "reshape2", "rmarkdown", "knitr"
))
```

From the repository directory, open `HimaDemo.Rmd` in RStudio or render it:

```r
rmarkdown::render("HimaDemo.Rmd")
```

The example datasets are loaded from HIMA's bundled `himaDat` object. The scripts were developed against an earlier HIMA interface, so compatible package versions may be needed. The report permits chunk errors; inspect the rendered output before relying on its results.

## Technologies

R · R Markdown · HIMA · ggplot2 · Survival analysis · Penalized regression · Statistical inference · Bootstrap resampling

## Author

Nandish Verma
