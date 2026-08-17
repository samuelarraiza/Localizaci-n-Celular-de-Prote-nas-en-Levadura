# Predicting Protein Localization in Yeast

Where inside a cell a protein ends up is tightly linked to what it does, which
makes localization worth predicting: mislocalized proteins are implicated in a
range of diseases, and knowing the target compartment matters for drug design
and for engineering enzyme production.

This project works through the UCI *Yeast* dataset — 1,484 proteins described by
8 molecular properties, each labelled with one of 10 localization sites — from
first look at the raw variables all the way to classification, and wraps the
whole thing in an interactive Shiny application.

The emphasis is deliberately on **understanding the data before modelling it**:
most of the work is exploratory analysis, dimensionality reduction and
clustering, with the classifiers arriving only once the structure of the data is
clear.

<p align="center">
  <img src="docs/cell-diagram.png" alt="Yeast cell with localization sites highlighted" width="45%">
  <img src="docs/variable-plots.png" alt="Distribution of the molecular properties by localization site" width="45%">
</p>

## The dataset

`data/yeast.data` is the Yeast dataset from the UCI Machine Learning Repository,
created by Kenta Nakai (Institute for Molecular and Cellular Biology, Osaka
University) and donated by Paul Horton in 1996. It is a public research dataset
containing no personal data. `data/yeast.names` is the original documentation,
included unchanged.

The 8 predictors are signal-sequence and amino-acid-composition scores — `mcg`,
`gvh`, `alm`, `mit`, `erl`, `pox`, `vac`, `nuc` — and the target `loc` is the
localization site (CYT, NUC, MIT, ME1/ME2/ME3, EXC, VAC, POX, ERL).

The published baseline for this dataset is around 55% accuracy, which is a
useful reminder of how hard the problem is: the classes are heavily imbalanced,
and many proteins genuinely move between compartments rather than sitting in
one, so a single-label target is an approximation to begin with.

## What the analysis covers

**Exploratory analysis** — every predictor examined on its own (distribution,
outliers, shape) and then against the target, with ANOVA to test whether the
group means actually differ by localization site. `erl` and `pox` get separate
treatment because they are effectively categorical.

**Structure and dimensionality** — correlation analysis, PCA, and factor
analysis to see how much of the 8-dimensional space is really independent.

**Clustering** — the Hopkins statistic first, to check the data is even
clusterable before spending effort on it, then K-means, hierarchical clustering
(AGNES) and DBSCAN, with `NbClust` and silhouette scores used to choose and
compare the number of clusters.

**Classification** — Box's M test to check the covariance assumptions that
discriminant analysis relies on, then mixture discriminant analysis (MDA) and
support vector machines.

## The Shiny application

`app.R` turns all of the above into a navigable interface: one tab per variable,
plus tabs for correlations, each clustering method, MDA, SVM, and a prediction
tab that takes the 8 properties of a protein and highlights the predicted
compartment on a rendered diagram of a yeast cell.

Several tabs recompute their models on load and are labelled as slow in the
interface — that is expected, not a bug.

## Running it

R with the following packages:

```r
install.packages(c(
  "shiny", "bslib", "ggplot2", "dplyr", "tidyr", "GGally", "patchwork",
  "reshape2", "gridExtra", "FactoMineR", "factoextra", "corrplot", "psych",
  "igraph", "tidygraph", "ggraph", "hopkins", "cluster", "biotools",
  "dbscan", "e1071", "caret", "NbClust", "mda", "knitr"
))
```

`drawCell`, used by the prediction tab to render the cell diagram, is **not on
CRAN**. Install it from GitHub, and note that it needs an internet connection at
runtime because it fetches the diagrams from the SwissBioPics API:

```r
remotes::install_github("svalvaro/drawCell")
```

Then, from the repository root:

```r
shiny::runApp("app.R")
```

To rebuild the written report instead:

```r
rmarkdown::render("analysis.Rmd")
```

## Layout

```
app.R                     Shiny application: EDA, clustering, classification, prediction
analysis.Rmd              the written report behind the app
data/yeast.data           UCI Yeast dataset
data/yeast.names          original UCI documentation
docs/analysis-report.html rendered report, readable without running R
docs/                     figures used in this README
```

If you only want to read the results, open `docs/analysis-report.html` — it is
the knitted report with all figures included.

## Credits

University project. Report and interface are in Spanish; this README is the
English summary.

The dataset is redistributed under the terms of the UCI Machine Learning
Repository. Please cite Horton & Nakai (1996), *A Probabilistic Classification
System for Predicting the Cellular Localization Sites of Proteins*, ISMB,
109–115, if you use it.
