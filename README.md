# Microbiome Comparative Analysis — R Pipeline

A complete R analysis pipeline for comparing microbial communities between two
or more groups using shotgun metagenomic feature tables. The repository covers
diversity analysis (alpha and beta), differential abundance, community
assembly mechanisms, enterotype clustering, niche analysis, co-occurrence
networks, covariate-controlled hypothesis testing, and phylogenetic
reconstruction.

The scripts are intentionally self-contained: each one reads a small set of
input files, runs a complete analysis, and writes its outputs (CSV tables,
PDFs, PNGs) to the working directory. They are designed to be reproducible
on a fresh R installation and to be reusable for any two-group (or n-group)
microbial-community comparison, not only for the dataset they were originally
written for.

## Repository structure

The numeric prefix on each filename indicates the recommended order in which
the scripts can be run, although every script is independent and can be
executed on its own.

```
.
├── 01_alpha_diversity.R           Alpha-diversity comparison (Shannon/Simpson/etc.)
├── 02_pcoa_permanova.R            PCoA ordination + PERMANOVA + PERMDISP2
├── 03_lefse_differential.R        LEfSe differential abundance + cladogram
├── 04_neutral_community_model.R   Sloan neutral community model (NCM)
├── 05_stochasticity_ratio.R       NST / MST stochasticity-ratio comparison
├── 06_dmm_enterotype.R            DMM enterotype clustering + driver taxa
├── 07_niche_width.R               Niche width and pairwise niche overlap
├── 08_cooccurrence_network.R      Network construction + robustness analysis
├── 09_covariate_permanova.R       Covariate-controlled PERMANOVA
├── 10_phylogenetic_tree.R         ML phylogeny with bootstrap support
└── README.md
```

## Input data conventions

To minimise per-script configuration, the pipeline assumes a small set of
shared file conventions. You can override any of these by editing the user
configuration block at the top of the relevant script.

The **feature table** is a CSV file where rows are features (taxa, KEGG
orthologs, MetaCyc pathways, CAZy families, etc.) and columns are samples,
with the first column reserved for the feature ID and used as `row.names`.
For analyses that internally orient samples-as-rows (e.g., PCoA, niche
width), the script transposes the table after reading; you do not need to
pre-transpose.

The **metadata** file is a CSV file with one row per sample. It must contain
a column named `ID` (or be set up with `row.names = 1` for scripts that read
sample IDs from the row names) plus any number of categorical or continuous
columns describing the samples. Key columns referenced across multiple
scripts are `Group` (the primary grouping variable) and any covariates such
as `Sex`, `Age`, or `Season`.

The **taxonomy** file (used only by `03_lefse_differential.R`) is a CSV file
where rows are features and columns are taxonomic ranks (`Kingdom`, `Phylum`,
..., `Species`); this matches the conventions of the microeco package.

## Quick start

After cloning the repository and opening R in the project directory, install
the necessary CRAN and Bioconductor packages once:

```r
install.packages(c(
  "ggplot2", "dplyr", "tidyr", "patchwork", "readxl", "openxlsx",
  "vegan", "ade4", "spaa", "Hmisc", "minpack.lm", "multcompView",
  "cluster", "ape", "phangorn", "igraph", "ggpubr", "ggsci",
  "microeco"
))

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("Biostrings", "DECIPHER", "DirichletMultinomial"))
```

Then place your feature table and metadata in the working directory, edit the
user-configuration block at the top of the script you want to run, and source
it. For example, to run the alpha-diversity comparison:

```r
source("01_alpha_diversity.R")
```

## How each script works

Below is a brief outline of the methodology in each script. Every script
contains a more detailed comment block at the top with the full explanation,
the relevant references, and the expected input format.

The first script, `01_alpha_diversity.R`, takes a wide-format Excel sheet
where each non-key column is a group's per-sample diversity values, removes
IQR-based outliers, runs a Kruskal-Wallis test (with pairwise Wilcoxon FDR
follow-up for more than two groups), and produces a publication-style bar
plot with mean error bars, jittered raw points, a LOESS trend line, and
compact-letter-display significance markers.

The second script, `02_pcoa_permanova.R`, computes the Bray-Curtis
dissimilarity matrix from a feature table, performs PCoA, and tests group
differences with both PERMDISP2 (multivariate dispersion homogeneity, which
checks whether groups have similar within-group variation) and PERMANOVA
(adonis2, which tests whether group centroids differ). The output is a
four-panel figure with the main ordination scatter, marginal box plots, and
a corner panel reporting the PERMANOVA statistics.

The third script, `03_lefse_differential.R`, builds a microeco microtable
object and runs LEfSe (Linear discriminant analysis Effect Size), which
combines a Kruskal-Wallis screen with LDA effect-size estimation to identify
features with both statistical significance and a meaningful magnitude of
between-group difference. Outputs include the full differential-abundance
table plus an LDA bar plot and a cladogram of differentially abundant
lineages.

The fourth script, `04_neutral_community_model.R`, fits the Sloan neutral
community model using non-linear least squares to predict each feature's
expected occurrence frequency from its mean relative abundance, under the
assumption that community assembly is driven entirely by stochastic dispersal
and ecological drift. Features above the 95% prediction band are interpreted
as enriched beyond neutral expectation, those below as suppressed below
neutral expectation, and those inside as consistent with neutrality. The
output is the canonical NCM scatter plot with an inset pie chart of class
proportions.

The fifth script, `05_stochasticity_ratio.R`, takes a wide-format file of
NST (or MST, ST, etc.) values and produces a between-group comparison plot.
The script auto-detects whether the data span negative values and switches
between `geom_col` (for non-negative ranges) and `geom_rect` (for mixed-sign
ranges), so the plotting layer is always rendered correctly. A reference
line at 0.5 marks the conventional boundary between deterministic and
stochastic assembly regimes.

The sixth script, `06_dmm_enterotype.R`, applies the Dirichlet Multinomial
Mixture model to cluster samples into enterotypes, picks the optimal number
of components via the Laplace approximation to the marginal likelihood, runs
PAM clustering on the Bray-Curtis distance to assign deterministic cluster
labels, computes Between-Class Analysis component scores per feature for
the manuscript driver-taxa table, and produces the canonical PCoA cluster
scatter plot with confidence ellipses (using ade4::dudi.pco and s.class).
The script's scope is intentionally focused on clustering and visualisation;
downstream tests of enterotype-by-metadata associations are out of scope
here and would be implemented in a separate script that joins the saved
sample-to-enterotype mapping (`sample_enterotype_mapping.csv`) to whatever
metadata table the user wishes to test against.

The seventh script, `07_niche_width.R`, computes the Levins and Shannon
niche-width indices for each sample (a measure of how broadly each sample
uses the available genus pool) and the pairwise Levins niche-overlap index
between every pair of genera within each group separately (a measure of how
similarly two genera are distributed across samples). Group differences in
both metrics are tested with Wilcoxon rank-sum tests.

The eighth script, `08_cooccurrence_network.R`, builds a separate
correlation-based co-occurrence network for each group using the microeco
trans_network class, computes global topological properties (modularity,
clustering coefficient, degree distribution), and tests network robustness
under two complementary node-removal strategies: random failure (averaged
over many replicates) and targeted attack on hubs (deterministic, by
decreasing degree). The original analysis duplicated these steps separately
for each group; this version uses a single reusable function so all groups
go through identical processing for fair comparison.

The ninth script, `09_covariate_permanova.R`, addresses the standard
problem in two-site microbiome comparisons: the focal grouping variable is
often correlated with covariates such as sex, age, or season, so a naive
single-variable PERMANOVA can dramatically overstate the focal variable's
effect. The script reports each variable's marginal R² (single-variable
PERMANOVA), runs a multivariate PERMANOVA with the focal variable entered
last so its R² reflects only residual unique variance, and runs chi-square
independence tests on every focal-by-covariate contingency table to expose
any residual confounding.

The tenth script, `10_phylogenetic_tree.R`, runs an end-to-end ML
phylogenetic reconstruction from a FASTA file: deduplication, alignment with
MAFFT (with a DECIPHER fallback if MAFFT is not installed), trimming with
trimAl `-automated1` (with a gap-proportion fallback), substitution-model
selection across six standard nucleotide models with G/I variants ranked by
AICc, ML tree optimisation under the best model, midpoint or outgroup
rooting, and non-parametric bootstrap with the publication-standard 1000
replicates.

## Reproducibility notes

Random-seed-dependent steps (DMM model fitting, network bootstrap, PERMANOVA
permutations) use either an explicit `set.seed(111)` call or a sufficient
number of permutations/replicates (999 for PERMANOVA, 1000 for tree
bootstrap, 100 for network random-failure simulation) that the reported
statistics are stable across runs. The phylogenetic-tree script writes
`sessionInfo.txt` for full reproducibility metadata. For the other scripts,
running `sessionInfo()` after sourcing any of them produces equivalent
provenance documentation that you can attach to a manuscript supplement.

## Citation

If you use this pipeline in published work, please cite the methodological
references documented in the comment block at the top of each script (Sloan
et al. 2006 for NCM, Holmes et al. 2012 for DMM, Anderson 2001 for
PERMANOVA, Levins 1968 for niche width, Albert et al. 2000 for network
robustness, etc.) along with the original publication accompanying this
codebase.

## License

This codebase is released under the MIT License; see `LICENSE` for the full
text.
