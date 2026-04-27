## ============================================================================
## Dirichlet Multinomial Mixture (DMM) enterotype clustering
##
## This script clusters samples into enterotypes (community types) using the
## DMM model of Holmes et al. (2012), then visualises the clusters in the
## space spanned by Principal Coordinates Analysis (PCoA) of the Bray-Curtis
## dissimilarity matrix, with cluster identity shown as confidence ellipses
## from ade4::s.class (the "BCA-style" PCoA cluster visualisation).
##
## Pipeline overview:
##   1. Load count or relative-abundance data; if input is relative abundance,
##      it is scaled back to approximate counts because DMM requires count
##      input (multinomial likelihoods are undefined for fractions).
##   2. Fit DMM models with K = 1..K_MAX components and pick the optimum K
##      using the Laplace approximation to the marginal likelihood (this is
##      the standard model-selection criterion in the original Holmes 2012
##      paper).
##   3. Run PAM clustering on the Bray-Curtis distance matrix at the chosen
##      K. PAM gives deterministic, reproducible cluster labels; the labels
##      are written to a TSV so any downstream analysis can join them to
##      sample metadata without re-running the model.
##   4. Compute Between-Class Analysis (BCA) component scores per feature,
##      saved as a per-cluster driver table. BCA is what defines the
##      between-class projection used in the visualisation.
##   5. Compute PCoA via ade4::dudi.pco on the Bray-Curtis distance, then
##      render the cluster ellipses with ade4::s.class. This is the canonical
##      "DMM cluster scatter" figure shown in enterotype publications.
##
## Reference: Holmes I, Harris K, Quince C (2012) Dirichlet Multinomial
##            Mixtures: Generative Models for Microbial Metagenomics.
##            PLoS ONE 7(2):e30126.
## ============================================================================

library(DirichletMultinomial)
library(cluster)
library(vegan)
library(ade4)

set.seed(111)   # reproducibility for any stochastic tie-breaking in PAM/DMM

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
INPUT_FILE     <- "feature_table.csv"   # rows = features, cols = samples
K_MAX          <- 5                       # max number of DMM components to test
K_OVERRIDE     <- NA                      # set integer to override auto-pick
SCALING_FACTOR <- 100                     # used if input is relative abundance
OUTPUT_DIR     <- "DMM_results"

## Cluster colour palette used by s.class. The first K_OPTIMAL entries are
## consumed; extend this vector if you anticipate K > 5. Colours are taken
## from the NEJM palette (Lancet/NEJM/JAMA-style discrete colour scheme).
CLUSTER_COLORS <- c("#7876B1FF", "#20854EFF", "#E18727FF",
                    "#0072B5FF", "#EE4C97FF")

dir.create(OUTPUT_DIR, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Load data and orient as samples-as-rows
## ---------------------------------------------------------------------------
abundance <- read.csv(INPUT_FILE, header = TRUE, row.names = 1,
                      check.names = FALSE)
abundance <- t(abundance)

## DMM requires integer count data; if the input is relative abundance,
## multiply by a scaling factor and round to recover approximate counts.
## This is a documented and accepted workaround when raw counts are
## unavailable, although count-level input is preferred when possible.
is_count_data <- all(abundance %% 1 == 0) && all(abundance >= 0)
if (!is_count_data) {
  abundance <- round(abundance * SCALING_FACTOR)
}

## ---------------------------------------------------------------------------
## Fit DMM with K = 1..K_MAX components and pick the optimum K
## ---------------------------------------------------------------------------
## DirichletMultinomial::dmn() fits a mixture of Dirichlet-Multinomial
## distributions; we fit one model per candidate K and use the Laplace-
## approximated marginal likelihood as the model-selection criterion. The
## optimal K is the one that minimises the Laplace value (lower is better
## because Laplace is reported as a deviance-like quantity).
count_matrix <- as.matrix(abundance)
fits <- lapply(seq_len(K_MAX), dmn, count = count_matrix, verbose = TRUE)
laplace_values <- sapply(fits, laplace)

write.table(data.frame(K = seq_along(laplace_values),
                       Laplace = laplace_values),
            file.path(OUTPUT_DIR, "DMM_laplace.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

pdf(file.path(OUTPUT_DIR, "DMM_laplace.pdf"), height = 4, width = 5)
plot(laplace_values, type = "b",
     xlab = "Number of Dirichlet Components",
     ylab = "Laplace approximation", lwd = 2)
dev.off()

## Auto-pick K at the elbow of the Laplace curve. This finds the location
## of maximum curvature in the Laplace-vs-K trajectory, which corresponds
## to the point of diminishing returns from adding more components. The
## K_OVERRIDE config variable lets you force a specific K when visual
## inspection of the Laplace plot suggests a different choice.
laplace_diff2 <- diff(diff(laplace_values))
k_optimal <- if (!is.na(K_OVERRIDE)) {
  K_OVERRIDE
} else {
  which.max(abs(laplace_diff2)) + 1
}
cat("Selected number of enterotypes:", k_optimal, "\n")

## ---------------------------------------------------------------------------
## PAM clustering on Bray-Curtis distance for deterministic cluster labels
## ---------------------------------------------------------------------------
## PAM (Partitioning Around Medoids) gives deterministic cluster
## assignments at the chosen K. Although DMM itself can produce posterior
## cluster assignments via mixture(fits[[k]], assign = TRUE), using PAM on
## Bray-Curtis distance is more common in microbiome enterotype analyses
## (this matches the conventions of the Arumugam et al. 2011 enterotype
## framework). The silhouette coefficient quantifies cluster separation;
## values closer to 1 indicate well-separated clusters.
data_dist    <- vegdist(abundance, method = "bray")
data_cluster <- pam(as.dist(data_dist), k = k_optimal,
                    diss = TRUE)$clustering

silhouette_score <- mean(silhouette(data_cluster, data_dist)[, 3])

write.table(data.frame(Sample = rownames(abundance),
                       Cluster = data_cluster),
            file.path(OUTPUT_DIR, sprintf("pam_cluster_k%d.tsv", k_optimal)),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(sprintf("Silhouette coefficient (k=%d): %.4f",
                   k_optimal, silhouette_score),
           file.path(OUTPUT_DIR,
                     sprintf("silhouette_k%d.txt", k_optimal)))

## ---------------------------------------------------------------------------
## Between-Class Analysis (BCA) on PCA-rotated features
## ---------------------------------------------------------------------------
## BCA finds the linear combinations of features that maximise variance
## BETWEEN clusters, in contrast to PCA which maximises total variance.
## The resulting per-feature component scores quantify how strongly each
## feature contributes to between-cluster separation, which is how driver
## taxa are identified in the enterotype literature.
pca_obj <- dudi.pca(data.frame(abundance), scannf = FALSE, nf = k_optimal)
bca_obj <- bca(pca_obj, fac = as.factor(data_cluster),
               scannf = FALSE, nf = k_optimal)

## Transpose the BCA score matrix so features are rows and BCA components
## are columns. This matches the orientation researchers expect when
## reading a driver-feature table for the manuscript.
bca_table <- t(bca_obj$tab)
rownames(bca_table) <- colnames(abundance)
colnames(bca_table) <- paste0("Component_", seq_len(ncol(bca_table)))
write.table(bca_table,
            file.path(OUTPUT_DIR, "bca_drivers_table.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

## ---------------------------------------------------------------------------
## PCoA visualisation of clusters with confidence ellipses
## ---------------------------------------------------------------------------
## ade4::dudi.pco runs a PCoA (classical multidimensional scaling) on the
## Bray-Curtis distance matrix. We then call ade4::s.class to plot the
## sample points coloured by PAM cluster, with one labelled centroid +
## confidence ellipse per cluster. This is the standard "DMM cluster
## scatter" figure in enterotype publications. Axis limits are set
## generously so the ellipses are not clipped at the plot border.
pcoa_obj <- dudi.pco(data_dist, scannf = FALSE, nf = k_optimal)

pdf(file.path(OUTPUT_DIR,
              sprintf("pcoa_cluster_visualization_k%d.pdf", k_optimal)),
    height = 5.5, width = 5.5)
s.class(pcoa_obj$li,
        fac      = as.factor(data_cluster),
        col      = CLUSTER_COLORS[seq_len(k_optimal)],
        label    = paste0("E", seq_len(k_optimal)),
        xlim     = c(-0.6, 0.6),
        ylim     = c(-0.8, 0.6),
        grid     = FALSE,
        clabel   = 1,        # label size for cluster labels
        cpoint   = 1,        # point size for samples
        cstar    = 1,        # spider-leg length from centroid to points
        cellipse = 1.5)      # ellipse scale factor (1.5 SD by default)
dev.off()

## ---------------------------------------------------------------------------
## Save final sample-to-enterotype mapping as the headline output
## ---------------------------------------------------------------------------
write.csv(data.frame(Sample     = rownames(abundance),
                     Enterotype = paste0("E", data_cluster)),
          file.path(OUTPUT_DIR, "sample_enterotype_mapping.csv"),
          row.names = FALSE)
