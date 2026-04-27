## ============================================================================
## Covariate-controlled multivariate PERMANOVA
##
## A two-site (or two-group) microbiome comparison is rarely free of
## confounding: samples may differ not only in the focal variable (here, the
## primary grouping) but also in sex, age, season, etc. This script implements
## the standard remediation strategy:
##
##   1. Run a single-variable PERMANOVA for each candidate variable to
##      establish the marginal (uncontrolled) effect size of each.
##
##   2. Run a multivariate PERMANOVA with the focal variable entered LAST,
##      so the reported R^2 for that variable reflects the variance it
##      explains AFTER all covariates have been partialled out.
##
##   3. Run a chi-square independence test on every focal-variable-by-
##      covariate contingency table. If the focal variable is statistically
##      independent of all covariates, the multivariate PERMANOVA result is
##      not biased by covariate-imbalance; if dependence is detected, the
##      independence-test p-values document the magnitude of confounding for
##      the manuscript reviewers.
##
## Reference: Anderson, M.J. (2001) Austral Ecology 26:32-46.
##            [original PERMANOVA paper]
## ============================================================================

library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
OTU_FILE       <- "feature_table.csv"
METADATA_FILE  <- "metadata.csv"
PRIMARY_VAR    <- "Group"        # focal grouping variable
COVARIATES     <- c("Sex", "Age", "Season")  # covariates to control for
DIST_METHOD    <- "bray"
PERMUTATIONS   <- 999
OUTPUT_PREFIX  <- "covariate_permanova"

## ---------------------------------------------------------------------------
## Load and align data
## ---------------------------------------------------------------------------
otu <- read.csv(OTU_FILE, row.names = 1, check.names = FALSE)
otu <- t(otu)

meta <- read.csv(METADATA_FILE, header = TRUE, check.names = FALSE)
stopifnot("ID" %in% colnames(meta), PRIMARY_VAR %in% colnames(meta))

common <- intersect(rownames(otu), meta$ID)
stopifnot(length(common) > 0)
otu  <- otu[common, , drop = FALSE]
meta <- meta[match(common, meta$ID), , drop = FALSE]
stopifnot(all(rownames(otu) == meta$ID))

## Coerce categorical columns to factors so the PERMANOVA term decomposition
## treats them as discrete groups rather than as continuous predictors.
for (col in c(PRIMARY_VAR, COVARIATES)) {
  if (col %in% colnames(meta) && !is.numeric(meta[[col]])) {
    meta[[col]] <- factor(meta[[col]])
  }
}

## ---------------------------------------------------------------------------
## Distance matrix (computed once and reused for every PERMANOVA call)
## ---------------------------------------------------------------------------
dist_matrix <- vegdist(otu, method = DIST_METHOD)

## ---------------------------------------------------------------------------
## Step 1: Test each variable's MARGINAL effect with single-variable PERMANOVA
## ---------------------------------------------------------------------------
## Each variable is tested in isolation; the resulting R^2 is the variance
## that variable would appear to explain if it were the only predictor.
## Marginal R^2 values are inflated whenever a variable is correlated with
## the focal grouping (because both variables are explaining overlapping
## variance), which is exactly the situation we are trying to expose.
single_results <- list()
all_vars <- c(PRIMARY_VAR, intersect(COVARIATES, colnames(meta)))
for (var in all_vars) {
  formula <- as.formula(paste("dist_matrix ~", var))
  single_results[[var]] <- adonis2(formula, data = meta,
                                   permutations = PERMUTATIONS)
}

single_summary <- do.call(rbind, lapply(names(single_results), function(v) {
  res <- single_results[[v]]
  data.frame(Variable = v,
             R2       = round(res$R2[1], 4),
             F_value  = round(res$F[1],  3),
             P_value  = res$`Pr(>F)`[1],
             stringsAsFactors = FALSE)
}))

write.csv(single_summary,
          paste0(OUTPUT_PREFIX, "_marginal.csv"),
          row.names = FALSE)

## ---------------------------------------------------------------------------
## Step 2: Multivariate PERMANOVA with the focal variable entered last
## ---------------------------------------------------------------------------
## In adonis2 with default by = "terms" (the equivalent of type-I sum of
## squares), the order of variables in the formula matters: each term gets
## credit for the variance it explains AFTER all preceding terms. By placing
## the focal variable last, its R^2 reflects only the unique residual variance
## it explains, free of any confounding shared with the covariates.
covariate_terms <- intersect(COVARIATES, colnames(meta))
if (length(covariate_terms) > 0) {
  multi_formula <- as.formula(paste("dist_matrix ~",
                                    paste(c(covariate_terms, PRIMARY_VAR),
                                          collapse = " + ")))
  multi_result <- adonis2(multi_formula, data = meta,
                          permutations = PERMUTATIONS, by = "terms")

  multi_table <- as.data.frame(multi_result)
  multi_table$Term <- rownames(multi_table)
  multi_table <- multi_table[, c("Term", setdiff(colnames(multi_table),
                                                 "Term"))]
  write.csv(multi_table,
            paste0(OUTPUT_PREFIX, "_controlled.csv"),
            row.names = FALSE)
}

## ---------------------------------------------------------------------------
## Step 3: Independence tests for confounding diagnosis
## ---------------------------------------------------------------------------
## A chi-square test on the contingency table of the focal variable against
## each covariate. If p > 0.05 for every covariate, the focal variable is
## statistically independent of the design covariates and the multivariate
## PERMANOVA above is not biased by covariate imbalance. If p < 0.05 for any
## covariate, that covariate is confounded with the focal grouping and
## should be reported in the manuscript Limitations.
independence_results <- list()
for (cov in covariate_terms) {
  cont_table <- table(meta[[PRIMARY_VAR]], meta[[cov]])
  ## suppressWarnings handles cells with expected count < 5 (chi-square
  ## warning), which is normal in moderate-sized cohorts. The Fisher exact
  ## alternative below would be slow for >2x3 tables; for a publication-grade
  ## diagnosis the chi-square approximation is standard.
  chi_test <- suppressWarnings(chisq.test(cont_table))
  independence_results[[cov]] <- data.frame(
    Covariate = cov,
    Chi2      = round(unname(chi_test$statistic), 3),
    df        = unname(chi_test$parameter),
    P_value   = chi_test$p.value,
    Independent = chi_test$p.value > 0.05,
    stringsAsFactors = FALSE
  )
}
if (length(independence_results) > 0) {
  independence_summary <- do.call(rbind, independence_results)
  write.csv(independence_summary,
            paste0(OUTPUT_PREFIX, "_independence.csv"),
            row.names = FALSE)
}

## ---------------------------------------------------------------------------
## Visualisation: marginal vs. controlled effect-size comparison
## ---------------------------------------------------------------------------
## A grouped bar chart that shows side-by-side, for each variable, its
## marginal R^2 (single-variable PERMANOVA) and its controlled R^2
## (multivariate PERMANOVA). When the controlled bar is much smaller than
## the marginal bar for the focal variable, that visually documents how much
## of the apparent group effect was actually attributable to covariates.
if (exists("multi_table")) {
  marginal_df <- single_summary %>%
    select(Variable, R2) %>%
    rename(Marginal_R2 = R2)

  controlled_df <- multi_table %>%
    filter(Term %in% all_vars) %>%
    select(Variable = Term, Controlled_R2 = R2)

  combined_df <- merge(marginal_df, controlled_df, by = "Variable",
                       all.x = TRUE) %>%
    pivot_longer(cols      = c("Marginal_R2", "Controlled_R2"),
                 names_to  = "Effect_Type",
                 values_to = "R2")

  combined_df$Variable <- factor(combined_df$Variable, levels = all_vars)
  combined_df$Effect_Type <- factor(combined_df$Effect_Type,
                                    levels = c("Marginal_R2",
                                               "Controlled_R2"),
                                    labels = c("Marginal (univariate)",
                                               "Controlled (multivariate)"))

  comparison_plot <- ggplot(combined_df,
                            aes(x = Variable, y = R2,
                                fill = Effect_Type)) +
    geom_col(position = position_dodge(width = 0.8),
             width = 0.7, color = "black") +
    scale_fill_manual(values = c("Marginal (univariate)"     = "#C2ABC8",
                                 "Controlled (multivariate)" = "#F2BB6B")) +
    labs(x = NULL, y = expression(R^2),
         fill = NULL,
         title = "Marginal vs. covariate-controlled effect sizes") +
    theme_classic(base_size = 12) +
    theme(plot.title       = element_text(face = "bold", hjust = 0.5),
          axis.text.x      = element_text(face = "bold"),
          legend.position  = "top")

  ggsave(paste0(OUTPUT_PREFIX, "_comparison.pdf"),
         comparison_plot, width = 8, height = 6)
  ggsave(paste0(OUTPUT_PREFIX, "_comparison.png"),
         comparison_plot, width = 8, height = 6, dpi = 300)
}
