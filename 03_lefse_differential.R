## ============================================================================
## LEfSe (Linear discriminant analysis Effect Size) differential abundance
## - Builds a microeco microtable from feature counts, taxonomy, and metadata
## - Runs LEfSe with the standard Kruskal-Wallis screen + LDA effect-size step
## - Exports the differential-abundance table and produces a publication-style
##   LDA bar plot and cladogram
##
## Input expectations:
##   - feature_table.csv : rows = features (taxa or pathways), cols = samples,
##                         first column = feature ID (set as row.names)
##   - taxonomy.csv      : rows = features, taxonomy columns matching microeco
##                         conventions (e.g. Kingdom, Phylum, ... Species)
##   - metadata.csv      : rows = samples (first column as row.names),
##                         contains the grouping column specified below
## ============================================================================

library(microeco)
library(magrittr)
library(ggplot2)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
OTU_FILE     <- "feature_table.csv"
TAX_FILE     <- "taxonomy.csv"
GROUP_FILE   <- "metadata.csv"
GROUP_COLUMN <- "Group"           # name of the grouping column in metadata
TAXA_LEVEL   <- "Microbe"          # taxonomic level for cladogram labelling
LDA_THRESHOLD <- 2                 # standard LEfSe threshold
ALPHA        <- 0.05               # significance level for LEfSe
GROUP_COLORS <- c("#F2BB6B", "#C2ABC8", "#DE7833", "#912C2C", "#276C9E")
TOP_N_TAXA   <- 20                 # number of top features to display in plots
OUTPUT_DIFF  <- "lefse_differential.csv"
OUTPUT_BAR   <- "lefse_lda_bar"
OUTPUT_CLADE <- "lefse_cladogram"

## ---------------------------------------------------------------------------
## Load data and harmonise sample order
## ---------------------------------------------------------------------------
otu   <- read.csv(OTU_FILE,   row.names = 1, check.names = FALSE)
tax   <- read.csv(TAX_FILE,   row.names = 1)
group <- read.csv(GROUP_FILE, row.names = 1)

## Make sure feature-table columns match metadata rows in the same order
common_samples <- intersect(colnames(otu), rownames(group))
stopifnot(length(common_samples) > 0)
otu   <- otu[, common_samples, drop = FALSE]
group <- group[common_samples, , drop = FALSE]

## Synchronise tax with otu in case any features were dropped upstream
tax <- tax[rownames(tax) %in% rownames(otu), , drop = FALSE]

## ---------------------------------------------------------------------------
## Build microtable object
## ---------------------------------------------------------------------------
dataset <- microtable$new(sample_table = group,
                          otu_table    = otu,
                          tax_table    = tax)
dataset$tidy_dataset()

## ---------------------------------------------------------------------------
## LEfSe analysis
## ---------------------------------------------------------------------------
lefse <- trans_diff$new(dataset      = dataset,
                        method       = "lefse",
                        group        = GROUP_COLUMN,
                        taxa_level   = TAXA_LEVEL,
                        alpha        = ALPHA,
                        p_adjust_method   = "fdr",
                        lefse_min_subsam  = 10,
                        filter_thres      = 1e-6,
                        nresam            = 0.6667,
                        boots             = 30)

write.csv(lefse$res_diff, OUTPUT_DIFF, row.names = FALSE)

## ---------------------------------------------------------------------------
## LDA bar plot with bold, italic taxonomic labels
## ---------------------------------------------------------------------------
bar_plot <- lefse$plot_diff_bar(
  color_values     = GROUP_COLORS,
  use_number       = seq_len(TOP_N_TAXA),
  threshold        = LDA_THRESHOLD,
  group_aggre      = TRUE,
  group_two_sep    = TRUE,
  coord_flip       = TRUE,
  add_sig          = TRUE,
  add_sig_increase = 0.1,
  keep_full_name   = FALSE,
  keep_prefix      = FALSE,
  heatmap_cell     = "P.unadj",
  heatmap_sig      = "Significance"
) +
  theme(axis.text.x  = element_text(face = "bold", size = 12),
        axis.text.y  = element_text(face = "bold.italic", size = 12),
        axis.title   = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.text  = element_text(face = "bold"),
        strip.text   = element_text(face = "bold"))

ggsave(paste0(OUTPUT_BAR, ".pdf"), bar_plot, width = 10, height = 8)
ggsave(paste0(OUTPUT_BAR, ".png"), bar_plot, width = 10, height = 8, dpi = 300)

## ---------------------------------------------------------------------------
## Cladogram of differentially abundant lineages
## ---------------------------------------------------------------------------
clade_plot <- lefse$plot_diff_cladogram(
  color                = GROUP_COLORS,
  use_taxa_num         = 60,
  clade_label_level    = 2,
  branch_size          = 0.2,
  alpha                = 0.2,
  clade_label_size_add = 5,
  node_size_scale      = 1,
  node_size_offset     = 1,
  annotation_shape     = 22,
  annotation_shape_size = 5
)

ggsave(paste0(OUTPUT_CLADE, ".pdf"), clade_plot, width = 10, height = 10)
ggsave(paste0(OUTPUT_CLADE, ".png"), clade_plot, width = 10, height = 10,
       dpi = 300)
