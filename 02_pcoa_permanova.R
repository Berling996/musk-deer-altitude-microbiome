## ============================================================================
## Beta-diversity ordination and PERMANOVA
## - Computes Bray-Curtis dissimilarity from a feature table
## - Performs PERMDISP2 (homogeneity of multivariate dispersions) and
##   PERMANOVA (adonis2) to test group differences
## - Builds a four-panel figure: main PCoA scatter with 95% ellipses,
##   marginal box plots for PCoA1/PCoA2, and a corner panel with the
##   PERMANOVA statistics
## ============================================================================

library(ggplot2)
library(vegan)
library(patchwork)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
OTU_FILE     <- "feature_table.csv"   # rows = features, columns = samples
GROUP_FILE   <- "metadata.csv"         # must contain columns "ID" and "Group"
GROUP_COLUMN <- "Group"                # name of the grouping column in metadata
GROUP_LEVELS <- c("Group_1", "Group_2")
GROUP_COLORS <- c(Group_1 = "#F2BB6B",
                  Group_2 = "#C2ABC8")
GROUP_LABELS <- c(Group_1 = "G1",      # short labels used on marginal boxplots
                  Group_2 = "G2")
DIST_METHOD  <- "bray"                 # any vegdist-supported method
PERMUTATIONS <- 999
OUTPUT_PREFIX <- "PCoA_ordination"

## ---------------------------------------------------------------------------
## Load and align data
## ---------------------------------------------------------------------------
otu <- read.csv(OTU_FILE, row.names = 1, check.names = FALSE)
otu <- t(otu)                              # samples-as-rows orientation

meta <- read.csv(GROUP_FILE, check.names = FALSE)
stopifnot("ID" %in% colnames(meta), GROUP_COLUMN %in% colnames(meta))
meta <- meta[match(rownames(otu), meta$ID), ]
if (any(is.na(meta$ID))) {
  stop("Some samples in OTU table are not in metadata.")
}

## ---------------------------------------------------------------------------
## Distance, ordination, and statistical tests
## ---------------------------------------------------------------------------
distance <- vegdist(otu, method = DIST_METHOD)
pcoa     <- cmdscale(distance, k = nrow(otu) - 1, eig = TRUE)

eig_pct  <- round(pcoa$eig / sum(pcoa$eig) * 100, 1)
plot_df  <- data.frame(PCoA1 = pcoa$points[, 1],
                       PCoA2 = pcoa$points[, 2],
                       ID    = rownames(pcoa$points))
plot_df  <- merge(plot_df, meta, by = "ID", sort = FALSE)
plot_df[[GROUP_COLUMN]] <- factor(plot_df[[GROUP_COLUMN]], levels = GROUP_LEVELS)

group_vec <- plot_df[[GROUP_COLUMN]][match(rownames(otu), plot_df$ID)]

permdisp <- permutest(betadisper(distance, group_vec),
                      permutations = PERMUTATIONS)
adonis_formula <- as.formula(paste("distance ~", GROUP_COLUMN))
adonis_res     <- adonis2(adonis_formula, data = plot_df,
                          permutations = PERMUTATIONS)

r2_value <- round(adonis_res$R2[1], 3)
p_value  <- adonis_res$`Pr(>F)`[1]

## ---------------------------------------------------------------------------
## Plot components
## ---------------------------------------------------------------------------
main_plot <- ggplot(plot_df, aes(x = PCoA1, y = PCoA2,
                                 fill = .data[[GROUP_COLUMN]])) +
  geom_point(size = 3, shape = 21, color = "black", stroke = 0.5) +
  stat_ellipse(aes(color = .data[[GROUP_COLUMN]]), level = 0.95) +
  scale_fill_manual(values = GROUP_COLORS) +
  scale_color_manual(values = GROUP_COLORS) +
  guides(color = "none",
         fill  = guide_legend(keywidth = 0.8, keyheight = 0.8)) +
  geom_hline(yintercept = 0, linetype = "dotted",
             color = "grey60", linewidth = 0.8) +
  geom_vline(xintercept = 0, linetype = "dotted",
             color = "grey60", linewidth = 0.8) +
  labs(x = sprintf("PCoA 1 (%.1f%%)", eig_pct[1]),
       y = sprintf("PCoA 2 (%.1f%%)", eig_pct[2])) +
  theme_bw() +
  theme(legend.position = c(0.2, 0.85),
        legend.title    = element_blank(),
        legend.background = element_rect(color = "black", fill = "white",
                                         linewidth = 0.3),
        panel.grid      = element_blank())

## Helper that builds a marginal boxplot for a single PCoA axis
make_marginal_box <- function(axis, flip = FALSE) {
  g <- ggplot(plot_df,
              aes(x = .data[[GROUP_COLUMN]], y = .data[[axis]],
                  fill = .data[[GROUP_COLUMN]],
                  color = .data[[GROUP_COLUMN]])) +
    geom_boxplot(alpha = 0.5, linewidth = 0.5) +
    stat_boxplot(geom = "errorbar", width = 0.4, linewidth = 0.5) +
    geom_jitter(width = 0.2, size = 0.8, alpha = 0.6) +
    scale_fill_manual(values = GROUP_COLORS) +
    scale_color_manual(values = GROUP_COLORS) +
    scale_x_discrete(labels = GROUP_LABELS) +
    theme_bw() +
    theme(axis.title  = element_blank(),
          axis.line   = element_line(color = "black"),
          panel.grid  = element_blank(),
          legend.position = "none")
  if (flip) g <- g + coord_flip()
  g
}

box_pcoa1 <- make_marginal_box("PCoA1", flip = TRUE)
box_pcoa2 <- make_marginal_box("PCoA2", flip = FALSE) +
  theme(axis.text.y = element_blank())

stat_panel <- ggplot() +
  annotate("text",
           x = 0, y = 0,
           label = paste0("PERMANOVA",
                          "\nR\u00b2 = ", r2_value,
                          "\np = ",
                          ifelse(p_value < 0.001, "< 0.001",
                                 sprintf("%.3f", p_value))),
           size = 3.5) +
  theme_void()

final_plot <- box_pcoa1 + stat_panel + main_plot + box_pcoa2 +
  plot_layout(heights = c(1.2, 4), widths = c(4, 1.2),
              ncol = 2, nrow = 2)

ggsave(paste0(OUTPUT_PREFIX, ".pdf"), final_plot, width = 10, height = 8)
ggsave(paste0(OUTPUT_PREFIX, ".png"), final_plot, width = 10, height = 8,
       dpi = 300)
