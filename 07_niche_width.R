## ============================================================================
## Niche width and niche overlap analysis
##
## This script quantifies two complementary aspects of community ecology:
##
##   - Sample-level niche width: how broadly each sample uses the available
##     genus pool. Computed with both the Levins index (which weighs taxa by
##     resource use evenness) and the Shannon index (which combines richness
##     and evenness). High values indicate generalist samples that use many
##     genera relatively evenly; low values indicate specialist samples
##     dominated by a few genera.
##
##   - Pairwise genus niche overlap: how similarly any two genera are
##     distributed across samples. Computed within each group separately
##     (because comparing overlap across groups requires keeping the sample
##     pool consistent). High overlap means two genera tend to co-occur in
##     the same samples; low overlap means they partition the sample space.
##
## Group differences in both metrics are tested with Wilcoxon rank-sum tests
## (the appropriate non-parametric test for two independent groups).
##
## Reference: Levins, R. (1968) Evolution in Changing Environments.
##            Princeton University Press.
## ============================================================================

library(spaa)
library(dplyr)
library(ggplot2)
library(reshape2)
library(openxlsx)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
INPUT_FILE   <- "feature_table.xlsx"   # rows = genera, cols = samples
GROUP_FILE   <- "metadata.csv"          # at minimum columns "Sample","Group"
GROUP_LEVELS <- c("Group_1", "Group_2")
GROUP_COLORS <- c(Group_1 = "#F2BB6B",
                  Group_2 = "#C2ABC8")
OUTPUT_PREFIX <- "niche_analysis"

## ---------------------------------------------------------------------------
## Load data
## ---------------------------------------------------------------------------
genus_data   <- read.xlsx(INPUT_FILE, rowNames = TRUE, check.names = FALSE)
genus_matrix <- as.matrix(genus_data)

group_data <- read.csv(GROUP_FILE, stringsAsFactors = FALSE)
group_data <- group_data[, 1:2]
colnames(group_data) <- c("Sample", "Group")
group_data <- group_data[group_data$Group %in% GROUP_LEVELS, ]

## ---------------------------------------------------------------------------
## Sample-level niche width (Levins and Shannon)
## ---------------------------------------------------------------------------
## spaa::niche.width expects features as columns; for sample-level niche width
## we therefore pass the matrix as-is (samples are columns), and the function
## returns one niche-width value per sample.
niche_levins  <- niche.width(genus_matrix, method = "levins")
niche_shannon <- niche.width(genus_matrix, method = "shannon")

niche_df <- data.frame(
  Sample          = names(niche_levins),
  Niche_Levins    = as.numeric(niche_levins),
  Niche_Shannon   = as.numeric(niche_shannon),
  Total_Abundance = colSums(genus_matrix),
  stringsAsFactors = FALSE
)
niche_df <- niche_df[is.finite(niche_df$Niche_Levins), ]
niche_df <- merge(niche_df, group_data, by = "Sample")
niche_df$Group <- factor(niche_df$Group, levels = GROUP_LEVELS)

## Group-level descriptive statistics for both indices
group_stats <- niche_df %>%
  group_by(Group) %>%
  summarise(n            = n(),
            Mean_Levins  = mean(Niche_Levins),
            SD_Levins    = sd(Niche_Levins),
            Mean_Shannon = mean(Niche_Shannon),
            SD_Shannon   = sd(Niche_Shannon),
            .groups = "drop")

## Two-group Wilcoxon rank-sum tests (non-parametric, no normality assumption)
wilcox_levins  <- wilcox.test(Niche_Levins  ~ Group, data = niche_df)
wilcox_shannon <- wilcox.test(Niche_Shannon ~ Group, data = niche_df)

write.csv(niche_df, sprintf("%s_sample_niche_width.csv", OUTPUT_PREFIX),
          row.names = FALSE)

## ---------------------------------------------------------------------------
## Helper that builds a publication-style niche-width box plot
## ---------------------------------------------------------------------------
## Box-plus-violin layouts are visually busy for niche-width comparisons
## because the distributions are usually unimodal and tightly bounded; we
## therefore use a simple box plot with overlaid raw points.
build_box_plot <- function(df, y_var, p_value, y_label, plot_title) {
  ggplot(df, aes(x = Group, y = .data[[y_var]], fill = Group)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, color = "black") +
    geom_jitter(aes(fill = Group),
                position = position_jitter(width = 0.2),
                color = "black", size = 2.5, shape = 21) +
    scale_fill_manual(values = GROUP_COLORS) +
    labs(title    = plot_title,
         subtitle = sprintf("Wilcoxon p = %s", signif(p_value, 3)),
         y = y_label, x = NULL) +
    theme_classic(base_size = 12) +
    theme(plot.title         = element_text(face = "bold", hjust = 0.5),
          plot.subtitle      = element_text(hjust = 0.5, color = "gray30"),
          axis.title         = element_text(face = "bold", size = 13),
          axis.text.x        = element_text(face = "bold"),
          legend.position    = "none",
          panel.grid.major.y = element_line(color = "gray90",
                                            linewidth = 0.3))
}

p_levins <- build_box_plot(niche_df, "Niche_Levins",
                           wilcox_levins$p.value,
                           "Levins niche width index",
                           "Sample niche width (Levins)")
ggsave(sprintf("%s_levins.pdf",  OUTPUT_PREFIX),
       p_levins, width = 7, height = 6)
ggsave(sprintf("%s_levins.png",  OUTPUT_PREFIX),
       p_levins, width = 7, height = 6, dpi = 300)

p_shannon <- build_box_plot(niche_df, "Niche_Shannon",
                            wilcox_shannon$p.value,
                            "Shannon niche width index",
                            "Sample niche width (Shannon)")
ggsave(sprintf("%s_shannon.pdf", OUTPUT_PREFIX),
       p_shannon, width = 7, height = 6)
ggsave(sprintf("%s_shannon.png", OUTPUT_PREFIX),
       p_shannon, width = 7, height = 6, dpi = 300)

## ---------------------------------------------------------------------------
## Pairwise genus niche overlap (within each group separately)
## ---------------------------------------------------------------------------
## For each group, restrict the genus matrix to that group's samples, then
## compute the Levins niche-overlap index for every pair of genera. The
## resulting matrix is symmetric, so we keep only the lower triangle to avoid
## double-counting each pair, and reshape it to long format for plotting.
overlap_long_list <- list()
for (group_name in GROUP_LEVELS) {
  group_samples <- group_data$Sample[group_data$Group == group_name]
  group_matrix  <- genus_matrix[, colnames(genus_matrix) %in% group_samples,
                                drop = FALSE]
  if (ncol(group_matrix) < 2) next

  ## niche.overlap requires features as columns; transpose so genera are
  ## columns and samples are rows.
  overlap_mat <- as.matrix(niche.overlap(t(group_matrix), method = "levins"))
  overlap_mat[upper.tri(overlap_mat, diag = TRUE)] <- NA
  long <- melt(overlap_mat, na.rm = TRUE)
  colnames(long) <- c("Genus1", "Genus2", "Niche_Overlap")
  long$Group <- group_name
  overlap_long_list[[group_name]] <- long
}
all_overlap_df <- do.call(rbind, overlap_long_list)

write.csv(all_overlap_df,
          sprintf("%s_genus_overlap.csv", OUTPUT_PREFIX),
          row.names = FALSE)

## Outlier removal on the overlap distribution makes the plotted comparison
## interpretable: pairwise overlap distributions usually have a long right
## tail driven by very-high-prevalence genus pairs, which would otherwise
## compress the box.
remove_iqr_outliers <- function(df, col) {
  q <- quantile(df[[col]], probs = c(0.25, 0.75), na.rm = TRUE)
  iqr_val <- q[2] - q[1]
  df[df[[col]] >= q[1] - 1.5 * iqr_val &
     df[[col]] <= q[2] + 1.5 * iqr_val, ]
}
overlap_clean <- remove_iqr_outliers(all_overlap_df, "Niche_Overlap")
overlap_clean$Group <- factor(overlap_clean$Group, levels = GROUP_LEVELS)

wilcox_overlap <- wilcox.test(Niche_Overlap ~ Group, data = overlap_clean)

p_overlap <- ggplot(overlap_clean,
                    aes(x = Group, y = Niche_Overlap, fill = Group)) +
  geom_violin(alpha = 0.7, color = "black", trim = TRUE) +
  geom_boxplot(width = 0.2, alpha = 0.9, color = "black",
               outlier.shape = NA) +
  stat_summary(fun = mean, geom = "point",
               shape = 23, size = 4, fill = "white", color = "black") +
  scale_fill_manual(values = GROUP_COLORS) +
  labs(title    = "Genus niche overlap distribution",
       subtitle = sprintf("Wilcoxon p = %s (outliers removed)",
                          format(wilcox_overlap$p.value,
                                 scientific = TRUE, digits = 3)),
       y = "Niche overlap index", x = NULL) +
  theme_classic(base_size = 12) +
  theme(plot.title         = element_text(face = "bold", hjust = 0.5),
        plot.subtitle      = element_text(hjust = 0.5, color = "gray30"),
        axis.title         = element_text(face = "bold", size = 13),
        axis.text.x        = element_text(face = "bold"),
        legend.position    = "none",
        panel.grid.major.y = element_line(color = "gray90",
                                          linewidth = 0.3))

ggsave(sprintf("%s_overlap_violin.pdf", OUTPUT_PREFIX),
       p_overlap, width = 7, height = 6)
ggsave(sprintf("%s_overlap_violin.png", OUTPUT_PREFIX),
       p_overlap, width = 7, height = 6, dpi = 300)
