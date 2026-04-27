## ============================================================================
## Stochasticity ratio comparison between two groups (NST / MST / ST)
##
## This script visualises a stochasticity-ratio metric — the Normalized
## Stochasticity Ratio (NST), Modified Stochasticity Ratio (MST), or any
## comparable index — across two sample groups. Values are read from a
## wide-format spreadsheet where each non-key column represents one group.
##
## The stochasticity-ratio framework partitions community assembly into
## stochastic vs. deterministic components, with values closer to 0 indicating
## strong deterministic selection and values closer to 1 indicating
## predominantly stochastic processes; a 0.5 reference line is conventionally
## used as the boundary between the two regimes.
##
## The script auto-detects whether the data contain negative values and
## switches between geom_col (non-negative range) and geom_rect (mixed-sign
## range) so the plotting layer always renders correctly.
## ============================================================================

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(multcompView)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
INPUT_FILE       <- "stochasticity_ratio.xlsx"
SHEET_NAME       <- "Sheet1"
KEY_COLUMN       <- "NST.ij.ruzicka"          # the row-key column to exclude
INDEX_NAME       <- "NST"                      # short label used in titles
INDEX_FULL_NAME  <- "NST (Normalized Stochasticity Ratio)"
GROUP_LEVELS     <- c("Group_1", "Group_2")
GROUP_COLORS     <- c(Group_1 = "#F2BB6B",
                      Group_2 = "#C2ABC8")
THRESHOLD        <- 0.5                        # set NULL for no reference line
REMOVE_OUTLIERS  <- TRUE
OUTPUT_PREFIX    <- "stochasticity_ratio_comparison"

## ---------------------------------------------------------------------------
## Load and reshape data
## ---------------------------------------------------------------------------
data <- read_excel(INPUT_FILE, sheet = SHEET_NAME)

data_long <- data %>%
  pivot_longer(cols = -all_of(KEY_COLUMN),
               names_to  = "Group",
               values_to = "Value") %>%
  mutate(Group = factor(Group, levels = GROUP_LEVELS))

## ---------------------------------------------------------------------------
## IQR-based outlier removal
## ---------------------------------------------------------------------------
detect_outliers <- function(x, coef = 1.5) {
  q <- quantile(x, probs = c(0.25, 0.75), na.rm = TRUE)
  iqr_val <- q[2] - q[1]
  x < (q[1] - coef * iqr_val) | x > (q[2] + coef * iqr_val)
}

data_long <- data_long %>%
  group_by(Group) %>%
  mutate(is_outlier = detect_outliers(Value)) %>%
  ungroup()

data_clean <- if (REMOVE_OUTLIERS) {
  data_long %>% filter(!is_outlier)
} else {
  data_long
}

## ---------------------------------------------------------------------------
## Group-level summary statistics
## ---------------------------------------------------------------------------
mean_df <- data_clean %>%
  group_by(Group) %>%
  summarise(mean_val = mean(Value, na.rm = TRUE),
            se       = sd(Value,   na.rm = TRUE) /
                        sqrt(sum(!is.na(Value))),
            .groups  = "drop")

global_max <- max(data_clean$Value, na.rm = TRUE)
global_min <- min(data_clean$Value, na.rm = TRUE)
has_negative <- global_min < 0   # determines plotting strategy below

## ---------------------------------------------------------------------------
## Statistical testing: Kruskal-Wallis + pairwise Wilcoxon (FDR-adjusted)
## ---------------------------------------------------------------------------
kruskal_result <- kruskal.test(Value ~ Group, data = data_clean)
wilcox_results <- pairwise.wilcox.test(data_clean$Value, data_clean$Group,
                                       p.adjust.method = "fdr")

pval_matrix <- wilcox_results$p.value
pval_vector <- c()
for (i in seq_len(nrow(pval_matrix))) {
  for (j in seq_len(ncol(pval_matrix))) {
    if (!is.na(pval_matrix[i, j])) {
      pair_name <- paste(sort(c(rownames(pval_matrix)[i],
                                colnames(pval_matrix)[j])),
                         collapse = "-")
      pval_vector[pair_name] <- pval_matrix[i, j]
    }
  }
}
letters_result <- multcompLetters(pval_vector, threshold = 0.05)

letters_df <- data.frame(
  Group  = factor(names(letters_result$Letters), levels = GROUP_LEVELS),
  Letter = as.character(letters_result$Letters)
)

label_y_position <- max(c(mean_df$mean_val + mean_df$se, global_max),
                        na.rm = TRUE) * 1.08
letters_df$label_y <- label_y_position

## ---------------------------------------------------------------------------
## Plot construction (auto-switches geom_col / geom_rect based on data range)
## ---------------------------------------------------------------------------
build_base_plot <- function() {
  ggplot() +
    geom_errorbar(data = mean_df,
                  aes(x = Group, ymin = mean_val - se,
                      ymax = mean_val + se),
                  width = 0.25, linewidth = 0.6) +
    geom_jitter(data = data_clean,
                aes(x = Group, y = Value, fill = Group),
                position = position_jitter(width = 0.15),
                color = "black", size = 2, shape = 21) +
    geom_smooth(data = data_clean,
                aes(x = as.numeric(Group), y = Value),
                method = "loess", span = 0.75, se = TRUE,
                color = "#2E86AB", fill = "grey",
                linewidth = 1.2, alpha = 0.2) +
    geom_text(data = letters_df,
              aes(x = Group, y = label_y, label = Letter),
              size = 6, fontface = "bold", color = "black") +
    scale_fill_manual(values = GROUP_COLORS) +
    scale_color_manual(values = GROUP_COLORS) +
    labs(y = INDEX_FULL_NAME, x = NULL,
         title    = paste0(INDEX_NAME, " comparison"),
         subtitle = sprintf("Kruskal-Wallis p = %s",
                            signif(kruskal_result$p.value, 3))) +
    theme_classic(base_size = 12) +
    theme(axis.text.x        = element_text(face = "bold", size = 11),
          axis.text.y        = element_text(size = 11),
          axis.title         = element_text(face = "bold", size = 13),
          plot.title         = element_text(face = "bold", hjust = 0.5),
          plot.subtitle      = element_text(hjust = 0.5, color = "gray30"),
          legend.position    = "none",
          panel.grid.major.y = element_line(color = "gray90",
                                            linewidth = 0.3))
}

if (has_negative) {
  ## When data span negative values, draw bars as rectangles anchored to a
  ## y-axis floor below the lowest observed value. This avoids the ggplot
  ## quirk where geom_col always anchors at zero and would clip negative bars.
  y_lower <- min(floor(global_min * 10) / 10, -0.5)
  mean_df_rect <- mean_df %>%
    mutate(x_num = as.numeric(Group),
           xmin  = x_num - 0.35, xmax = x_num + 0.35,
           ymin  = y_lower,      ymax = mean_val)

  p <- build_base_plot() +
    geom_rect(data = mean_df_rect,
              aes(xmin = xmin, xmax = xmax,
                  ymin = ymin, ymax = ymax, fill = Group),
              color = "black", alpha = 0.85) +
    scale_y_continuous(
      breaks = seq(floor(y_lower), ceiling(global_max) + 0.5, by = 0.5),
      limits = c(y_lower, label_y_position * 1.1),
      expand = c(0, 0))
} else {
  p <- build_base_plot() +
    geom_col(data = mean_df,
             aes(x = Group, y = mean_val, fill = Group),
             color = "black", width = 0.7, alpha = 0.85) +
    scale_y_continuous(limits = c(0, label_y_position * 1.1),
                       expand = c(0, 0))
}

## Optional reference line at the deterministic/stochastic boundary
if (!is.null(THRESHOLD)) {
  p <- p +
    geom_hline(yintercept = THRESHOLD, linetype = "dashed",
               color = "red", linewidth = 0.8) +
    annotate("text", x = 0.55, y = THRESHOLD + 0.05,
             label = sprintf("%s = %s", INDEX_NAME, THRESHOLD),
             hjust = 0, color = "black", size = 4.5, fontface = "italic")
}

ggsave(paste0(OUTPUT_PREFIX, ".pdf"), p, width = 8, height = 6)
ggsave(paste0(OUTPUT_PREFIX, ".png"), p, width = 8, height = 6, dpi = 300)
