## ============================================================================
## Alpha diversity comparison between two groups
## - Reads a wide-format diversity-index file (one column per group)
## - Performs IQR-based outlier removal (optional)
## - Tests group differences with Kruskal-Wallis + pairwise Wilcoxon (FDR-adjusted)
## - Generates compact-letter-display significance markers
## - Produces a publication-quality bar plot with mean +/- SE, jittered raw points,
##   a LOESS trend line, and significance letters
## ============================================================================

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(multcompView)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
INPUT_FILE       <- "alpha_diversity.xlsx"   # path to input file
SHEET_NAME       <- "Sheet1"                  # sheet to read
INDEX_COLUMN     <- "Shannon"                 # name of the index column to exclude from pivot
INDEX_LABEL      <- "Shannon Diversity Index" # y-axis label
GROUP_LEVELS     <- c("Group_1", "Group_2")   # ordered group labels
GROUP_COLORS     <- c(Group_1 = "#F2BB6B",
                      Group_2 = "#C2ABC8")
REMOVE_OUTLIERS  <- TRUE                       # IQR-based outlier removal
OUTPUT_PREFIX    <- "alpha_diversity_comparison"

## ---------------------------------------------------------------------------
## Load and reshape data
## ---------------------------------------------------------------------------
data <- read_excel(INPUT_FILE, sheet = SHEET_NAME)

data_long <- data %>%
  pivot_longer(cols = -all_of(INDEX_COLUMN),
               names_to  = "Group",
               values_to = "Value") %>%
  mutate(Group = factor(Group, levels = GROUP_LEVELS))

## ---------------------------------------------------------------------------
## Outlier detection (IQR rule, 1.5 x IQR fence)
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

## ---------------------------------------------------------------------------
## Statistical testing
## ---------------------------------------------------------------------------
kruskal_result <- kruskal.test(Value ~ Group, data = data_clean)
wilcox_results <- pairwise.wilcox.test(data_clean$Value, data_clean$Group,
                                       p.adjust.method = "fdr")

## Build pairwise p-value vector for compact letter display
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

## Position significance letters above the highest mean+SE bar
y_top <- max(c(mean_df$mean_val + mean_df$se,
               max(data_clean$Value, na.rm = TRUE)), na.rm = TRUE) * 1.08
letters_df$label_y <- y_top

## ---------------------------------------------------------------------------
## Plot
## ---------------------------------------------------------------------------
p <- ggplot() +
  geom_col(data = mean_df,
           aes(x = Group, y = mean_val, fill = Group),
           color = "black", width = 0.7, alpha = 0.85) +
  geom_errorbar(data = mean_df,
                aes(x = Group, ymin = mean_val - se, ymax = mean_val + se),
                width = 0.25, linewidth = 0.6) +
  geom_jitter(data = data_clean,
              aes(x = Group, y = Value, fill = Group),
              position = position_jitter(width = 0.15),
              color = "black", size = 2, shape = 21) +
  geom_smooth(data = data_clean,
              aes(x = as.numeric(Group), y = Value),
              method = "loess", span = 0.75, se = TRUE,
              color = "#2E86AB", fill = "grey",
              alpha = 0.2, linewidth = 1.2) +
  geom_text(data = letters_df,
            aes(x = Group, y = label_y, label = Letter),
            size = 6, fontface = "bold", color = "black") +
  scale_fill_manual(values = GROUP_COLORS) +
  labs(y = INDEX_LABEL, x = NULL,
       subtitle = sprintf("Kruskal-Wallis p = %s",
                          format.pval(kruskal_result$p.value, digits = 3))) +
  scale_y_continuous(limits = c(0, y_top * 1.1), expand = c(0, 0)) +
  theme_classic(base_size = 12) +
  theme(axis.text.x        = element_text(face = "bold", size = 11),
        axis.text.y        = element_text(size = 11),
        axis.title         = element_text(face = "bold", size = 13),
        plot.subtitle      = element_text(hjust = 0.5, color = "gray30"),
        legend.position    = "none",
        panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3))

ggsave(paste0(OUTPUT_PREFIX, ".pdf"), p, width = 8, height = 6)
ggsave(paste0(OUTPUT_PREFIX, ".png"), p, width = 8, height = 6, dpi = 300)
