## ============================================================================
## Sloan Neutral Community Model (NCM)
##
## Fits the Sloan et al. (2006) neutral community model to a feature table and
## classifies each feature as "above", "neutral", or "below" the 95% prediction
## envelope based on its observed occurrence frequency vs. mean relative
## abundance. Produces the canonical NCM scatter plot with the fitted curve and
## confidence band, plus a pie chart summarising the three classes.
##
## The NCM treats feature abundance as the result of stochastic dispersal and
## ecological drift; the migration coefficient m and the goodness-of-fit R^2
## quantify how well stochastic processes alone explain observed occurrence-
## abundance patterns. Features above the band are interpreted as enriched
## beyond neutral expectation, those below as suppressed below neutral
## expectation, and features inside the band as consistent with neutrality.
##
## Reference: Sloan, W.T. et al. (2006) Environ Microbiol 8(4):732-740.
## ============================================================================

library(ggplot2)
library(Hmisc)
library(minpack.lm)
library(patchwork)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
INPUT_FILE  <- "feature_table.csv"   # rows = features, cols = samples
OUTPUT_PREFIX <- "ncm_plot"
COLOR_BELOW <- "#a57eb6"               # features below the prediction envelope
COLOR_NEUT  <- "#f3bbb1"               # features inside the prediction envelope
COLOR_ABOVE <- "#f6d378"               # features above the prediction envelope
COLOR_FIT   <- "#1f78b4"               # NCM fitted line colour
COLOR_CI    <- "#a6cee3"               # 95% prediction band colour

## ---------------------------------------------------------------------------
## Load data and orient as samples-as-rows
## ---------------------------------------------------------------------------
otu <- read.csv(INPUT_FILE, row.names = 1)
spp <- t(otu)

## ---------------------------------------------------------------------------
## Compute mean library size, mean relative abundance, and occurrence frequency
## ---------------------------------------------------------------------------
N      <- mean(rowSums(spp))                # mean per-sample total abundance
p_mean <- colMeans(spp)
p_mean <- p_mean[p_mean != 0]
p      <- p_mean / N                        # mean relative abundance per feature

freq <- colMeans(spp > 0)                   # occurrence frequency per feature
freq <- freq[freq != 0]

## Align p and freq on the same set of features
shared <- intersect(names(p), names(freq))
p    <- p[shared]
freq <- freq[shared]

d <- 1 / N

## ---------------------------------------------------------------------------
## Fit the NCM using non-linear least squares
## ---------------------------------------------------------------------------
m_fit <- nlsLM(freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
               start = list(m = 0.1))
m_hat <- coef(m_fit)["m"]
freq_pred <- pbeta(d, N * m_hat * p, N * m_hat * (1 - p), lower.tail = FALSE)

## 95% Wilson confidence band on the predicted occurrence frequency
pred_ci <- binconf(freq_pred * nrow(spp), nrow(spp),
                   alpha = 0.05, method = "wilson", return.df = TRUE)

## NCM goodness of fit (1 - residual / total sum of squares)
Rsqr <- 1 - sum((freq - freq_pred)^2) / sum((freq - mean(freq))^2)

## ---------------------------------------------------------------------------
## Classify features by position relative to the prediction envelope
## ---------------------------------------------------------------------------
ncm_df <- data.frame(p, freq, freq_pred,
                     Lower = pred_ci$Lower, Upper = pred_ci$Upper)
ncm_df$class <- with(ncm_df,
                     ifelse(freq < Lower, "Below",
                     ifelse(freq > Upper, "Above", "Neutral")))

class_colors <- c(Below = COLOR_BELOW, Neutral = COLOR_NEUT, Above = COLOR_ABOVE)

## ---------------------------------------------------------------------------
## Main NCM scatter plot
## ---------------------------------------------------------------------------
main_plot <- ggplot(ncm_df, aes(x = log(p), y = freq)) +
  geom_line(aes(y = freq_pred),
            color = COLOR_FIT, linewidth = 0.8) +
  geom_line(aes(y = Lower),
            color = COLOR_CI, linewidth = 0.8, linetype = "dashed") +
  geom_line(aes(y = Upper),
            color = COLOR_CI, linewidth = 0.8, linetype = "dashed") +
  geom_point(aes(fill = class),
             shape = 21, color = "black", size = 3, stroke = 0.1) +
  scale_fill_manual(values = class_colors) +
  annotate("text", x = -5, y = 0.20,
           label = sprintf("Nm = %d", round(m_hat * N)), size = 5) +
  annotate("text", x = -5, y = 0.10,
           label = sprintf("R\u00b2 = %.3f", round(Rsqr, 3)), size = 5) +
  labs(x = "Mean Relative Abundance (log)",
       y = "Frequency of Occurrence") +
  theme(panel.background = element_blank(),
        panel.grid       = element_blank(),
        axis.line        = element_line(linewidth = 0.5, colour = "black"),
        axis.ticks       = element_line(color = "black"),
        axis.text        = element_text(color = "black", size = 12),
        legend.position  = "none",
        panel.border     = element_rect(color = "black", fill = NA,
                                        linewidth = 1))

## ---------------------------------------------------------------------------
## Pie chart of class proportions, used as an inset
## ---------------------------------------------------------------------------
pie_data <- as.data.frame(table(ncm_df$class))
colnames(pie_data) <- c("class", "n")
pie_data$class <- factor(pie_data$class, levels = c("Below", "Neutral", "Above"))
pie_data$pct  <- round(pie_data$n / sum(pie_data$n) * 100, 1)
pie_data$lab  <- sprintf("%s\n%s%%", pie_data$class, pie_data$pct)

pie_plot <- ggplot(pie_data, aes(x = "", y = n, fill = class)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = class_colors,
                    labels = pie_data$lab,
                    breaks = pie_data$class) +
  theme_void() +
  theme(legend.position = "right",
        legend.title    = element_blank(),
        legend.text     = element_text(size = 12))

## ---------------------------------------------------------------------------
## Compose final figure with pie chart inset and save
## ---------------------------------------------------------------------------
final <- main_plot +
  inset_element(pie_plot,
                left = 0.55, bottom = 0.001,
                right = 0.98, top = 0.98)

ggsave(paste0(OUTPUT_PREFIX, ".pdf"), final, width = 10, height = 7)
ggsave(paste0(OUTPUT_PREFIX, ".png"), final, width = 10, height = 7, dpi = 300)

write.csv(ncm_df, paste0(OUTPUT_PREFIX, "_classification.csv"),
          row.names = TRUE)
