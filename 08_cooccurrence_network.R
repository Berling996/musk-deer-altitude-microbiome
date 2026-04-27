## ============================================================================
## Microbial co-occurrence network construction and robustness analysis
##
## This script builds correlation-based co-occurrence networks from a feature
## table, computes their topological properties (modularity, clustering
## coefficient, degree distribution, etc.), and tests how robust each network
## is to two complementary node-removal strategies:
##
##   - Random failure: nodes are removed in random order, simulating stochastic
##     loss of taxa. The largest connected component (LCC) is tracked across
##     removal proportions and averaged over many replicates.
##
##   - Targeted attack: nodes are removed in decreasing order of degree
##     centrality, simulating the loss of the most-connected hub taxa first.
##     Networks that resist random failure but collapse under targeted attack
##     have a "scale-free-like" structure dominated by a few hubs.
##
## The script is written as a single reusable function `build_network_pipeline`
## so it can be applied to any number of groups (here, e.g., one network per
## altitude class) with identical parameters; this is essential for fair
## comparison of topological metrics across groups.
##
## References:
##   - Albert, R., Jeong, H., Barabasi, A.-L. (2000) Nature 406:378-382.
##     [original definition of error vs. attack tolerance]
##   - Faust, K., Raes, J. (2012) Nat Rev Microbiol 10:538-550.
##     [microbial network methodology review]
## ============================================================================

library(microeco)
library(igraph)
library(ggplot2)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
INPUT_FILES <- c(Group_1 = "feature_table_group1.csv",
                 Group_2 = "feature_table_group2.csv")
COR_METHOD     <- "spearman"   # spearman is robust to non-normal abundances
COR_THRESHOLD  <- 0.6          # |rho| threshold; 0.6 is standard
P_THRESHOLD    <- 0.05         # adjusted p-value threshold
PREVALENCE_CUTOFF <- 0.1       # keep features present in >= 10% of samples
ATTACK_STEP    <- 0.05         # fraction of nodes removed at each step
RANDOM_REPS    <- 100          # replicates for random-failure simulation
OUTPUT_DIR     <- "network_results"

dir.create(OUTPUT_DIR, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Single-group pipeline: build network, compute properties, test robustness
## ---------------------------------------------------------------------------
build_network_pipeline <- function(otu_path, group_label,
                                    output_dir = OUTPUT_DIR) {
  cat("\n>> Processing group:", group_label, "\n")

  ## Load feature table and filter low-prevalence features. Filtering before
  ## network construction is important because including very rare features
  ## introduces noisy correlations that survive multiple testing correction
  ## by chance and inflate apparent network density.
  otu <- read.csv(otu_path, row.names = 1, check.names = FALSE)
  dataset <- microtable$new(otu_table = otu)
  dataset$tidy_dataset()
  dataset$filter_taxa(rel_abund = 0, freq = PREVALENCE_CUTOFF)

  ## Build the correlation network with FDR-corrected p-values. The microeco
  ## trans_network class internally applies Benjamini-Hochberg FDR across all
  ## pairwise correlations and keeps edges where |rho| >= threshold AND
  ## adjusted p < threshold.
  net <- trans_network$new(dataset = dataset,
                           cor_method = COR_METHOD,
                           filter_thres = 0)
  net$cal_network(COR_p_thres = P_THRESHOLD,
                  COR_cut     = COR_THRESHOLD)

  ## Compute community structure (modules) and global topology. Modularity
  ## is calculated by the fast-greedy algorithm; values above ~0.4 indicate
  ## clear modular structure.
  net$cal_module(method = "cluster_fast_greedy")
  net$cal_network_attr()

  ## Save the edge list and node attributes for downstream visualisation in
  ## external tools like Gephi or Cytoscape, and the topology table for
  ## reporting in the manuscript.
  net$save_network(filepath = file.path(output_dir,
                                        paste0(group_label, "_network.gml")))
  write.csv(net$res_network_attr,
            file.path(output_dir,
                      paste0(group_label, "_network_topology.csv")),
            row.names = TRUE)

  ## Extract the underlying igraph object for robustness analysis.
  ## Use the largest connected component as the analytical unit because
  ## fragmented small components dominate naive LCC tracking and obscure
  ## the underlying robustness signal.
  g <- net$res_network
  components_g <- igraph::components(g)
  giant <- which.max(components_g$csize)
  g_lcc <- igraph::induced_subgraph(g,
                                    which(components_g$membership == giant))

  ## Random-failure simulation: shuffle node-removal order RANDOM_REPS times,
  ## track the size of the largest remaining component at each removal
  ## fraction, and report the mean across replicates as a single trajectory.
  removal_seq <- seq(0, 1, by = ATTACK_STEP)
  random_results <- data.frame(Removal = removal_seq,
                               Mean_LCC_Fraction = NA_real_,
                               SD_LCC_Fraction   = NA_real_)
  for (i in seq_along(removal_seq)) {
    frac <- removal_seq[i]
    n_remove <- floor(igraph::vcount(g_lcc) * frac)
    if (n_remove >= igraph::vcount(g_lcc)) {
      random_results[i, c("Mean_LCC_Fraction", "SD_LCC_Fraction")] <- 0
      next
    }
    rep_results <- numeric(RANDOM_REPS)
    for (r in seq_len(RANDOM_REPS)) {
      to_remove <- sample(igraph::V(g_lcc), n_remove)
      g_after   <- igraph::delete_vertices(g_lcc, to_remove)
      remaining <- igraph::components(g_after)$csize
      rep_results[r] <- if (length(remaining) > 0) {
        max(remaining) / igraph::vcount(g_lcc)
      } else 0
    }
    random_results$Mean_LCC_Fraction[i] <- mean(rep_results)
    random_results$SD_LCC_Fraction[i]   <- sd(rep_results)
  }
  write.csv(random_results,
            file.path(output_dir,
                      paste0(group_label, "_robustness_random.csv")),
            row.names = FALSE)

  ## Targeted-attack simulation: remove nodes in decreasing-degree order;
  ## this is deterministic so no replicates are needed. Networks that drop
  ## faster under attack than under random failure have hub-dominated
  ## topology, which is the signature of scale-free-like structure.
  degrees    <- igraph::degree(g_lcc)
  deg_order  <- order(degrees, decreasing = TRUE)
  targeted_results <- data.frame(Removal = removal_seq,
                                 LCC_Fraction = NA_real_)
  for (i in seq_along(removal_seq)) {
    frac <- removal_seq[i]
    n_remove <- floor(igraph::vcount(g_lcc) * frac)
    if (n_remove >= igraph::vcount(g_lcc)) {
      targeted_results$LCC_Fraction[i] <- 0
      next
    }
    if (n_remove == 0) {
      targeted_results$LCC_Fraction[i] <- 1
      next
    }
    to_remove <- igraph::V(g_lcc)[deg_order[seq_len(n_remove)]]
    g_after   <- igraph::delete_vertices(g_lcc, to_remove)
    remaining <- igraph::components(g_after)$csize
    targeted_results$LCC_Fraction[i] <- if (length(remaining) > 0) {
      max(remaining) / igraph::vcount(g_lcc)
    } else 0
  }
  write.csv(targeted_results,
            file.path(output_dir,
                      paste0(group_label, "_robustness_targeted.csv")),
            row.names = FALSE)

  ## Return everything the caller might need for plotting or comparisons
  list(group     = group_label,
       network   = net,
       igraph    = g_lcc,
       random    = random_results,
       targeted  = targeted_results)
}

## ---------------------------------------------------------------------------
## Run the pipeline for every configured group
## ---------------------------------------------------------------------------
results <- mapply(build_network_pipeline,
                  otu_path    = INPUT_FILES,
                  group_label = names(INPUT_FILES),
                  SIMPLIFY    = FALSE)

## ---------------------------------------------------------------------------
## Combined robustness comparison plot
## ---------------------------------------------------------------------------
## Pull every group's random-failure and targeted-attack curves into a single
## tidy data frame, then plot all of them on one panel for direct visual
## comparison. Random-failure curves are plotted with error ribbons (mean +/-
## SD across replicates); targeted-attack curves are deterministic so no
## ribbon is shown.
random_combined   <- do.call(rbind, lapply(results, function(r)
  cbind(r$random, Group = r$group, Strategy = "Random failure")))
targeted_combined <- do.call(rbind, lapply(results, function(r) {
  df <- r$targeted
  df$Mean_LCC_Fraction <- df$LCC_Fraction
  df$SD_LCC_Fraction   <- 0
  df$LCC_Fraction      <- NULL
  cbind(df, Group = r$group, Strategy = "Targeted attack")
}))
combined <- rbind(random_combined, targeted_combined)

p <- ggplot(combined, aes(x = Removal, y = Mean_LCC_Fraction,
                          color = Group, linetype = Strategy)) +
  geom_ribbon(aes(ymin = Mean_LCC_Fraction - SD_LCC_Fraction,
                  ymax = Mean_LCC_Fraction + SD_LCC_Fraction,
                  fill = Group),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c(Group_1 = "#F2BB6B",
                                Group_2 = "#C2ABC8")) +
  scale_fill_manual(values  = c(Group_1 = "#F2BB6B",
                                Group_2 = "#C2ABC8")) +
  labs(x = "Fraction of nodes removed",
       y = "Largest connected component (relative size)") +
  theme_bw(base_size = 12) +
  theme(panel.grid    = element_blank(),
        legend.position = "right")

ggsave(file.path(OUTPUT_DIR, "robustness_combined.pdf"),
       p, width = 8, height = 6)
ggsave(file.path(OUTPUT_DIR, "robustness_combined.png"),
       p, width = 8, height = 6, dpi = 300)
