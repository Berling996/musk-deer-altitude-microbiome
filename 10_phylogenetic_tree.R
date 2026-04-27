## ============================================================================
## Maximum-likelihood phylogeny pipeline (publication-grade)
##
## End-to-end ML phylogenetic reconstruction from a FASTA file:
##
##   1. Multiple sequence alignment with MAFFT (preferred for publication)
##      with an automatic fallback to DECIPHER::AlignSeqs when MAFFT is not
##      installed locally. MAFFT --auto picks an appropriate strategy from
##      L-INS-i / FFT-NS-2 etc. based on dataset size.
##
##   2. Alignment trimming with trimAl -automated1 (preferred), with a
##      gap-proportion fallback when trimAl is not on PATH. The fallback
##      auto-relaxes its gap threshold to avoid pathological over-trimming.
##
##   3. Substitution-model selection across {JC, F81, K80, HKY, SYM, GTR}
##      with G (gamma) and I (invariable sites) variants, ranked by AICc.
##      The best model is extracted directly via phangorn::as.pml() to keep
##      its parameter settings consistent with modelTest output.
##
##   4. ML tree optimisation under the best model with stochastic NNI.
##
##   5. Rooting (outgroup if provided, midpoint otherwise) and non-parametric
##      bootstrap with the publication-standard 1000 replicates.
##
##   6. Plotting and reproducibility metadata (sessionInfo, modeltest table).
##
## External dependencies (optional but recommended):
##   - MAFFT  v7.x  (https://mafft.cbrc.jp)
##   - trimAl v1.4  (http://trimal.cgenomics.org)
## If both are unavailable, pure-R fallbacks will be used.
## ============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
for (p in c("ape", "phangorn"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
for (p in c("Biostrings", "DECIPHER"))
  if (!requireNamespace(p, quietly = TRUE))
    BiocManager::install(p, ask = FALSE, update = FALSE)

library(ape)
library(phangorn)
library(Biostrings)
library(DECIPHER)

## ---------------------------------------------------------------------------
## User configuration
## ---------------------------------------------------------------------------
FASTA_PATH      <- "sequences.fasta"
OUTGROUP_NAMES  <- character(0)   # set to character vector for outgroup rooting
BOOTSTRAP_REPS  <- 1000           # 1000 is the publication standard
GAP_TRIM_FRAC   <- 0.5            # max-gap fraction in fallback trimming
MIN_KEEP_COLS   <- 200            # safeguard against over-trimming
THREADS         <- max(1, parallel::detectCores() - 1)

## ---------------------------------------------------------------------------
## Read input FASTA, deduplicate, and sanitise sequence names
## ---------------------------------------------------------------------------
## Identical-sequence duplicates can be removed without information loss and
## significantly speed up the alignment + bootstrap steps. Sequence names are
## sanitised to ASCII-safe characters to prevent Newick-format issues
## downstream (parentheses, colons, commas in labels would break the tree
## file format).
dna <- readDNAStringSet(FASTA_PATH)
dna <- dna[!duplicated(as.character(dna))]
names(dna) <- make.unique(gsub("[^A-Za-z0-9_\\-\\.]", "_", names(dna)))
cat("Sequences retained after deduplication:", length(dna), "\n")

## ---------------------------------------------------------------------------
## Helper: detect external command-line tool availability
## ---------------------------------------------------------------------------
has_cmd <- function(cmd) nzchar(Sys.which(cmd))

## ---------------------------------------------------------------------------
## Step 1: Multiple sequence alignment
## ---------------------------------------------------------------------------
run_mafft <- function(dna_seqs,
                      args = c("--auto", "--thread", as.character(THREADS))) {
  in_fa  <- tempfile(fileext = ".fasta")
  out_fa <- tempfile(fileext = ".fasta")
  writeXStringSet(dna_seqs, in_fa, format = "fasta")
  cmd <- paste(shQuote(Sys.which("mafft")),
               paste(shQuote(args), collapse = " "),
               shQuote(in_fa), ">", shQuote(out_fa))
  status <- system(cmd)
  if (status != 0) stop("MAFFT failed.")
  aln <- readDNAStringSet(out_fa)
  names(aln) <- names(dna_seqs)
  aln
}

if (has_cmd("mafft")) {
  message("Aligning with MAFFT (--auto).")
  aln <- run_mafft(dna)
} else {
  message("MAFFT not found, falling back to DECIPHER::AlignSeqs.")
  aln <- AlignSeqs(dna, processors = THREADS)
}
writeXStringSet(aln, "alignment.fasta", format = "fasta")

## ---------------------------------------------------------------------------
## Step 2: Alignment trimming
## ---------------------------------------------------------------------------
run_trimal <- function(in_fa, out_fa) {
  status <- system2(Sys.which("trimal"),
                    args = c("-in", in_fa, "-out", out_fa, "-automated1"))
  if (status != 0) stop("trimAl failed.")
}

trim_by_gap <- function(aln_dna,
                        max_gap = GAP_TRIM_FRAC,
                        min_cols = MIN_KEEP_COLS) {
  m <- as.matrix(aln_dna)
  gap_prop <- colMeans(m == "-")
  keep <- gap_prop <= max_gap

  ## Remove dangling unkept columns at the alignment ends so the result has
  ## a contiguous block, which is what most downstream tools expect.
  if (any(keep)) {
    keep_idx <- which(keep)
    keep[seq_len(keep_idx[1] - 1)] <- FALSE
    keep[seq(from = tail(keep_idx, 1) + 1, to = length(keep))] <- FALSE
  }

  ## If the gap threshold removes too much, progressively relax it. Without
  ## this safeguard, very-divergent inputs can produce empty alignments.
  if (sum(keep) < min_cols) {
    for (th in seq(max_gap, 0.8, by = 0.05)) {
      keep2 <- gap_prop <= th
      if (any(keep2)) {
        keep_idx <- which(keep2)
        keep2[seq_len(keep_idx[1] - 1)] <- FALSE
        keep2[seq(from = tail(keep_idx, 1) + 1, to = length(keep2))] <- FALSE
      }
      if (sum(keep2) >= min_cols) {
        keep <- keep2
        break
      }
    }
  }
  m_keep <- m[, keep, drop = FALSE]
  out <- DNAStringSet(apply(m_keep, 1, paste0, collapse = ""))
  names(out) <- rownames(m_keep)
  out
}

if (has_cmd("trimal")) {
  message("Trimming with trimAl -automated1.")
  run_trimal("alignment.fasta", "alignment.trimmed.fasta")
  aln_trim <- readDNAStringSet("alignment.trimmed.fasta")
} else {
  message("trimAl not found, falling back to gap-proportion trimming.")
  aln_trim <- trim_by_gap(aln)
  writeXStringSet(aln_trim, "alignment.trimmed.fasta", format = "fasta")
}
cat("Alignment width:", width(aln)[1], "->", width(aln_trim)[1], "\n")

## ---------------------------------------------------------------------------
## Step 3: Initial tree (NJ) and substitution-model selection
## ---------------------------------------------------------------------------
phydat   <- phyDat(as.matrix(aln_trim), type = "DNA")
dist_ml  <- dist.ml(phydat)
tree_nj  <- ladderize(NJ(dist_ml))

fit_init <- pml(tree_nj, data = phydat)
message("Running modelTest...")
mt <- modelTest(fit_init,
                model = c("JC", "F81", "K80", "HKY", "SYM", "GTR"),
                G = TRUE, I = TRUE, k = 4)
mt_table <- as.data.frame(mt)
mt_table <- mt_table[order(mt_table$AICc), ]
write.csv(mt_table, "modeltest_results.csv", row.names = FALSE)

## phangorn::as.pml() returns a pml object pre-configured with the best
## model's parameters; this is the recommended way to extract the chosen
## model from a modelTest output without reparameterising by hand.
fit_best <- as.pml(mt)
message("Best-fit model:")
print(fit_best)

## ---------------------------------------------------------------------------
## Step 4: ML optimisation
## ---------------------------------------------------------------------------
fit_opt <- optim.pml(fit_best,
                     optEdge       = TRUE,
                     optBf         = TRUE,
                     optQ          = TRUE,
                     optGamma      = TRUE,
                     optInv        = TRUE,
                     rearrangement = "stochastic",
                     control       = pml.control(trace = 0))
write.tree(fit_opt$tree, "tree_ML.newick")

## ---------------------------------------------------------------------------
## Step 5: Rooting (outgroup or midpoint)
## ---------------------------------------------------------------------------
tree_rooted <- if (length(OUTGROUP_NAMES) > 0 &&
                   all(OUTGROUP_NAMES %in% fit_opt$tree$tip.label)) {
  root(fit_opt$tree, outgroup = OUTGROUP_NAMES, resolve.root = TRUE)
} else {
  midpoint(fit_opt$tree)
}
write.tree(tree_rooted, "tree_ML_rooted.newick")

## ---------------------------------------------------------------------------
## Step 6: Bootstrap and final plot
## ---------------------------------------------------------------------------
message("Running bootstrap with ", BOOTSTRAP_REPS, " replicates...")
bs <- bootstrap.pml(fit_opt,
                    bs        = BOOTSTRAP_REPS,
                    optNni    = TRUE,
                    multicore = (THREADS > 1),
                    mc.cores  = THREADS,
                    control   = pml.control(trace = 0))
tree_bs <- plotBS(tree_rooted, bs, p = 50, type = "none")
write.tree(tree_bs, "tree_ML_bootstrap.newick")

pdf("tree_ML_bootstrap.pdf", width = 10, height = 14)
plot(tree_bs, cex = 0.6, no.margin = TRUE)
title(main = sprintf("ML phylogeny with %d-replicate bootstrap",
                     BOOTSTRAP_REPS))
dev.off()

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
