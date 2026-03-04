# =============================================================================
# Percomorpha Batch Analysis Script
# (SignalNoiseBias project - Percomorpha analysis)
#
# Runs the Signal/Noise/Bias analysis for all Percomorpha UCE loci.
# Input:  data/Percomorpha/MathematicaInputs/ (uce-*.fasta.params.txt + .ratevec)
# Output: output/Percomorpha/                 (one CSV per locus + summary_all_loci.csv)
#
# Usage:
#   Rscript Percomorpha/run_percomorpha.R
#   -- or source in RStudio --
# =============================================================================

# ---------- locate project root ----------------------------------------------
proj_root <- normalizePath(
  file.path(dirname(if (interactive()) rstudioapi::getActiveDocumentContext()$path
                    else commandArgs(trailingOnly = FALSE)[
                      grep("--file=", commandArgs(trailingOnly = FALSE))][1]),
            ".."),
  mustWork = FALSE
)
if (!dir.exists(file.path(proj_root, "R")))
  proj_root <- getwd()

# ---------- load library functions -------------------------------------------
source(file.path(proj_root, "R", "gtr_model.R"))
source(file.path(proj_root, "R", "parse_data.R"))
source(file.path(proj_root, "R", "signal_noise_bias.R"))
source(file.path(proj_root, "R", "batch_run.R"))
source(file.path(proj_root, "Percomorpha", "config_percomorpha.R"))

# ---------- paths ------------------------------------------------------------
data_dir   <- file.path(proj_root, "data", "Percomorpha", "MathematicaInputs")
output_dir <- file.path(proj_root, "output", "Percomorpha")

if (!dir.exists(data_dir))
  stop("Percomorpha data directory not found: ", data_dir,
       "\nCopy uce-*.fasta.params.txt and uce-*.fasta.ratevec files there first.")

# ---------- run batch analysis -----------------------------------------------
cat("=== Percomorpha Signal/Noise/Bias Batch Analysis ===\n")
cat("Data dir  :", data_dir, "\n")
cat("Output dir:", output_dir, "\n")
cat("Internode :", paste(PERCOMORPHA_INTERNODE, collapse = ", "), "\n\n")

summary_df <- run_batch_analysis(
  data_dir   = data_dir,
  output_dir = output_dir,
  internode  = PERCOMORPHA_INTERNODE,
  verbose    = TRUE
)

# ---------- print summary ----------------------------------------------------
cat("\n=== Percomorpha Analysis Summary ===\n")
cat(sprintf("Loci processed: %d\n", nrow(summary_df)))
cat(sprintf("Loci where Noise > Signal: %d / %d\n",
            sum(summary_df$noise > summary_df$signal, na.rm = TRUE),
            nrow(summary_df)))
cat(sprintf("Loci where Bias > Signal : %d / %d\n",
            sum(summary_df$bias  > summary_df$signal, na.rm = TRUE),
            nrow(summary_df)))
