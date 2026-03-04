# =============================================================================
# Batch Analysis Driver
# Equivalent to Mathematica runEverythingv5.nb
# (SignalNoiseBias project)
#
# Discovers all .fasta.params.txt + .ratevec file pairs in a data directory,
# runs run_snb_analysis() on each, and saves per-locus CSV results.
#
# Usage:
#   source("R/batch_run.R")
#   run_batch_analysis(data_dir, output_dir, internode)
#
# Or from the Birds/run_birds.R or Percomorpha/run_percomorpha.R scripts.
# =============================================================================

# NOTE: source R/gtr_model.R, R/parse_data.R, R/signal_noise_bias.R first.


#' Run Signal/Noise/Bias analysis for all loci in a data directory
#'
#' Discovers every .fasta.params.txt file in data_dir, locates the matching
#' .ratevec file, runs run_snb_analysis(), and writes one CSV per locus into
#' output_dir.  A summary data frame is returned invisibly.
#'
#' @param data_dir    directory containing .fasta.params.txt and .ratevec files
#' @param output_dir  directory for CSV output (created if absent)
#' @param internode   numeric vector of 5 branch lengths (see signal_noise_bias.R)
#' @param verbose     print progress messages (default TRUE)
#' @return invisibly: data.frame summary with columns locus, signal, noise, bias
run_batch_analysis <- function(data_dir, output_dir, internode, verbose = TRUE) {

  # Discover parameter files
  param_files <- list.files(data_dir, pattern = "\\.fasta\\.params\\.txt$",
                            full.names = TRUE)
  if (length(param_files) == 0)
    stop("No .fasta.params.txt files found in: ", data_dir)

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  n_loci     <- length(param_files)
  summary_df <- data.frame(
    locus  = character(n_loci),
    signal = numeric(n_loci),
    noise  = numeric(n_loci),
    bias   = numeric(n_loci),
    stringsAsFactors = FALSE
  )

  t_start <- proc.time()

  for (i in seq_len(n_loci)) {
    pfile <- param_files[i]

    # Derive the corresponding .ratevec filename
    # Convention: strip ".params.txt" -> append nothing (file is <base>.fasta.ratevec)
    base      <- sub("\\.params\\.txt$", "", pfile)   # remove .params.txt
    rfile     <- paste0(base, "vec")                  # .fasta.ratevec

    if (!file.exists(rfile)) {
      warning("Rate vector file not found, skipping: ", rfile)
      summary_df$locus[i] <- basename(base)
      next
    }

    locus_name <- sub("\\.fasta$", "",
                      sub("\\.fasta\\.params\\.txt$", "", basename(pfile)))

    if (verbose)
      cat(sprintf("[%d/%d] %s ...\n", i, n_loci, locus_name))

    # Load and run
    params    <- resolve_params(parse_params(pfile))
    ratevec   <- parse_ratevec(rfile)
    result    <- run_snb_analysis(ratevec, params, internode)

    # Write per-locus CSV
    out_csv <- file.path(output_dir, paste0(locus_name, ".csv"))
    write.csv(result, out_csv, row.names = FALSE)

    # Record summary (final row = cumulative total)
    nr <- nrow(result)
    summary_df$locus[i]  <- locus_name
    summary_df$signal[i] <- result$MuValueSignal[nr]
    summary_df$noise[i]  <- result$MuValueNoise[nr]
    summary_df$bias[i]   <- result$MuValueBias[nr]
  }

  elapsed <- (proc.time() - t_start)["elapsed"]
  if (verbose)
    cat(sprintf("\nDone: %d loci processed in %.1f s\n", n_loci, elapsed))

  # Write combined summary CSV
  summary_csv <- file.path(output_dir, "summary_all_loci.csv")
  write.csv(summary_df, summary_csv, row.names = FALSE)
  if (verbose)
    cat("Summary written to:", summary_csv, "\n")

  invisible(summary_df)
}


#' Combine all per-locus CSV result files into a single summary table
#'
#' Convenience wrapper to read back results from a completed batch run.
#'
#' @param output_dir  directory containing per-locus CSV files from run_batch_analysis()
#' @return data.frame with columns: locus, signal, noise, bias, noise_signal_ratio
load_batch_results <- function(output_dir) {
  csv_files <- list.files(output_dir, pattern = "\\.csv$", full.names = TRUE)
  csv_files <- csv_files[!grepl("summary", basename(csv_files), ignore.case = TRUE)]

  if (length(csv_files) == 0)
    stop("No per-locus CSV files found in: ", output_dir)

  rows <- lapply(csv_files, function(f) {
    df <- read.csv(f)
    if (nrow(df) == 0) return(NULL)
    lr <- tail(df, 1)
    data.frame(
      locus  = sub("\\.csv$", "", basename(f)),
      signal = lr$MuValueSignal,
      noise  = lr$MuValueNoise,
      bias   = lr$MuValueBias,
      noise_signal_ratio = lr$MuValueNoise / lr$MuValueSignal,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows[!sapply(rows, is.null)])
}
