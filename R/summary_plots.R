# =============================================================================
# Summary Plots for Signal / Noise / Bias Results
# Integrates GitHub RCode: BirdSummary.r + FindBiasBirdLoci.r +
#                          FindBiasedPercomorphLoci.r
# (SignalNoiseBias project)
#
# All plots use ggplot2 (improvement over any base-R equivalents).
# Algorithms and plot types are unchanged from the originals.
# =============================================================================

# Requires: library(tidyverse)   (ggplot2 + dplyr + stringr)


#' Tally percent of loci where Noise / Bias / (Noise+Bias) exceeds Signal
#'
#' Equivalent to BirdSummary.r
#'
#' @param results_dir  directory containing per-locus CSV files
#' @param n_total      total number of loci in the dataset (for % calculation)
#' @return invisibly: the tally data.frame; also prints it
plot_snb_summary <- function(results_dir, n_total = NULL) {
  file_list <- list.files(results_dir, pattern = "\\.csv$", full.names = TRUE)
  file_list <- file_list[!grepl("summary", basename(file_list), ignore.case = TRUE)]

  tally_noise_gt_signal       <- 0L
  tally_bias_gt_signal        <- 0L
  tally_noiseplusbias_gt_signal <- 0L

  for (file in file_list) {
    df <- read.csv(file)
    if (nrow(df) == 0) next
    last_row  <- tail(df, 1)
    mu_signal <- last_row$MuValueSignal
    mu_noise  <- last_row$MuValueNoise
    mu_bias   <- last_row$MuValueBias

    if (mu_noise > mu_signal)                tally_noise_gt_signal       <- tally_noise_gt_signal + 1L
    if (mu_bias  > mu_signal)                tally_bias_gt_signal        <- tally_bias_gt_signal  + 1L
    if ((mu_noise + mu_bias) > mu_signal)    tally_noiseplusbias_gt_signal <- tally_noiseplusbias_gt_signal + 1L
  }

  # Convert to percent
  total <- if (!is.null(n_total)) n_total else length(file_list)
  summary_df <- data.frame(
    Condition = c("Noise > Signal", "Bias > Signal", "Noise + Bias > Signal"),
    Count     = c(tally_noise_gt_signal, tally_bias_gt_signal, tally_noiseplusbias_gt_signal),
    Percent   = c(tally_noise_gt_signal, tally_bias_gt_signal, tally_noiseplusbias_gt_signal) /
                total * 100
  )

  # Lollipop/bar chart (matches BirdSummary.r original)
  p <- ggplot(summary_df, aes(x = reorder(Condition, Percent), y = Percent)) +
    geom_col(fill = "steelblue", width = 0.6) +
    geom_text(aes(label = sprintf("%.1f%%", Percent)), hjust = -0.2, size = 5) +
    coord_flip() +
    theme_minimal(base_size = 14) +
    labs(
      title = "Percent of Loci where Signal is Overwhelmed by Noise or Bias",
      x     = NULL,
      y     = "Percent of loci"
    ) +
    theme(
      plot.title  = element_text(face = "bold"),
      axis.text.y = element_text(size = 12),
      axis.text.x = element_text(size = 11)
    ) +
    expand_limits(y = max(summary_df$Percent) * 1.15)

  print(p)
  print(summary_df)
  invisible(summary_df)
}


#' Identify biased loci and plot Noise/Signal ratio distributions
#'
#' Equivalent to FindBiasBirdLoci.r / FindBiasedPercomorphLoci.r
#'
#' @param results_dir  directory containing per-locus CSV files
#' @param title_prefix short prefix for plot titles (e.g. "Birds" or "Percomorpha")
#' @return invisibly: the ratios data.frame sorted by Noise/Signal ascending
plot_bias_loci <- function(results_dir, title_prefix = "") {
  file_list <- list.files(results_dir, pattern = "\\.csv$", full.names = TRUE)
  file_list <- file_list[!grepl("summary", basename(file_list), ignore.case = TRUE)]

  files_bias_only <- character(0)

  rows <- lapply(seq_along(file_list), function(i) {
    file <- file_list[i]
    df   <- read.csv(file)
    if (nrow(df) == 0) return(NULL)

    last_row  <- tail(df, 1)
    mu_signal <- as.numeric(last_row$MuValueSignal)
    mu_noise  <- as.numeric(last_row$MuValueNoise)
    mu_bias   <- as.numeric(last_row$MuValueBias)
    mu_ratio  <- mu_noise / mu_signal

    data.frame(
      locus            = file,
      signal           = mu_signal,
      noise            = mu_noise,
      bias             = mu_bias,
      `Noise/Signal`   = mu_ratio,
      check.names      = FALSE,
      stringsAsFactors = FALSE
    )
  })

  ratios <- do.call(rbind, rows[!sapply(rows, is.null)])

  # Identify biased loci (bias > signal)
  files_bias_only <- basename(ratios$locus[ratios$bias > ratios$signal])
  cat("Loci where Bias > Signal:\n")
  print(files_bias_only)

  # --- Plot 1: Density of Noise/Signal ratios ---
  p1 <- ggplot(ratios, aes(x = `Noise/Signal`)) +
    geom_density(fill = "skyblue", alpha = 0.5) +
    geom_vline(
      xintercept = quantile(ratios$`Noise/Signal`, probs = c(0.25, 0.5, 0.75), na.rm = TRUE),
      linetype = "dashed", color = "red"
    ) +
    theme_minimal(base_size = 14) +
    labs(
      title = paste(title_prefix, "Density of Noise/Signal Ratios"),
      x     = "Noise / Signal",
      y     = "Density"
    )
  print(p1)

  # --- Plot 2: Histogram of Noise/Signal ratios ---
  p2 <- ggplot(ratios, aes(x = `Noise/Signal`)) +
    geom_histogram(binwidth = 0.5, fill = "steelblue", color = "white", alpha = 0.8) +
    geom_vline(
      xintercept = quantile(ratios$`Noise/Signal`, probs = c(0.25, 0.5, 0.75), na.rm = TRUE),
      linetype = "dashed", color = "red"
    ) +
    theme_minimal(base_size = 14) +
    labs(
      title = paste(title_prefix, "Distribution of Noise/Signal Ratios"),
      x     = "Noise / Signal",
      y     = "Count"
    )
  print(p2)

  # --- Plot 3: Per-locus bar chart sorted by Noise/Signal ---
  ratios_sorted <- ratios
  ratios_sorted$locus_id <- basename(ratios_sorted$locus)
  ratios_sorted <- ratios_sorted[order(ratios_sorted$`Noise/Signal`), ]
  ratios_sorted$locus_id <- factor(ratios_sorted$locus_id,
                                   levels = ratios_sorted$locus_id)

  p3 <- ggplot(ratios_sorted, aes(x = locus_id, y = `Noise/Signal`)) +
    geom_col(fill = "darkgreen") +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6)
    ) +
    labs(
      title = paste(title_prefix, "Noise/Signal Ratio by Locus (Sorted)"),
      x     = "Locus",
      y     = "Noise / Signal"
    )
  print(p3)

  invisible(ratios_sorted)
}
