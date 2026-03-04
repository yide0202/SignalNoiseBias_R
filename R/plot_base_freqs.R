# =============================================================================
# Plot Base Frequency Distributions
# Translated from GitHub RCode: PlotBasefreqsFishes.r
# (SignalNoiseBias project)
#
# Reads all .fasta.params.txt files in a directory, extracts pi parameters,
# and produces a faceted bar plot of mean ± SD base composition by group
# (groups: p, 1, 2, 3, 4 corresponding to pooled and per-taxon partitions).
# =============================================================================

# Requires: library(tidyverse)


#' Plot base frequency distributions from a directory of .params.txt files
#'
#' Equivalent to PlotBasefreqsFishes.r.
#'
#' @param param_dir  directory containing .fasta.params.txt files
#' @param title      plot title (default: "Base Composition by pi Group")
#' @return invisibly: the pi summary data.frame
plot_base_freqs <- function(param_dir,
                            title = "Base Composition by pi Group (Mean \u00b1 SD)") {
  param_files <- list.files(
    param_dir, pattern = "fasta\\.params\\.txt$", full.names = TRUE
  )

  if (length(param_files) == 0)
    stop("No .fasta.params.txt files found in: ", param_dir)

  # Parse all parameter files into a wide data.frame
  parse_one <- function(filepath) {
    lines  <- readLines(filepath, warn = FALSE)
    lines  <- lines[nchar(trimws(lines)) > 0]
    lines  <- gsub(";", "", lines)
    kv     <- do.call(rbind, strsplit(lines, "="))
    if (ncol(kv) < 2) return(NULL)
    vals   <- suppressWarnings(as.numeric(trimws(kv[, 2])))
    nms    <- trimws(kv[, 1])
    df     <- as.data.frame(t(vals), stringsAsFactors = FALSE)
    colnames(df) <- nms
    df[, !is.na(vals)]  # drop non-numeric
  }

  param_data <- do.call(
    function(...) {
      dplyr::bind_rows(...)
    },
    lapply(param_files, parse_one)
  )
  param_data$file <- basename(param_files)

  # Pivot to long format; keep only piXp, piX1..piX4
  pi_long <- tidyr::pivot_longer(
    param_data,
    cols      = tidyr::matches("^pi[ATCG][p1234]$"),
    names_to  = "parameter",
    values_to = "value"
  )
  pi_long <- dplyr::mutate(pi_long,
    base  = stringr::str_extract(parameter, "[ATCG]"),
    group = stringr::str_extract(parameter, "(?<=pi[ATCG])\\w")
  )
  pi_long$group <- factor(pi_long$group, levels = c("p", "1", "2", "3", "4"))
  pi_long$base  <- factor(pi_long$base,  levels = c("A", "T", "C", "G"))

  # Summarise
  pi_summary <- dplyr::summarise(
    dplyr::group_by(pi_long, group, base),
    mean_value = mean(value, na.rm = TRUE),
    sd_value   = sd(value,   na.rm = TRUE),
    .groups    = "drop"
  )

  # Faceted bar chart (matches PlotBasefreqsFishes.r)
  p <- ggplot2::ggplot(pi_summary,
                       ggplot2::aes(x = base, y = mean_value, fill = base)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = mean_value - sd_value, ymax = mean_value + sd_value),
      width = 0.2
    ) +
    ggplot2::facet_wrap(~ group, nrow = 1) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::labs(title = title, x = "Base", y = "Mean pi Value") +
    ggplot2::theme(
      legend.position = "none",
      strip.text      = ggplot2::element_text(face = "bold"),
      axis.text.x     = ggplot2::element_text(size = 12)
    )

  print(p)
  invisible(pi_summary)
}
