# =============================================================================
# Combine Rate Vectors
# Translated from GitHub RCode: CombineRateVectorsv2.R
# (SignalNoiseBias project)
#
# Reads all .ratevec files in a directory and concatenates their per-site
# rate vectors into a single combined .ratevec file in Mathematica format.
# =============================================================================

# Requires: library(stringr)


#' Extract per-site rates from a single .ratevec file
#'
#' @param filepath  path to a .ratevec file
#' @return numeric vector of rate multipliers
extract_ratevec <- function(filepath) {
  contents   <- readLines(filepath, warn = FALSE)
  line       <- paste(contents, collapse = "")
  vec_string <- stringr::str_extract(line, "\\{.*\\}")
  vec_string <- stringr::str_remove_all(vec_string, "[\\{\\}]")
  as.numeric(stringr::str_split(vec_string, ",")[[1]])
}


#' Combine all .ratevec files in a directory into one concatenated file
#'
#' Equivalent to CombineRateVectorsv2.R.
#' The output file is written in standard Mathematica format:
#'   ratevectorp = {val1,val2,...};
#'
#' @param ratevec_dir   directory containing .ratevec files
#' @param output_file   path for the combined output file
#'                      (default: <ratevec_dir>/combined_AllLoci.ratevec)
#' @return invisibly: the combined numeric vector
combine_ratevectors <- function(
    ratevec_dir,
    output_file = file.path(ratevec_dir, "combined_AllLoci.ratevec")
) {
  ratevec_files <- list.files(ratevec_dir, pattern = "\\.ratevec$", full.names = TRUE)
  ratevec_files <- ratevec_files[basename(ratevec_files) != basename(output_file)]

  if (length(ratevec_files) == 0)
    stop("No .ratevec files found in: ", ratevec_dir)

  cat(sprintf("Combining %d .ratevec files...\n", length(ratevec_files)))

  all_values <- unlist(lapply(ratevec_files, extract_ratevec))

  formatted_vector <- paste0(
    "ratevectorp = {",
    paste(format(all_values, scientific = FALSE), collapse = ","),
    "};"
  )

  writeLines(formatted_vector, output_file)
  cat("Written to:", output_file, "\n")
  cat(sprintf("Total sites: %d\n", length(all_values)))

  invisible(all_values)
}


#' Combine rate vectors in Noise/Signal sorted order (low to high)
#'
#' Used to generate sorted combined rate vectors for downstream Mathematica
#' analyses.  Matches the sorted barplot order from FindBias*.r.
#'
#' @param ratevec_dir   directory containing .ratevec files
#' @param sorted_loci   character vector of locus names in desired sort order
#'                      (basename without extension; from plot_bias_loci() result)
#' @param output_file   path for the sorted combined output file
#' @return invisibly: the combined numeric vector in sorted order
combine_ratevectors_sorted <- function(
    ratevec_dir,
    sorted_loci,
    output_file = file.path(ratevec_dir, "combined_OrderedLowtoHigh.ratevec")
) {
  # Build full paths from sorted locus names
  ratevec_files <- file.path(ratevec_dir, paste0(sorted_loci, ".ratevec"))
  missing       <- !file.exists(ratevec_files)

  if (any(missing))
    warning("Some rate vector files not found:\n",
            paste(ratevec_files[missing], collapse = "\n"))

  ratevec_files <- ratevec_files[!missing]
  all_values    <- unlist(lapply(ratevec_files, extract_ratevec))

  formatted_vector <- paste0(
    "ratevectorp = {",
    paste(format(all_values, scientific = FALSE), collapse = ","),
    "};"
  )

  writeLines(formatted_vector, output_file)
  cat("Sorted combined rate vector written to:", output_file, "\n")
  cat(sprintf("Total sites: %d\n", length(all_values)))

  invisible(all_values)
}
