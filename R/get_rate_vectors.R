# =============================================================================
# Extract Per-UCE Rate Vectors from IQ-TREE mlrate Output
# Translated from GitHub RCode: GetRateVectorsFishUCE.r
# (SignalNoiseBias project)
#
# Two main tasks from the original script:
#   1. extract_rate_vectors_from_mlrate() -- splits an IQ-TREE .mlrate file
#      into per-UCE .ratevec files using a NEXUS charset definition.
#   2. extract_loci_from_alignment()      -- splits a concatenated FASTA into
#      per-UCE FASTA files and removes all-gap sequences.
# =============================================================================

# Requires: library(dplyr), library(stringr), library(Biostrings)


#' Parse a NEXUS charset file into a data.frame of locus name + start/end
#'
#' @param charset_file  path to the .charsets file
#' @return data.frame with columns: name, start, end
parse_charset <- function(charset_file) {
  charset_lines <- readLines(charset_file, warn = FALSE)
  charset_lines <- charset_lines[grepl("^charset", charset_lines)]

  charset_df <- data.frame(raw = charset_lines, stringsAsFactors = FALSE)
  charset_df$name <- stringr::str_extract(charset_df$raw, "'[^']+'")
  charset_df$name <- stringr::str_replace_all(charset_df$name, "'", "")
  charset_df$name <- stringr::str_replace(charset_df$name, "\\.nexus$", "")
  charset_df$range <- stringr::str_extract(charset_df$raw, "=\\s*\\d+-\\d+")
  charset_df$range <- stringr::str_remove(charset_df$range, "^=\\s*")
  charset_df$start <- as.integer(stringr::str_extract(charset_df$range, "^\\d+"))
  charset_df$end   <- as.integer(stringr::str_extract(charset_df$range, "\\d+$"))
  charset_df[, c("name", "start", "end")]
}


#' Extract per-UCE rate vectors from an IQ-TREE .mlrate file
#'
#' Reads the IQ-TREE per-site rate file and the charset definition, then
#' writes one .ratevec file per UCE locus in Mathematica format.
#'
#' @param mlrate_file   path to the IQ-TREE .mlrate file (tab-separated, header "Site Rate")
#' @param charset_file  path to the NEXUS .charsets file
#' @param output_dir    directory for output .ratevec files (created if absent)
extract_rate_vectors_from_mlrate <- function(mlrate_file, charset_file, output_dir) {
  rate_data  <- read.table(mlrate_file, header = TRUE, sep = "\t")
  charset_df <- parse_charset(charset_file)

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  for (i in seq_len(nrow(charset_df))) {
    locus_name <- charset_df$name[i]
    start_pos  <- charset_df$start[i]
    end_pos    <- charset_df$end[i]

    rates     <- rate_data$Rate[start_pos:end_pos]
    rate_line <- paste0(
      "ratevectorp = {",
      paste0(sprintf("%.5f", rates), collapse = ","),
      "};"
    )
    writeLines(rate_line, file.path(output_dir, paste0(locus_name, ".ratevec")))
  }

  cat(sprintf("Wrote %d .ratevec files to: %s\n", nrow(charset_df), output_dir))
  invisible(nrow(charset_df))
}


#' Split a concatenated FASTA alignment into per-UCE FASTA files
#'
#' Also removes sequences that consist entirely of gaps, Ns, or ambiguity characters.
#'
#' @param fasta_file    path to the concatenated alignment (FASTA format)
#' @param charset_file  path to the NEXUS .charsets file
#' @param output_dir    directory for per-UCE FASTA output files
extract_loci_from_alignment <- function(fasta_file, charset_file, output_dir) {
  full_alignment <- Biostrings::readBStringSet(fasta_file, format = "fasta")
  charset_df     <- parse_charset(charset_file)

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  # Helper: TRUE if sequence has no informative sites (only ?, N, n, -, .)
  is_empty <- function(seq) {
    cleaned <- gsub("[-Nn?\\.]", "", as.character(seq))
    nchar(cleaned) == 0
  }

  for (i in seq_len(nrow(charset_df))) {
    locus_name <- charset_df$name[i]
    start_pos  <- charset_df$start[i]
    end_pos    <- charset_df$end[i]

    # Extract subsequences
    locus_seqs        <- Biostrings::subseq(full_alignment, start = start_pos, end = end_pos)
    names(locus_seqs) <- names(full_alignment)

    # Remove all-gap sequences
    non_empty <- locus_seqs[!sapply(locus_seqs, is_empty)]

    out_fasta <- file.path(output_dir, paste0(locus_name, ".fasta"))
    if (length(non_empty) > 0) {
      Biostrings::writeXStringSet(non_empty, filepath = out_fasta, format = "fasta")
    } else {
      warning("All sequences empty for locus: ", locus_name)
    }
  }

  cat(sprintf("Extracted %d loci to: %s\n", nrow(charset_df), output_dir))
  invisible(nrow(charset_df))
}
