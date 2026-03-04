# =============================================================================
# Per-Taxon Base Frequency Calculation from Concatenated FASTA
# Unified from GitHub RCode: getBirdBaseFreqs.r + GetBaseFreqsPercomorpha.r
# (SignalNoiseBias project)
#
# Reads a concatenated FASTA alignment, computes per-taxon (piT1..piG4)
# and whole-alignment (piTp..piGp) base frequencies, and outputs them in
# the .params.txt format expected by parse_params().
# =============================================================================

# Requires: library(Biostrings), library(tidyverse)


#' Get base frequencies from one DNAString (ignores gaps)
#'
#' @param dna_seq  a DNAString or character sequence
#' @return named numeric vector of A/C/G/T frequencies summing to 1
get_base_freqs <- function(dna_seq) {
  freqs <- Biostrings::alphabetFrequency(dna_seq, baseOnly = TRUE)
  total <- sum(freqs[c("A", "C", "G", "T")])
  if (total == 0) return(c(A = 0.25, C = 0.25, G = 0.25, T = 0.25))
  freqs[c("A", "C", "G", "T")] / total
}


#' Compute per-taxon and pooled base frequencies from a concatenated FASTA
#'
#' Equivalent to getBirdBaseFreqs.r (Birds) and GetBaseFreqsPercomorpha.r (Fish).
#'
#' Four taxa are selected by name (order determines partition 1-4).
#' The function also computes:
#'   - average across the 4 taxa (suffix 0)
#'   - whole-alignment frequencies (suffix p)
#'
#' @param fasta_file  path to a concatenated FASTA alignment
#' @param taxa        named character vector of length 4: names must match (partially)
#'                    sequence names in the FASTA; names(taxa) = taxon IDs,
#'                    values = exact or partial FASTA header strings
#' @param print_output  if TRUE (default), print formatted .params.txt lines
#' @return invisibly: data.frame with columns (label, value)
compute_taxon_base_freqs <- function(fasta_file, taxa, print_output = TRUE) {
  seqs       <- Biostrings::readDNAStringSet(fasta_file)
  names(seqs) <- sub(" .*", "", names(seqs))   # strip header after first space

  suffixes <- setNames(as.character(seq_along(taxa)), taxa)

  # Match each taxon name to a sequence
  filtered_seqs <- seqs[names(seqs) %in% taxa]
  if (length(filtered_seqs) < length(taxa))
    warning(length(taxa) - length(filtered_seqs), " taxon(s) not found in FASTA.")

  # Per-taxon frequencies
  freq_list <- Map(function(taxon, suffix) {
    freqs <- get_base_freqs(filtered_seqs[[taxon]])
    data.frame(
      label = c(paste0("piA", suffix), paste0("piC", suffix),
                paste0("piG", suffix), paste0("piT", suffix)),
      value = c(freqs["A"], freqs["C"], freqs["G"], freqs["T"]),
      stringsAsFactors = FALSE
    )
  }, names(filtered_seqs), suffixes[names(filtered_seqs)])

  taxon_freqs <- do.call(rbind, freq_list)

  # Average of the 4 taxa (suffix = 0)
  avg_freqs <- aggregate(value ~ sub("[1234]$", "", label), data = taxon_freqs, FUN = mean)
  colnames(avg_freqs) <- c("base_key", "value")
  avg_freqs$label <- sub("pi([ACGT])$", "pi\\10", avg_freqs$base_key)
  avg_freqs <- avg_freqs[, c("label", "value")]

  # Whole-alignment frequencies (suffix = p)
  all_seq_freqs <- get_base_freqs(
    Biostrings::DNAString(paste0(as.character(seqs), collapse = ""))
  )
  all_freqs <- data.frame(
    label = c("piAp", "piCp", "piGp", "piTp"),
    value = c(all_seq_freqs["A"], all_seq_freqs["C"],
              all_seq_freqs["G"], all_seq_freqs["T"]),
    stringsAsFactors = FALSE
  )

  final_output <- rbind(taxon_freqs, avg_freqs, all_freqs)

  if (print_output) {
    lines <- sprintf("%s = %.5f;", final_output$label, final_output$value)
    cat(paste(lines, collapse = "\n"), "\n")
  }

  invisible(final_output)
}
