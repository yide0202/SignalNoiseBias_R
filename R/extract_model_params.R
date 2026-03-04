# =============================================================================
# Extract GTR Model Parameters from IQ-TREE Output Files
# Unified from GitHub RCode: extract_model_paramsBirds.r + extractmodelparamsFish.r
# (SignalNoiseBias project)
#
# Two entry-point functions:
#   extract_model_params()      -- extracts GTR rates + pooled freqs from .iqtree
#   calculate_base_frequencies() -- extracts per-taxon base freqs from FASTA
#   run_extraction_batch()      -- batch loop over all .iqtree files in a folder
# =============================================================================

# Requires: library(Biostrings)


#' Extract GTR rate parameters and pooled base frequencies from an IQ-TREE file
#'
#' Reads an .iqtree output file and writes rXXp and piXp parameters to
#' a .params.txt file in the format expected by parse_params().
#'
#' @param iqtree_file  path to a .iqtree output file
#' @param output_file  path for the .params.txt output
extract_model_params <- function(iqtree_file, output_file) {
  lines <- readLines(iqtree_file)

  # --- Rate parameters ---
  rate_labels <- c("A-C", "A-G", "A-T", "C-G", "C-T", "G-T")
  rate_map    <- c(
    "A-C" = "rACp", "A-G" = "rAGp", "A-T" = "rATp",
    "C-G" = "rCGp", "C-T" = "rTCp", "G-T" = "rTGp"
  )

  rate_entries <- unlist(lapply(rate_labels, function(label) {
    match_line <- grep(paste0("^\\s*", label, ":"), lines, value = TRUE)
    if (length(match_line) > 0) {
      val <- as.numeric(trimws(strsplit(match_line, ":")[[1]][2]))
      paste0(rate_map[[label]], "=", format(val, digits = 6), ";")
    } else {
      NULL
    }
  }))

  # --- State frequencies ---
  freq_line_idx <- grep("State frequencies:", lines)
  freq_entries  <- c()

  if (length(freq_line_idx) > 0) {
    if (grepl("equal frequencies", lines[freq_line_idx])) {
      freqs        <- rep(0.25, 4)
      names(freqs) <- c("piAp", "piCp", "piGp", "piTp")
    } else {
      freq_lines <- lines[(freq_line_idx + 1):(freq_line_idx + 5)]
      freqs      <- unlist(lapply(freq_lines, function(line) {
        matches <- regmatches(line, regexec("pi\\((.)\\)\\s*=\\s*([0-9.]+)", line))[[1]]
        if (length(matches) == 3) {
          base <- matches[2]
          val  <- as.numeric(matches[3])
          setNames(val, paste0("pi", base, "p"))
        } else {
          NULL
        }
      }))
    }
    freq_entries <- paste0(names(freqs), "=", format(freqs, digits = 6), ";")
  }

  # --- Write to file ---
  writeLines(c(rate_entries, freq_entries), con = output_file)
  message("Written model parameters to: ", output_file)
}


#' Compute per-taxon base frequencies from a FASTA alignment and append to params file
#'
#' Matches four taxon groups to sequences in the alignment (using partial name
#' matching in order, first hit wins) and writes piT1..piG4 entries.
#'
#' @param fasta_file   path to a FASTA alignment file
#' @param taxon1..4   character vectors of candidate names for each of the 4 taxa
#'                    (first matching name in the alignment is used)
#' @param output_file  path to the .params.txt file to APPEND to
calculate_base_frequencies <- function(fasta_file, taxon1, taxon2, taxon3, taxon4,
                                       output_file) {
  aln       <- Biostrings::readDNAStringSet(fasta_file)
  aln_names <- names(aln)

  # Return index of first matching candidate, or NA
  match_taxon <- function(taxon_group) {
    for (candidate in taxon_group) {
      idx <- grep(candidate, aln_names, ignore.case = TRUE)
      if (length(idx) > 0) return(idx[1])
    }
    warning("None of the candidates matched in alignment: ",
            paste(taxon_group, collapse = ", "))
    NA
  }

  matched_indices <- c(
    match_taxon(taxon1), match_taxon(taxon2),
    match_taxon(taxon3), match_taxon(taxon4)
  )

  if (any(is.na(matched_indices)))
    stop("One or more taxon groups could not be matched. Check FASTA and taxon lists.")

  # Compute A/C/G/T frequencies from one sequence
  compute_freqs <- function(seq) {
    seq   <- toupper(as.character(seq))
    seq   <- gsub("-", "", seq)
    bases <- table(strsplit(seq, "")[[1]])
    total <- sum(bases[c("A", "C", "G", "T")], na.rm = TRUE)
    sapply(c("T", "C", "A", "G"), function(b) {
      if (!is.na(bases[b])) bases[b] / total else 0
    })
  }

  output_lines <- c()
  for (i in seq_along(matched_indices)) {
    idx   <- matched_indices[i]
    freqs <- compute_freqs(aln[[idx]])
    output_lines <- c(output_lines,
                      sprintf("piT%d=%.9f;", i, freqs["T"]),
                      sprintf("piC%d=%.9f;", i, freqs["C"]),
                      sprintf("piA%d=%.9f;", i, freqs["A"]),
                      sprintf("piG%d=%.9f;", i, freqs["G"]))
  }

  write(output_lines, file = output_file, append = TRUE, sep = "\n")
  message("Base frequencies appended to: ", output_file)
}


#' Batch-process all .iqtree files in a directory
#'
#' For each .iqtree file: (1) extract GTR params, (2) calculate per-taxon
#' base frequencies from the matching FASTA.  Output params are written to
#' <locus>.params.txt in output_dir.
#'
#' @param iqtree_dir   directory containing .iqtree files (and matching FASTA files)
#' @param output_dir   directory for .params.txt output
#' @param taxon1..4   taxon name candidate lists (passed to calculate_base_frequencies)
#' @param fasta_dir    if NULL, looks for FASTA in iqtree_dir; otherwise uses fasta_dir
run_extraction_batch <- function(iqtree_dir, output_dir,
                                 taxon1, taxon2, taxon3, taxon4,
                                 fasta_dir = NULL) {
  if (is.null(fasta_dir)) fasta_dir <- iqtree_dir
  model_files <- list.files(iqtree_dir, pattern = "\\.iqtree$", full.names = TRUE)

  if (length(model_files) == 0)
    stop("No .iqtree files found in: ", iqtree_dir)

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  for (mdl_file in model_files) {
    mdl_base        <- tools::file_path_sans_ext(basename(mdl_file))
    output_params   <- file.path(output_dir, paste0(mdl_base, ".params.txt"))
    fasta_file      <- file.path(fasta_dir, mdl_base)

    cat("Processing:", mdl_base, "\n")

    # Step 1: extract GTR rates + pooled frequencies
    extract_model_params(mdl_file, output_params)

    # Step 2: append per-taxon base frequencies
    if (!file.exists(fasta_file)) {
      message("FASTA not found, skipping per-taxon freqs: ", fasta_file)
      next
    }

    tryCatch(
      calculate_base_frequencies(fasta_file, taxon1, taxon2, taxon3, taxon4,
                                 output_params),
      error = function(e) message("Skipping ", mdl_base, ": ", e$message)
    )
  }
  cat("Batch extraction complete.\n")
}
