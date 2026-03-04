# =============================================================================
# Data File Parsers
# Handles the .params.txt and .ratevec file formats used in the
# SignalNoiseBias project (Birds and Percomorpha datasets).
#
# Naming-convention note:
#   Params files use alphabetical order: rACp, rATp
#   Template.nb uses canonical order:   rCAp, rTAp
#   In GTR the rates are symmetric (rAC = rCA), so both are equivalent.
#   resolve_params() handles both automatically via get_param().
# =============================================================================


#' Parse a GTR parameter file (.fasta.params.txt)
#'
#' Handles both naming conventions found in the data:
#'   rACp / rATp  (params files: alphabetical order)
#'   rCAp / rTAp  (Template.nb canonical convention)
#'
#' @param filepath  path to a .fasta.params.txt file
#' @return named list of numeric parameters
parse_params <- function(filepath) {
  lines <- readLines(filepath, warn = FALSE)
  params <- list()

  for (line in lines) {
    line <- trimws(line)
    if (nchar(line) == 0 || startsWith(line, "#")) next
    line <- sub(";\\s*$", "", line)          # strip trailing semicolon
    if (!grepl("=", line)) next

    parts   <- strsplit(line, "=")[[1]]
    if (length(parts) != 2) next
    varname <- trimws(parts[1])
    value   <- suppressWarnings(as.numeric(trimws(parts[2])))
    if (is.na(value)) next

    params[[varname]] <- value
  }

  params
}


#' Convenience getter: look up a parameter with fallback names
#'
#' Tries canonical name first (Template.nb convention), then the alphabetical
#' variant used in params files, then a supplied default.
#'
#' @param params  named list from parse_params()
#' @param canon   canonical variable name (e.g. "rCAp")
#' @param alt     alternative name (e.g. "rACp")
#' @param default numeric default if neither is found
#' @return numeric value
get_param <- function(params, canon, alt = NULL, default = NA) {
  if (!is.null(params[[canon]])) return(params[[canon]])
  if (!is.null(alt) && !is.null(params[[alt]])) return(params[[alt]])
  default
}


#' Parse a Mathematica-format rate vector file (.ratevec)
#'
#' Expects content of the form:  ratevectorp = {val1, val2, ...};
#'
#' @param filepath  path to a .ratevec file
#' @return numeric vector of per-site rate multipliers
parse_ratevec <- function(filepath) {
  text <- paste(readLines(filepath, warn = FALSE), collapse = " ")
  # Extract everything between the outermost { }
  m <- regmatches(text, regexpr("\\{[^}]+\\}", text))
  if (length(m) == 0) stop("No rate vector found in file: ", filepath)
  inner  <- gsub("[{}]", "", m)
  values <- as.numeric(trimws(strsplit(inner, ",")[[1]]))
  if (any(is.na(values))) warning("NA values in rate vector: ", filepath)
  values
}


#' Resolve all GTR parameters from a parsed list into a canonical named list
#'
#' Returns a fully-resolved parameter set with defaults identical to those in
#' Template.nb.  Handles both naming conventions.  Per-taxon frequencies
#' piT1..piG4 default to 0.25 when absent (homogeneous case -> Bias = 0).
#'
#' @param params  named list from parse_params()
#' @return named list with canonical parameter names
resolve_params <- function(params) {
  gp <- function(canon, alt = NULL, default = NA)
    get_param(params, canon, alt, default)

  list(
    # GTR rate ratios (defaults from Template.nb: HKY-like rTC=rAG=3.52)
    rTCp = gp("rTCp", default = 3.52),
    rTAp = gp("rTAp", "rATp", default = 1),
    rTGp = gp("rTGp", default = 1),
    rCAp = gp("rCAp", "rACp", default = 1),
    rCGp = gp("rCGp", default = 1),
    rAGp = gp("rAGp", default = 3.52),

    # Pooled ("p") base frequencies
    piTp = gp("piTp", default = 0.25),
    piCp = gp("piCp", default = 0.25),
    piAp = gp("piAp", default = 0.25),
    piGp = gp("piGp", default = 0.25),

    # Per-taxon base frequencies (partitions 1-4, one per leaf branch)
    # Default to 0.25 when absent (homogeneous model -> true model = p model)
    piT1 = gp("piT1", default = 0.25), piC1 = gp("piC1", default = 0.25),
    piA1 = gp("piA1", default = 0.25), piG1 = gp("piG1", default = 0.25),

    piT2 = gp("piT2", default = 0.25), piC2 = gp("piC2", default = 0.25),
    piA2 = gp("piA2", default = 0.25), piG2 = gp("piG2", default = 0.25),

    piT3 = gp("piT3", default = 0.25), piC3 = gp("piC3", default = 0.25),
    piA3 = gp("piA3", default = 0.25), piG3 = gp("piG3", default = 0.25),

    piT4 = gp("piT4", default = 0.25), piC4 = gp("piC4", default = 0.25),
    piA4 = gp("piA4", default = 0.25), piG4 = gp("piG4", default = 0.25)
  )
}
