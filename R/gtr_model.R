# =============================================================================
# GTR Model Functions
# Translated from Mathematica Template.nb
# (SignalNoiseBias project)
#
# State order throughout: T=1, C=2, A=3, G=4
#
# Speed optimisation (compared to Birds/Percomorpha standalone versions):
#   precompute_eigen() + fast_P() allow the eigendecomposition to be done
#   once per Q matrix instead of once per (site x branch) combination.
#   For n sites and 6 distinct Q matrices this reduces eigen() calls from
#   10*n  down to  6  (Qp, Q0, Q1, Q2, Q3, Q4).
# =============================================================================


#' Build the GTR instantaneous rate matrix Q
#'
#' @param piT,piC,piA,piG  base/stationary frequencies (must sum to 1)
#' @param rTC  T<->C exchange rate (a)
#' @param rTA  T<->A exchange rate (b)
#' @param rTG  T<->G exchange rate (c), typically the reference = 1
#' @param rCA  C<->A exchange rate (d)  [same value as rAC in params files]
#' @param rCG  C<->G exchange rate (e)
#' @param rAG  A<->G exchange rate (f)
#' @return 4x4 rate matrix Q scaled to expected rate = 1 substitution/site
#'
#' Mathematica equivalent:
#'   mu <- (1/2) / (a*piT*piC + b*piT*piA + c*piT*piG + d*piC*piA + e*piC*piG + f*piA*piG)
#'   Q  <- mu * {{-a*piC-b*piA-c*piG, a*piC, b*piA, c*piG}, ...}
build_Q <- function(piT, piC, piA, piG, rTC, rTA, rTG, rCA, rCG, rAG) {
  a <- rTC;  b <- rTA;  c <- rTG
  d <- rCA;  e <- rCG;  f <- rAG

  # GTR normalisation: scale so that -sum_i pi_i * Q_ii = 1
  denom <- a*piT*piC + b*piT*piA + c*piT*piG +
           d*piC*piA + e*piC*piG + f*piA*piG
  mu <- 0.5 / denom

  # Q matrix (row = from-state, col = to-state; order T, C, A, G)
  Q <- mu * matrix(c(
    -a*piC - b*piA - c*piG,    a*piC,                 b*piA,               c*piG,
     a*piT,                   -a*piT - d*piA - e*piG,  d*piA,               e*piG,
     b*piT,                    d*piC,                 -b*piT - d*piC - f*piG, f*piG,
     c*piT,                    e*piC,                  f*piA,              -c*piT - e*piC - f*piA
  ), nrow = 4, byrow = TRUE)

  Q
}


#' Precompute eigendecomposition of Q for repeated use across many sites
#'
#' Call this once per Q matrix, then pass the result to fast_P() for each site.
#' This avoids redundant eigen() calls inside the main rate-class loop.
#'
#' @param Q  4x4 rate matrix from build_Q()
#' @return named list: tev (eigenvectors), itev (inverse), evals (eigenvalues)
precompute_eigen <- function(Q) {
  ev    <- eigen(Q)
  tev   <- ev$vectors
  evals <- ev$values
  itev  <- solve(tev)
  list(tev = tev, itev = itev, evals = evals)
}


#' Compute transition probability matrix from precomputed eigendecomposition
#'
#' Faster than transition_matrix() for batch use: no eigen() call here.
#'
#' @param eig          output from precompute_eigen()
#' @param lambda       site-specific rate multiplier (scalar)
#' @param branch_length  branch length in expected substitutions per site
#' @return 4x4 transition probability matrix (rows sum to 1)
fast_P <- function(eig, lambda, branch_length) {
  Re(eig$tev %*% diag(exp(eig$evals * lambda * branch_length)) %*% eig$itev)
}


#' Compute the transition probability matrix P(lambda * t) = exp(Q * lambda * t)
#'
#' Uses eigendecomposition, exactly mirroring the Mathematica expression:
#'   dev  = DiagonalMatrix[Eigenvalues[Q]]
#'   tev  = Transpose[Eigenvectors[Q]]
#'   itev = Inverse[tev]
#'   P    = tev . MatrixExp[dev * lambda * branch_length] . itev
#'
#' This single-call version is retained for convenience and backward compatibility.
#'
#' @param Q            4x4 rate matrix from build_Q()
#' @param lambda       site-specific rate multiplier (scalar)
#' @param branch_length  branch length (expected substitutions per site at rate 1)
#' @return 4x4 transition probability matrix (rows sum to 1)
transition_matrix <- function(Q, lambda, branch_length) {
  fast_P(precompute_eigen(Q), lambda, branch_length)
}


#' Verify basic properties of a GTR Q matrix (useful for testing)
#'
#' @param Q  4x4 rate matrix
#' @param pi stationary frequency vector c(piT, piC, piA, piG)
#' @return invisibly TRUE; prints diagnostics
verify_Q <- function(Q, pi = rep(0.25, 4)) {
  row_sums <- rowSums(Q)
  cat("Row sums (should be ~0):\n"); print(row_sums)

  # Detailed balance: pi_i * Q_ij = pi_j * Q_ji
  DB <- diag(pi) %*% Q
  DB_sym_err <- max(abs(DB - t(DB)))
  cat("Detailed balance symmetry error (should be ~0):", DB_sym_err, "\n")

  # Expected rate = 1
  exp_rate <- -sum(pi * diag(Q))
  cat("Expected substitution rate (should be ~1):", exp_rate, "\n")

  invisible(TRUE)
}
