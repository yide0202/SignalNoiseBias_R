# =============================================================================
# Signal / Noise / Bias Computation
# Translated from Mathematica Template.nb
# (SignalNoiseBias project)
#
# Tree topology: ((Leaf1, Leaf2), (Leaf3, Leaf4))
# Branch numbering matches internode[] in Mathematica:
#   internode[1] -> pendant to Leaf1  (from root)
#   internode[2] -> pendant to Leaf2  (from root)
#   internode[3] -> pendant to Leaf3  (from internode node)
#   internode[4] -> pendant to Leaf4  (from internode node)
#   internode[5] -> internal branch   (root -> internode node)
#
# State order: T=1, C=2, A=3, G=4
#
# Speed improvement over standalone Birds/Percomorpha versions:
#   - Eigendecompositions are precomputed once per Q matrix.
#   - Site-pattern probabilities are computed with fully vectorised matrix
#     operations instead of 4-nested for-loops.
#   These changes reduce the number of eigen() calls from O(10*n) to 6 and
#   eliminate all explicit for-loops inside the inner loop.
#   The algorithm and the mathematical results are identical.
# =============================================================================

# NOTE: source R/gtr_model.R before this file.


#' Compute site-pattern probabilities for one site (vectorised)
#'
#' This is the fast replacement for the nested quaternary for-loop in
#' Template.nb.  Results are numerically identical to the loop version.
#'
#' Mathematical derivation of the vectorised formulas:
#'
#'   Let P12 = P1 * P2  (element-wise),  P34 = P3 * P4  (element-wise)
#'
#'   sigIN = 1 - sum_i Freq[i] * P0[i,i]
#'
#'   diag_val = sum_i Freq[i] * sum_k (P1*P2)[i,k] * (P0 %*% P34)[i,k]
#'              (same diagonal correction applies to all three patterns)
#'
#'   Correct = sum_i Freq[i] * rowSums(P12)[i] * (P0 %*% rowSums(P34))[i]
#'             - diag_val
#'
#'   Wrong1  = sum_i Freq[i] * rowSums(P0 * (P1 %*% t(P3)) * (P2 %*% t(P4)))[i]
#'             - diag_val
#'
#'   Wrong2  = sum_i Freq[i] * rowSums(P0 * (P1 %*% t(P4)) * (P2 %*% t(P3)))[i]
#'             - diag_val
#'
#' @param Freq  root frequency vector c(piT, piC, piA, piG)
#' @param P0    4x4 transition matrix for internal branch (root -> internode)
#' @param P1    4x4 transition matrix for branch to Leaf1 (from root)
#' @param P2    4x4 transition matrix for branch to Leaf2 (from root)
#' @param P3    4x4 transition matrix for branch to Leaf3 (from internode)
#' @param P4    4x4 transition matrix for branch to Leaf4 (from internode)
#' @return named numeric vector: Correct, Wrong1, Wrong2, sigIN
compute_site_patterns <- function(Freq, P0, P1, P2, P3, P4) {
  # sigIN: probability of substitution on the internal branch
  sigIN <- 1.0 - sum(Freq * diag(P0))

  # Shared element-wise products
  P12 <- P1 * P2   # 4x4: P1[i,k] * P2[i,k]
  P34 <- P3 * P4   # 4x4: P3[j,k] * P4[j,k]

  # Shared diagonal correction (identical for Correct, Wrong1, Wrong2):
  #   sum over (orig, lc) of same-state paths on both clade groups
  diag_val <- sum(Freq * rowSums(P12 * (P0 %*% P34)))

  # Correct: Leaf1=Leaf2=lc1, Leaf3=Leaf4=lc2 (lc1 != lc2)
  clade_A   <- rowSums(P12)                 # sum_lc P1[i,lc]*P2[i,lc],  length 4
  clade_B   <- rowSums(P34)                 # sum_lc P3[j,lc]*P4[j,lc],  length 4
  Correct   <- sum(Freq * clade_A * as.vector(P0 %*% clade_B)) - diag_val

  # Wrong1: Leaf1=Leaf3=lc1, Leaf2=Leaf4=lc2 (lc1 != lc2)
  A13 <- P1 %*% t(P3)   # A13[i,j] = sum_lc P1[i,lc]*P3[j,lc]
  B24 <- P2 %*% t(P4)   # B24[i,j] = sum_lc P2[i,lc]*P4[j,lc]
  Wrong1 <- sum(Freq * rowSums(P0 * A13 * B24)) - diag_val

  # Wrong2: Leaf1=Leaf4=lc1, Leaf2=Leaf3=lc2 (lc1 != lc2)
  A14 <- P1 %*% t(P4)   # A14[i,j] = sum_lc P1[i,lc]*P4[j,lc]
  B23 <- P2 %*% t(P3)   # B23[i,j] = sum_lc P2[i,lc]*P3[j,lc]
  Wrong2 <- sum(Freq * rowSums(P0 * A14 * B23)) - diag_val

  c(Correct = Correct, Wrong1 = Wrong1, Wrong2 = Wrong2, sigIN = sigIN)
}


#' Run the full Signal / Noise / Bias analysis for one locus
#'
#' Closely follows the main For-loop in Template.nb, accumulating cumulative
#' sums as each rate class is added (in input order).
#'
#' Two models are computed in parallel:
#'   "p" model  : single pooled Q matrix (piTp..piGp), same for all branches
#'   "true" model: per-taxon Q matrices  (piT1..piG4), different per leaf;
#'                 internal branch uses averaged frequencies piT0..piG0
#'
#' Eigendecompositions are precomputed once (outside the site loop) so that
#' each iteration only performs matrix multiplications via fast_P().
#'
#' @param ratevectorp  numeric vector of per-site rate multipliers (length n)
#' @param params       resolved parameter list from resolve_params()
#' @param internode    numeric vector of 5 branch lengths
#'                     (pendant1, pendant2, pendant3, pendant4, internal)
#' @return data.frame with columns MuValueSignal, MuValueNoise, MuValueBias
#'         (cumulative values, one row per site, matching Mathematica output)
run_snb_analysis <- function(ratevectorp, params, internode) {
  # -------------------------------------------------------------------------
  # Unpack parameters
  # -------------------------------------------------------------------------
  rTCp <- params$rTCp;  rTAp <- params$rTAp;  rTGp <- params$rTGp
  rCAp <- params$rCAp;  rCGp <- params$rCGp;  rAGp <- params$rAGp

  piTp <- params$piTp;  piCp <- params$piCp
  piAp <- params$piAp;  piGp <- params$piGp

  piT1 <- params$piT1;  piC1 <- params$piC1
  piA1 <- params$piA1;  piG1 <- params$piG1
  piT2 <- params$piT2;  piC2 <- params$piC2
  piA2 <- params$piA2;  piG2 <- params$piG2
  piT3 <- params$piT3;  piC3 <- params$piC3
  piA3 <- params$piA3;  piG3 <- params$piG3
  piT4 <- params$piT4;  piC4 <- params$piC4
  piA4 <- params$piA4;  piG4 <- params$piG4

  # Averaged root frequencies across the 4 partitions (partition 0)
  piT0 <- (piT1 + piT2 + piT3 + piT4) / 4
  piC0 <- (piC1 + piC2 + piC3 + piC4) / 4
  piA0 <- (piA1 + piA2 + piA3 + piA4) / 4
  piG0 <- 1 - piT0 - piC0 - piA0

  Freqp <- c(piTp, piCp, piAp, piGp)   # "p" model root frequencies
  Freq0 <- c(piT0, piC0, piA0, piG0)   # "true" model root frequencies

  # -------------------------------------------------------------------------
  # Build Q matrices (once)
  # "p" model: single Q for all branches (pooled frequencies)
  # "true" model: one Q per branch (taxon-specific frequencies, same rates)
  # -------------------------------------------------------------------------
  Qp <- build_Q(piTp, piCp, piAp, piGp, rTCp, rTAp, rTGp, rCAp, rCGp, rAGp)
  Q0 <- build_Q(piT0, piC0, piA0, piG0, rTCp, rTAp, rTGp, rCAp, rCGp, rAGp)
  Q1 <- build_Q(piT1, piC1, piA1, piG1, rTCp, rTAp, rTGp, rCAp, rCGp, rAGp)
  Q2 <- build_Q(piT2, piC2, piA2, piG2, rTCp, rTAp, rTGp, rCAp, rCGp, rAGp)
  Q3 <- build_Q(piT3, piC3, piA3, piG3, rTCp, rTAp, rTGp, rCAp, rCGp, rAGp)
  Q4 <- build_Q(piT4, piC4, piA4, piG4, rTCp, rTAp, rTGp, rCAp, rCGp, rAGp)

  # -------------------------------------------------------------------------
  # Precompute eigendecompositions (6 calls total, regardless of n)
  # -------------------------------------------------------------------------
  eigp <- precompute_eigen(Qp)
  eig0 <- precompute_eigen(Q0)
  eig1 <- precompute_eigen(Q1)
  eig2 <- precompute_eigen(Q2)
  eig3 <- precompute_eigen(Q3)
  eig4 <- precompute_eigen(Q4)

  sum_pendant <- sum(internode[1:4])

  # -------------------------------------------------------------------------
  # Initialise cumulative accumulators (Mathematica variable names preserved)
  # -------------------------------------------------------------------------
  n           <- length(ratevectorp)
  ePIsum      <- 0.0    # cumulative SIGNAL (true model)
  eX1sum      <- 0.0    # cumulative X1 (true model wrong-1)
  eX1sump     <- 0.0    # cumulative X1p  ("p" model wrong-1)
  eX2sump     <- 0.0    # cumulative X2p
  eX3sump     <- 0.0    # cumulative X3p  (noise-in-correct, "p" model)
  eX1sqsump   <- 0.0    # cumulative X1p^2
  eX2sqsump   <- 0.0    # cumulative X2p^2
  eX3sqsump   <- 0.0    # cumulative X3p^2
  eX1X3sump   <- 0.0    # cumulative X1p * X3p
  eX2X3sump   <- 0.0    # cumulative X2p * X3p
  eX1X2sump   <- 0.0    # cumulative X1p * X2p

  MuValueSignal <- numeric(n)
  MuValueNoise  <- numeric(n)
  MuValueBias   <- numeric(n)

  # -------------------------------------------------------------------------
  # Main loop over rate classes  (j = site index)
  # fast_P() uses precomputed eigen -- no redundant eigen() calls inside loop
  # -------------------------------------------------------------------------
  for (j in seq_len(n)) {
    lam <- ratevectorp[j]

    # ---- "p" model: single eigendecomposition, same lambda for all 5 branches ----
    P0p <- fast_P(eigp, lam, internode[5])
    P1p <- fast_P(eigp, lam, internode[1])
    P2p <- fast_P(eigp, lam, internode[2])
    P3p <- fast_P(eigp, lam, internode[3])
    P4p <- fast_P(eigp, lam, internode[4])

    pat_p  <- compute_site_patterns(Freqp, P0p, P1p, P2p, P3p, P4p)
    Yp_j   <- pat_p["Correct"]
    X1p_j  <- pat_p["Wrong1"]
    X2p_j  <- pat_p["Wrong2"]
    SIGp_j <- pat_p["sigIN"]

    # SIGNAL_p = exp(-lambda * sum(pendant lengths)) * sigIN_p
    SIGNALp_j <- exp(-lam * sum_pendant) * SIGp_j
    X3p_j     <- Yp_j - SIGNALp_j        # "noise in correct grouping" (p model)

    # ---- "true" model: separate precomputed eigen per branch ----
    P0t <- fast_P(eig0, lam, internode[5])
    P1t <- fast_P(eig1, lam, internode[1])
    P2t <- fast_P(eig2, lam, internode[2])
    P3t <- fast_P(eig3, lam, internode[3])
    P4t <- fast_P(eig4, lam, internode[4])

    pat_t  <- compute_site_patterns(Freq0, P0t, P1t, P2t, P3t, P4t)
    X1_j   <- pat_t["Wrong1"]
    SIG_j  <- pat_t["sigIN"]

    SIGNAL_j <- exp(-lam * sum_pendant) * SIG_j

    # ---- Accumulate ----
    ePIsum    <- ePIsum  + SIGNAL_j
    eX1sum    <- eX1sum  + X1_j

    eX1sump   <- eX1sump   + X1p_j
    eX2sump   <- eX2sump   + X2p_j
    eX3sump   <- eX3sump   + X3p_j

    eX1sqsump <- eX1sqsump + X1p_j * X1p_j
    eX2sqsump <- eX2sqsump + X2p_j * X2p_j
    eX3sqsump <- eX3sqsump + X3p_j * X3p_j

    eX1X3sump <- eX1X3sump + X1p_j * X3p_j
    eX2X3sump <- eX2X3sump + X2p_j * X3p_j
    eX1X2sump <- eX1X2sump + X1p_j * X2p_j

    # ---- Noise: E[max(X1p, X2p)] via bivariate normal approximation ----
    # Mathematica: mu1p = eX1sump - eX3sump;  mu2p = eX2sump - eX3sump
    mu1p <- eX1sump - eX3sump
    mu2p <- eX2sump - eX3sump

    var1p <- eX1sump + eX3sump - eX1sqsump - eX3sqsump + 2 * eX1X3sump
    var2p <- eX2sump + eX3sump - eX2sqsump - eX3sqsump + 2 * eX2X3sump
    vard  <- eX1sump + eX2sump - eX1sqsump - eX2sqsump + 2 * eX1X2sump

    theta_p <- sqrt(max(0.0, vard))   # std dev of (X1p - X2p)

    # moment1p = E[max(Z1, Z2)] where Z1 - Z2 ~ N(mu1p - mu2p, theta_p^2)
    # Formula: mu1p * Phi(z) + mu2p * Phi(-z) + theta_p * phi(z)
    if (theta_p > 1e-15) {
      z        <- (mu1p - mu2p) / theta_p
      moment1p <- mu1p * pnorm(z) + mu2p * pnorm(-z) + theta_p * dnorm(z)
    } else {
      moment1p <- max(mu1p, mu2p)   # degenerate case: X1p ≈ X2p everywhere
    }

    # ---- Store cumulative results ----
    MuValueSignal[j] <- ePIsum
    MuValueNoise[j]  <- moment1p
    MuValueBias[j]   <- eX1sum - eX1sump   # true-model wrong-1 minus p-model wrong-1
  }

  data.frame(
    MuValueSignal = MuValueSignal,
    MuValueNoise  = MuValueNoise,
    MuValueBias   = MuValueBias
  )
}
