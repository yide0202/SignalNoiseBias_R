# =============================================================================
# Percomorpha Dataset Configuration
# (SignalNoiseBias project - Percomorpha analysis)
#
# Percomorpha (teleost fish) 4-taxon tree branch lengths from Template.nb:
#   Taxon order: Kurtus gulliveri, Apogon lateralis,
#                Odontobutis obscura, Mogurnda adspersa
#   Pendant branches 1-4 (in substitutions/site) and one internal branch.
#
# Taxon lists for base frequency extraction (extract_model_params.R):
#   taxon1  = Kurtus gulliveri
#   taxon2  = Apogonidae representatives
#   taxon3  = Odontobutis obscura (Eleotridae)
#   taxon4  = Mogurnda / Gobiidae representatives
# =============================================================================

# Branch lengths for the 4-taxon Percomorpha tree (from Template.nb)
PERCOMORPHA_INTERNODE <- c(0.65, 0.61, 0.52, 0.52, 0.095)
# Interpretation: pendant1, pendant2, pendant3, pendant4, internal

# Total number of loci in the Percomorpha dataset (for % tallies)
PERCOMORPHA_N_LOCI <- NULL   # set to actual count after data discovery

# Candidate taxon names for base frequency extraction from FASTA headers
# (first partial match wins for each group)
PERCOMORPHA_TAXON1 <- c("kurtus_gulliveri")

PERCOMORPHA_TAXON2 <- c(
  "apogon_lateralis",
  "ostorhinchus_nigrofasciatus",
  "apogon_maculatus",
  "phaeoptyx_pigmentaria"
)

PERCOMORPHA_TAXON3 <- c("odontobutis_obscura")

PERCOMORPHA_TAXON4 <- c(
  "mogurnda_adspersa",
  "erotelis_smaragdus",
  "ophiocara_porocephala",
  "bathygobius_soporator",
  "valenciennea_strigata",
  "ptereleotris_evides",
  "gillichthys_seta",
  "evorthodus_minutus",
  "periophthalmus_barbarus"
)
