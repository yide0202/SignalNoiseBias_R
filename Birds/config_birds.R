# =============================================================================
# Birds Dataset Configuration
# (SignalNoiseBias project - Birds analysis)
#
# Avian 4-taxon tree branch lengths from Mathematica Template.nb:
#   Taxon order: Opisthocomus, Vultur, (paraphyletic Accipitridae / Falconidae),
#                (Owls / Coliiformes / etc.)
#   Pendant branches 1-4 (in substitutions/site) and one internal branch.
#
# Taxon lists for base frequency extraction (extract_model_params.R):
#   taxon1  = Opisthocomus hoazin
#   taxon2  = Vultur gryphus / Cathartes
#   taxon3  = Accipitridae / Falconidae / Sagittariidae / Pandionidae clade
#   taxon4  = Owls / Coliiformes / Rollers / Kingfishers / Woodpeckers / etc.
# =============================================================================

# Branch lengths for the 4-taxon Avian tree (from Template.nb)
BIRDS_INTERNODE <- c(0.2730417, 0.2697917, 0.2730417, 0.2697917, 0.0037500)
# Interpretation: pendant1, pendant2, pendant3, pendant4, internal

# Total number of loci in the Birds dataset (used for % tallies in summary plots)
BIRDS_N_LOCI <- 259L

# Candidate taxon names for base frequency extraction from FASTA headers
# (first partial match wins for each group)
BIRDS_TAXON1 <- c("I0369_848_Opisthocomidae_Opisthocomus_hoazin")

BIRDS_TAXON2 <- c(
  "I0202_1066_Cathartidae_Cathartes_burrovianus",
  "I0276_5411_Cathartidae_Vultur_gryphus"
)

BIRDS_TAXON3 <- c(
  "I0361_9545_Sagittariidae_Sagittarius_serpentarius",
  "I0450_81668_Pandionidae_Pandion_haliaetus",
  "I0385_9309_Accipitridae_Elanus_leucurus",
  "I0268_3790_Accipitridae_Accipiter_superciliosus",
  "I0185_86_Accipitridae_Buteo_jamaicensis"
)

BIRDS_TAXON4 <- c(
  "I0208_1208_Strigidae_Strix_varia",
  "I0452_88784_Tytonidae_Tyto_alba",
  "I0413_67124_Coliidae_Colius_indicus",
  "I0410_52764_Coliidae_Colius_colius",
  "I0367_449184_Leptosomidae_Leptosomus_discolor",
  "I0190_295_Trogonidae_Apaloderma_aequatoriale",
  "I0187_115_Trogonidae_Trogon_elegans",
  "I0199_955_Meropidae_Merops_muelleri",
  "I0364_384759_Brachypteraciidae_Atelornis_pittoides",
  "I0284_6031_Coraciidae_Coracias_cyanogaster",
  "I0234_1994_Todidae_Todus_mexicanus",
  "I0186_111_Momotidae_Momotus_lessonii",
  "I0272_5303_Alcedinidae_Chloroceryle_inda",
  "I0194_495_Alcedinidae_Alcedo_quadribrachys",
  "I0273_5315_Galbulidae_Galbula_dea",
  "I0274_5339_Bucconidae_Chelidoptera_tenebrosa",
  "I0267_3690_Bucconidae_Bucco_capensis",
  "I0191_344_Indicatoridae_Indicator_exilis",
  "I0213_1334_Picidae_Jynx_torquilla",
  "I0259_3344_Picidae_Picus_canus",
  "I0397_17790_Ramphastidae_Megalaima_chrysopogon",
  "I0195_522_Ramphastidae_Buccanodon_duchaillui",
  "I0266_3617_Ramphastidae_Capito_niger",
  "I0286_6061_Ramphastidae_Ramphastos_ambiguus",
  "I2828_3250_Bucerotidae_Bucorvus_leadbeateri",
  "I0198_937_Bucerotidae_Tockus_camurus",
  "I0392_15430_Phoeniculidae_Phoeniculus_purpureus",
  "I0233_1920_Upupidae_Upupa_epops"
)
