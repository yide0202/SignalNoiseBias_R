# SignalNoiseBias — Complete R Translation

Full R translation of the SignalNoiseBias Mathematica codebase
(<https://github.com/carolinafishes/SignalNoiseBias>), covering both
the Birds and Percomorpha datasets and integrating all utility scripts
from the original `/RCode` folder.

---

## Project Structure

```
SignalNoiseBias/
├── R/                          Core library (source these first)
│   ├── gtr_model.R             GTR Q matrix, eigendecomposition, transition matrices
│   ├── parse_data.R            .params.txt and .ratevec file parsers
│   ├── signal_noise_bias.R     Signal / Noise / Bias computation (optimised)
│   ├── batch_run.R             Batch driver: run all loci in a directory
│   ├── summary_plots.R         Summary and bias-locus plots (ggplot2)
│   ├── combine_ratevectors.R   Combine multiple .ratevec files into one
│   ├── extract_model_params.R  Extract GTR params from IQ-TREE .iqtree files
│   ├── get_base_freqs.R        Per-taxon base frequencies from concatenated FASTA
│   ├── plot_base_freqs.R       Faceted base-composition bar plots (ggplot2)
│   └── get_rate_vectors.R      Split IQ-TREE .mlrate into per-UCE .ratevec files
│
├── Birds/
│   ├── config_birds.R          Avian tree branch lengths + taxon name lists
│   └── run_birds.R             Run batch analysis for all Bird loci
│
├── Percomorpha/
│   ├── config_percomorpha.R    Percomorpha tree branch lengths + taxon name lists
│   └── run_percomorpha.R       Run batch analysis for all Percomorpha loci
│
├── data/
│   ├── Birds/
│   │   └── MathematicaInputs/  L*.fasta.params.txt + L*.fasta.ratevec  (from GitHub)
│   └── Percomorpha/
│       └── MathematicaInputs/  uce-*.fasta.params.txt + uce-*.ratevec  (from GitHub)
│
└── output/
    ├── Birds/                  Per-locus CSVs + summary_all_loci.csv
    └── Percomorpha/            Per-locus CSVs + summary_all_loci.csv
```

---

## Quick Start

### 1. Install dependencies

```r
install.packages(c("tidyverse", "stringr"))
# For FASTA-based utilities:
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install("Biostrings")
```

### 2. Place data files

Copy the Mathematica input data into the expected directories:

- **Birds**: all `L*.fasta.params.txt` and `L*.fasta.ratevec` files into
  `data/Birds/MathematicaInputs/`
- **Percomorpha**: all `uce-*.fasta.params.txt` and `uce-*.fasta.ratevec` files into
  `data/Percomorpha/MathematicaInputs/`

### 3. Run the analysis

```bash
# From the project root:
Rscript Birds/run_birds.R
Rscript Percomorpha/run_percomorpha.R
```

Results are written to `output/Birds/` and `output/Percomorpha/`.

### 4. Produce summary plots

```r
library(tidyverse)
source("R/summary_plots.R")

# Percent loci where Noise/Bias overwhelms Signal
plot_snb_summary("output/Birds", n_total = 259)

# Noise/Signal ratio distributions and per-locus bar chart
plot_bias_loci("output/Percomorpha", title_prefix = "Percomorpha")
```

---

## Analysis Design

### Mathematical model

The analysis computes three cumulative quantities across all sites of a locus:

| Quantity | Description |
|----------|-------------|
| **Signal** | Probability that sites support the correct phylogenetic grouping, discounted by the Poisson probability of no substitution on pendant branches |
| **Noise** | E\[max(Wrong1, Wrong2)\] — expected support for the best wrong topology under the "p" model (bivariate normal approximation) |
| **Bias** | True-model Wrong1 minus p-model Wrong1 — systematic shift caused by base-frequency heterogeneity |

### Two models

- **"p" model**: single pooled GTR Q matrix using `piTp..piGp`; same for all branches.
- **"true" model**: separate Q matrix per leaf branch using `piT1..piG4`; internal branch uses the average `piT0..piG0`.

When per-taxon frequencies are absent or all equal 0.25, the two models coincide and **Bias = 0** exactly.

### Tree topology

```
((Leaf1, Leaf2), (Leaf3, Leaf4))
```

Five branch lengths are specified in `internode`:

```
  Root ─── L1  (internode[1])
  Root ─── L2  (internode[2])
  Root ─── internode node  (internode[5], internal)
  internode node ─── L3  (internode[3])
  internode node ─── L4  (internode[4])
```

| Dataset | Pendants 1-4 | Internal |
|---------|-------------|----------|
| Birds | 0.2730417, 0.2697917, 0.2730417, 0.2697917 | 0.0037500 |
| Percomorpha | 0.65, 0.61, 0.52, 0.52 | 0.095 |

### Speed improvements (relative to standalone scripts)

- **Eigendecomposition precomputed once per Q matrix**: 6 `eigen()` calls total
  instead of `10 × n` calls (one per branch per site). For a 1000-site locus this
  reduces eigen calls from ~10 000 to 6.
- **Vectorised site-pattern computation**: the four nested for-loops over states are
  replaced by matrix multiplications. The algorithm is mathematically identical.

---

## Utility Scripts

| Script | Function | Equivalent GitHub file |
|--------|----------|----------------------|
| `R/combine_ratevectors.R` | Concatenate all .ratevec files | `CombineRateVectorsv2.R` |
| `R/extract_model_params.R` | Parse IQ-TREE output for GTR params | `extract_model_paramsBirds.r` + `extractmodelparamsFish.r` |
| `R/get_base_freqs.R` | Per-taxon base freqs from FASTA | `getBirdBaseFreqs.r` + `GetBaseFreqsPercomorpha.r` |
| `R/get_rate_vectors.R` | Split .mlrate → per-UCE .ratevec | `GetRateVectorsFishUCE.r` |
| `R/plot_base_freqs.R` | Faceted base-composition plot | `PlotBasefreqsFishes.r` |
| `R/summary_plots.R` | Locus-level Signal/Noise/Bias plots | `BirdSummary.r` + `FindBiasBirdLoci.r` + `FindBiasedPercomorphLoci.r` |

---

## File Format Reference

### `.fasta.params.txt`

```
rACp=0.5765;   # A<->C exchange rate  (= rCAp in Template.nb)
rAGp=5.9553;   # A<->G exchange rate
rATp=0.1534;   # A<->T exchange rate  (= rTAp)
rCGp=1.5734;   # C<->G exchange rate
rTCp=4.1543;   # T<->C exchange rate
rTGp=1;        # T<->G exchange rate  (reference = 1)
piAp=0.2451;   # Pooled A frequency
piCp=0.3243;
piGp=0.2226;
piTp=0.2080;
piT1=...;      # Per-taxon frequencies (absent = use 0.25 default)
...
piG4=...;
```

### `.fasta.ratevec`

```
ratevectorp = {lam_1, lam_2, ..., lam_n};
```

Per-site gamma rate multipliers from IQ-TREE, one value per alignment column.

---

## Citation

If you use this code, please cite the original paper and repository:

> GitHub: <https://github.com/carolinafishes/SignalNoiseBias>
