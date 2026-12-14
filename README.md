# CoralCarb
An R package to calculate the carbonate parameters of coral calcifying fluid. 

[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://www.tidyverse.org/lifecycle/#experimental)
[![R-CMD-check](https://github.com/MJVergotti/CoralCarb_Rpackage/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/MJVergotti/CoralCarb_Rpackage/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/1073697133.svg)](https://doi.org/10.5281/zenodo.22146882)

## Overview
`CoralCarb` provides a set of functions based on published equations to facilitate coral researchers' workflows when calculating carbonate chemistry parameters within the coral calcifying fluid, using measured geochemical inputs (&delta;<sup>11</sup>B and B/Ca) and environmental inputs (temperature and salinity). 

As of **v0.2.0**, all functions support vectorized calculations directly from raw environmental and geochemical inputs (`TCel`, `Sal`, `d11B`, `BCa`)—making `CoralCarb` natively compatible with `dplyr::mutate()` pipelines without needing to pre-compute intermediate constants (`Kb`, `Btot`, `K1`, `K2`, `Ksp`).

## Installation
The `CoralCarb` package is currently available from GitHub. 
It can be installed by running the following code:
```r
# If you don't have remotes installed:
# install.packages("remotes")

# Install CoralCarb
remotes::install_github("MJVergotti/CoralCarb_Rpackage")
```

## Use
The main functions calculate the parameters of the coral upregulation system (pH<sub>cf</sub>, DIC<sub>cf</sub>, &Omega;<sub>cf</sub>). 
It can also apply species-specific calibration equations currently available in the literature to reconstruct pH<sub>sw</sub> from pH<sub>cf</sub>.
The package also includes a master function (`coralCF()`) that calculates all parameters of the calcifying fluid and pH<sub>sw</sub> reconstructions in a single step from raw geochemical data (&delta;<sup>11</sup>B and B/Ca) and environmental data (temperature and salinity) for a given coral species.

### Example 1: Reconstruct pH<sub>sw</sub> and calculate single-sample parameters
```r
# Load the package
library(CoralCarb)

# 1. Calculate pHsw from the pHcf obtained from Cladocora caespitosa:
# Delta_pH_Cladocora = 4.7974 - 0.521*pHsw; with Delta_pH = pHcf - pHsw (Trotter et al. 2011)
estimated_pHcf <- 8.7
pHsw_Cladocora <- pHsw_coral(pHcf = estimated_pHcf, species = "Cladocora caespitosa")
print(pHsw_Cladocora) 

# 2. Calculate pHsw directly from raw inputs for Porites sp.:
# Delta_pH_Porites = 5.96 - 0.68*pHsw; with Delta_pH = pHcf - pHsw (Krief et al. 2010)
pHsw_Porites <- pHsw_coral(TCel = 25, Sal = 35, d11B = 24.43, species = "Porites sp.")
print(pHsw_Porites)

# 3. Run complete calculation for a single sample
results <- coralCF(
  TCel = 25, 
  Sal = 35, 
  d11B = 24.43, 
  BCa = 664.8, 
  species = "Cladocora caespitosa"
)

# View summary of key calcifying fluid and reconstructed parameters
results[, c("pHcf", "pHsw", "borate_cf", "carbonate_cf", "DICcf", "arg_sat_cf")]
```

### Example 2: Batch processing a dataset with `dplyr::mutate()`
All individual functions—as well as `coralCF()`—can be used directly inside a `tidyverse` pipeline:

```r
library(dplyr)
library(CoralCarb)

# Example experimental dataset
coral_data <- data.frame(
  sample_id = c("S1", "S2", "S3"),
  temp      = c(24.5, 25.0, 26.2),
  Sal       = c(35.0, 35.2, 35.5),
  d11B      = c(24.10, 24.43, 25.05),
  BCa       = c(650.2, 664.8, 672.1)
)

# Option A: Calculate individual parameters directly from raw columns
coral_data %>%
  mutate(
    pHcf   = pHcf(TCel = temp, Sal = Sal, d11B = d11B),
    pHsw   = pHsw_coral(TCel = temp, Sal = Sal, d11B = d11B, species = "Cladocora caespitosa"),
    DICcf  = DICcf(TCel = temp, Sal = Sal, d11B = d11B, BCa = BCa),
    Omega  = arg_sat_cf(TCel = temp, Sal = Sal, d11B = d11B, BCa = BCa)
  )

# Option B: Unpack all 14 calculated parameters at once using coralCF()
coral_full <- coral_data %>%
  mutate(
    coralCF(
      TCel           = temp,
      Sal            = Sal,
      d11B           = d11B,
      BCa            = BCa,
      species        = "Cladocora caespitosa",
      include_inputs = FALSE
    )
  )
```

## Citation
If you use **CoralCarb** in your research, please cite it as follows:

```r
citation("CoralCarb")
```

## Comments and support
Feel free to provide feedback!

- **Bugs/Issues:** Please report any bugs or suggest enhancements on the [Issue Tracker](https://github.com/MJVergotti/CoralCarb_Rpackage/issues).
- **Contact:** For questions, contact the package maintainer: <mj.vergotti@gmail.com>