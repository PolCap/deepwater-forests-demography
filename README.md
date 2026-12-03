# Long-term population dynamics in deep-water Mediterranean macroalgal forests

Creative Commons Attribution Non Commercial 4.0 International

Data, code and results from: Sala E., Cebrian E., Garrabou J., Hereu B., Capdevila P., Diaz D., Mariani S., Navarro L., Weitzmann B., Zabala M., Ballesteros E. Long-term population dynamics in deep-water Mediterranean macroalgal forests.

## Repository layout

[*Code*](Code) - R scripts for the vital-rate models, the integral projection models (IPMs), the recruitment experiment, the reconstruction of stand history and the manuscript figures (separate script files for each figure). [*Code/RunAll.R*](Code/RunAll.R) runs the whole workflow.

[*Data*](Data) - raw data: annual census of tagged individuals at 27 m and 50 m (2001-2015), juveniles of the quadrats cleared at 27 m in 1994, fertility survey, recruitment experiment, and the digitised published size distributions. See [*Data/README.md*](Data/README.md).

[*Results*](Results) - manuscript figures and tables, the outputs of the stand-history reconstruction, and the numbers quoted in the Supplementary Material. Fitted models (`Results/models`) are too large to be hosted on github.

[*Supplementary*](Supplementary) - markdown document rendering the Supplementary Material.

## Reproducing the analyses

Open `deepwater_forests_demography.Rproj` (or set the working directory to this folder) and run:

```r
source("Code/RunAll.R")   # REFIT_MODELS <- TRUE first to refit the brms models (hours)
```

The vital-rate models are fitted with [brms](https://paul-buerkner.github.io/brms/) using the [cmdstanr](https://mc-stan.org/cmdstanr/) backend. Other packages: tidyverse, readxl, tidybayes, bayesplot, bayestestR, posterior, loo, rstan, rstanarm, patchwork, cowplot, ggridges, furrr, future, modelr. Knitting the Supplementary Material also needs knitr, kableExtra and a LaTeX installation (e.g. `tinytex::install_tinytex()`).
