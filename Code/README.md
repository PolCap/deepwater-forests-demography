# Code

All scripts are run from the project root (the folder containing `deepwater_forests_demography.Rproj`). [*RunAll.R*](RunAll.R) runs the whole workflow in order, each script in its own fresh R session.

## Recommended code workflow and script overview

1.  [*VitalRateModels.R*](VitalRateModels.R) - from the tagged-individual censuses (2001-2011 transitions), the juveniles of the quadrats cleared at 27 m and the fertility survey, fit the Bayesian vital-rate models: growth, breakage (*G. montagnei*), adult survival with a fixed ceiling, recruit survival (Beta-Binomial), probability of being reproductive, recruits per adult and recruit size. Takes hours; fits are cached in `Results/models/stan_cache`.

2.  [*Figure1.R*](Figure1.R) - generate Figure 1: size structure of the three populations (1994/1995 published surveys and 2001-2011 census), and the size-structure statistics (Kendall trends, Wilcoxon tests between populations, Kolmogorov-Smirnov tests against the published surveys; Tables S1-S3).

3.  [*Figure2.R*](Figure2.R) - generate Figure 2: fitted vital rates (growth, survival, breakage), and the vital-rate numbers quoted in the Results.

4.  [*Elasticities.R*](Elasticities.R) - elasticity of the population growth rate to survival, growth and reproduction (Figure S1, Table S12).

5.  [*Figure3.R*](Figure3.R) - generate Figure 3: current versus stable-stage size distribution, time to converge on it, and the population growth rate (Table S11).

6.  [*Figure4.R*](Figure4.R) - generate Figure 4: recruitment experiment, zero-inflated negative binomial model and pairwise treatment contrasts (Tables S16-S17, Figures S4-S5).

7.  [*OutOfSampleValidation.R*](OutOfSampleValidation.R) - forward projection of the 1994/1995 size structures with the fitted kernels, compared with the observed 2001 and 2005 structures (Figure S2).

8.  [*SpeciesInteractions.R*](SpeciesInteractions.R) - test whether conspecific and heterospecific neighbours affect growth or survival at 50 m (Table S14).

9.  [*ReconstructionKernels.R*](ReconstructionKernels.R) - survival-growth kernels of the IPMs on the mesh of the stand-history reconstruction.

10. [*PopulationReconstruction.R*](PopulationReconstruction.R) - reconstruction of the history of the three stands: alternative recruitment histories fitted to all size distributions at once, validation on the cleared quadrats, uncertainty replicates (Figure S6, Tables S18-S26). Run a second time with `FR_KERNEL = "simple"` and `FR_FIT_TMAX = 2015` for the sensitivity analysis with vital rates fitted up to 2015 (see [*RunAll.R*](RunAll.R)).

11. [*Figure5.R*](Figure5.R) - generate Figure 5: support for each stand history and the dates it implies.

12. [*RunAll.R*](RunAll.R) - runs scripts 1-11 in order and knits the [*Supplementary Material*](../Supplementary/supplementary_material.Rmd).

## Supporting functions

The [utilities folder](utils) contains supporting functions used in the primary workflow scripts:

-   [*ipm_fn.R*](utils/ipm_fn.R) - IPM kernel builders (one posterior draw, posterior mean of many draws, kernel libraries for stochastic projections).
-   [*setup_ipm.R*](utils/setup_ipm.R) - loads the fitted models and defines the population registry shared by the scripts that build kernels.
-   [*reconstruction_fn.R*](utils/reconstruction_fn.R) - functions for the reconstruction of stand history.
