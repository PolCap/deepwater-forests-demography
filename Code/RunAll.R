# --------------------------------------------------------------------------------------- #
# - FILE NAME:   RunAll.R
# - DATE:        27/09/2026
# - DESCRIPTION: Runs the whole workflow, in order, from the project root. Each script
#                runs in its own, fresh R session (Rscript), exactly as if it were run on
#                its own. Options for a script are passed as named arguments, e.g.
#                run("Code/PopulationReconstruction.R", FR_FIT_TMAX = 2015).
#                See Code/README.md for what each script produces.
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

# Options

if (!exists("REFIT_MODELS")) REFIT_MODELS <- FALSE        # TRUE refits all brms models (hours)
if (!exists("KNIT_SUPPLEMENT")) KNIT_SUPPLEMENT <- TRUE   # knit the Supplementary Material (needs LaTeX)

# Function to run one script in a fresh R session

run <- function(file, ...) {
  args <- list(...)
  pre  <- vapply(names(args), function(n) paste0(n, " <- ", deparse(args[[n]])), "")
  expr <- paste(c(pre, sprintf("source(%s)", deparse(file))), collapse = "; ")
  message("\n==== ", file, " ====")
  status <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(expr)))
  if (status != 0) stop(file, " stopped with an error (see the messages above).")
  invisible(status)
}

# 1. Vital-rate models (hours; the fits are cached in Results/models/stan_cache)

if (REFIT_MODELS || !file.exists("Results/models/demographic_models.RData")) run("Code/VitalRateModels.R")

# 2. Size structure: Figure 1 and Tables S1-S3

run("Code/Figure1.R")

# 3. Vital rates (Figure 2), elasticities (Figure S1), stable stage and lambda (Figure 3)

run("Code/Figure2.R")
run("Code/Elasticities.R")
run("Code/Figure3.R")

# 4. Recruitment experiment (Figure 4, Tables S16-S17, Figures S4-S5)

run("Code/Figure4.R")

# 5. Forward projection of the 1994/1995 surveys (Figure S2)

run("Code/OutOfSampleValidation.R")

# 6. Interactions between species at 50 m (Table S14)

run("Code/SpeciesInteractions.R")

# 7. Reconstruction of stand history (Figure 5, Figure S6, Tables S18-S26)
#    7a. IPM survival-growth kernels on the reconstruction mesh (~15-45 min)

run("Code/ReconstructionKernels.R")

#    7b. main run -> Results/reconstruction/

run("Code/PopulationReconstruction.R")

#    7c. sensitivity with vital rates fitted up to 2015 -> Results/reconstruction_fit2015/
#        The brms models cover 2001-2011 only, so this run uses simple lm/glm kernels.

run("Code/PopulationReconstruction.R", FR_KERNEL = "simple", FR_FIT_TMAX = 2015,
    FR_OUT_SUFFIX = "_fit2015", FR_NBOOT = 0, FR_GAP_STEP = 2)

#    7d. Figure 5

run("Code/Figure5.R")

# 8. Supplementary Material (PDF; needs LaTeX, e.g. tinytex::install_tinytex())

if (KNIT_SUPPLEMENT)
  rmarkdown::render("Supplementary/supplementary_material.Rmd", envir = new.env())
