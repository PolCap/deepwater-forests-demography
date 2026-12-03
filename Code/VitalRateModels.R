# --------------------------------------------------------------------------------------- #
# - FILE NAME:   VitalRateModels.R
# - DATE:        19/03/2021 (last modified 27/09/2026)
# - DESCRIPTION: Code to fit the Bayesian vital-rate models of the three populations
#                (Gongolaria montagnei at 27 m and 50 m, Ericaria zosteroides at 50 m):
#                growth, breakage, survival (adults, with a fixed ceiling), recruit
#                survival (Beta-Binomial), probability of being reproductive, recruits
#                per adult and recruit size.
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

rm(list=ls(all=TRUE)) #remove everything

# Libraries

library(ggplot2) 
library(cowplot)
library(tidyverse)
library(tidybayes)
library(brms)
library(bayesplot)
library(bayestestR)
library(rstan)
library(rstanarm)
library(readxl)  

#Personal theme for ggplot

theme_set(theme_minimal()) 

# Functions to prepare the census data

# A missing size is filled forward ONLY between two sightings of the same
# individual. last_seen = last census in which the individual was measured (as
# size at t or as sizeNext at t+1). Rows after last_seen get size = NA and
# therefore drop out of every subset below (all of them filter on !is.na(size)).
# gap = TRUE marks an interval t -> t+1 in which the individual was missed at
# t+1 but measured later (used when coding survival).
GAP_AS_DEATH <- FALSE   # TRUE = count missed-then-found individuals as dead
fill_between_sightings <- function(df) {
  df |>
    mutate(yr_ = as.numeric(year), yrNext_ = as.numeric(yearNext)) |>
    arrange(individual_ID, yr_) |>
    group_by(individual_ID) |>
    mutate(last_seen = suppressWarnings(max(c(yr_[!is.na(size)],
                                              yrNext_[!is.na(sizeNext)])))) |>
    tidyr::fill(size, .direction = "down") |>
    mutate(size = ifelse(yr_ > last_seen, NA_real_, size),
           gap  = is.na(sizeNext) & yr_ < last_seen) |>
    ungroup() |>
    select(-yr_, -yrNext_)
}
# Survival indicator: 1 = seen at t+1; 0 = last sighting at t (death or lost
# tag); NA = no size at t, or missed at t+1 but seen later.
code_survival <- function(size, sizeNext, gap) {
  dplyr::case_when(is.na(size)                  ~ NA_real_,
                   !is.na(sizeNext)             ~ 1,
                   gap & !GAP_AS_DEATH          ~ NA_real_,
                   TRUE                         ~ 0)
}

# Load the data

dades <- read.csv("Data/census_50m_2001_2015.csv")

# Let's have a look at the data

head(dades)

# We are going to change the first column name

colnames(dades)[1] <- "Num"

# Training window: 2001–2011 (size at t) / 2002–2012 (size at t+1)
# Years 2013–2015 are withheld for out-of-sample validation.
# The last fitted transition is therefore 2011-2012.
# -----------------------------------------------------------------

dades1 <- dades  |>
  # unique individual ID: sheet row + Num + Marca + Rectangle (Num+Marca+Rectangle alone is not unique)
  mutate(individual_ID = paste0("50m_r", dplyr::row_number(), "_", Num, Marca, Rectangle)) |>
  gather(year, size, c(X2001:X2011)) |>          # t = 2001–2011
  select(-c(X2012, X2013, X2014, X2015)) |>      # drop residual year cols
  mutate(size = as.numeric(size),
         year = gsub("X", "", year))

dades2 <- dades |>
  mutate(individual_ID = paste0("50m_r", dplyr::row_number(), "_", Num, Marca, Rectangle)) |>
  gather(yearNext, sizeNext, c(X2002:X2012)) |>  # t+1 = 2002–2012
  select(-c(X2001, X2013, X2014, X2015)) |>      # drop residual year cols
  mutate(sizeNext = as.numeric(sizeNext),
         yearNext = gsub("X", "", yearNext))

# Join them 

(dades_long <- cbind(dades1, dades2[, c("sizeNext", "yearNext")]))

# Fill sizes of individuals that were missed in one census and found later

dades_long <- fill_between_sightings(dades_long)

# Identify recruits

dades_long <- dades_long |>
  group_by(individual_ID) |>
  mutate( first_year = min(as.numeric(year)[!is.na(size)]),
    recruit = (as.numeric(year) == first_year)) |>
  ungroup()

# Now that we have the data in the correct format let's estimate some parameters

# Growth #######################################################################

# Subset each species

spinosa_long <- dades_long |>
  filter(Sp%in%c("spinosa"))

zosteroides_long <- dades_long |>
  filter(Sp%in%c("zosteroides"))

# Section 2: Growth Models #####################################################

#Set modelling parameters

iter   <- 4000   # iterations per chain
thin   <- 1      # no thinning
warmup <- 1000   # warm-up iterations per chain

# ---- Model caching ----------------------------------------------------------
# brms will check whether the model, data, and prior have changed since the
# ---- Model caching ----------------------------------------------------------
# brms checks whether the model, data and priors have changed since the last
# run. If nothing changed it loads the fit from the .rds file, skipping MCMC.
# Set REFIT_CACHE = "always" to force a full re-fit.
REFIT_CACHE <- "on_change"        # change to "always" to force re-fit of all models
CACHE_DIR   <- "Results/models/stan_cache"
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)
cache <- function(name) file.path(CACHE_DIR, name)

priors <-  c(prior(normal(0, 10), "b"),
              prior(normal(0, 1e6), "Intercept"))
# No prior is set on the group-level (random-effect) standard deviations, which
# keep the brms default, half-Student-t(3, 0, 2.5).

# Helper — automated WAIC-based model selection ################################

# select_best_brm(fits)
# Accepts a named list of already-fitted brmsfit objects, computes WAIC for
# each, prints a sorted comparison table to the console, and returns the
# model with the lowest (best) WAIC. Replaces the pattern of calling
# compare_ic() manually and then assigning the winner by eye.

select_best_brm <- function(fits) {
  stopifnot(is.list(fits), length(fits) >= 1, !is.null(names(fits)))

  # Compute WAIC for every candidate
  waics <- lapply(fits, waic)

  # Extract point estimate (ELPD WAIC on the deviance scale)
  waic_vals <- sapply(waics, function(w) w$estimates["waic", "Estimate"])
  waic_se   <- sapply(waics, function(w) w$estimates["waic", "SE"])

  # Print a tidy comparison table, sorted from best to worst
  ord <- order(waic_vals)
  cat("\n=== Model comparison by WAIC ===\n")
  cat(sprintf("  %-20s  %8s  %8s\n", "Model", "WAIC", "SE"))
  cat(strrep("-", 42), "\n")
  for (i in ord) {
    cat(sprintf("  %-20s  %8.1f  %8.1f%s\n",
                names(fits)[i], waic_vals[i], waic_se[i],
                if (i == ord[1]) "  <-- best" else ""))
  }
  cat(strrep("=", 42), "\n\n")

  # Identify and return the winner
  best_name <- names(waic_vals)[ord[1]]
  cat("Selected model:", best_name,
      "(WAIC =", round(waic_vals[best_name], 1), ")\n\n")
  fits[[best_name]]
}

# Spinosa — pre-processing before any model fitting ----------------------------

# Add polynomial terms and survival indicator upfront so all subsets below are
# consistent regardless of where in the script they are referenced.

spinosa_long <- spinosa_long |>
  mutate(size2 = size^2,
         depth = "50m",           # depth label for shared cross-population models
         # Survival indicator (used by both survival and breakage models)
         surv  = code_survival(size, sizeNext, gap),
         # Breakage indicator: an observed size decrease between t and t+1.
         # Only defined when both size and sizeNext are available; otherwise NA.
         # These events are distinct from mortality (surv == 0) and reflect
         # physical breakage / partial detachment of the thallus.
         break_event = case_when(
           !is.na(size) & !is.na(sizeNext) & sizeNext < size ~ 1L,
           !is.na(size) & !is.na(sizeNext)                   ~ 0L,
           TRUE ~ NA_integer_
         ))

# Define the recruit threshold (cm) — also used in the survival section below
recruit_threshold_sp <- 4

# Convenience subsets used across growth, survival, and breakage sections
# spinosa_obs     : all adult rows with observed transitions (alive-alive only)
# spinosa_no_break: adult alive-alive transitions with no size decrease (normal growth)
# spinosa_break   : adult alive-alive transitions that show size decrease (breakage)
spinosa_obs <- spinosa_long |>
  filter(!is.na(size), !is.na(sizeNext), size >= recruit_threshold_sp)

spinosa_no_break <- spinosa_obs |> filter(break_event == 0)
spinosa_break    <- spinosa_obs |> filter(break_event == 1)

# For survival modelling we need ALL adult rows including deaths (sizeNext = NA).
# spinosa_adults differs from spinosa_obs: it retains rows where the individual
# died that year (sizeNext = NA, surv = 0), which the Bernoulli model requires
# to estimate the probability of survival correctly.
spinosa_adults <- spinosa_long |>
  filter(!is.na(size), !is.na(surv), size >= recruit_threshold_sp)

# Growth models fitted on NON-BREAKAGE transitions only (spinosa_no_break).
# Breakage events are excluded because they reflect a distinct physical process
# (partial detachment / thallus loss) rather than somatic growth. Fitting on
# the full dataset would inflate variance and bias mean growth downwards,
# especially at large sizes. The contribution of breakage to size change is
# handled separately by mbreak_sp + mgrowth_sp_break below.

# Linear (heteroskedastic: residual SD increases with size)
ml1_sp <- brm(bf(sizeNext ~ size + (1|individual_ID) + (1|year),
                 sigma ~ size),
              iter = iter, thin = thin, warmup = warmup,
              prior = priors,
              control = list(adapt_delta = .975, max_treedepth = 20),
              data = spinosa_no_break,
              family = gaussian(),
              cores = 8, backend = "cmdstanr",
              file = cache("ml1_sp"), file_refit = REFIT_CACHE)

# Quadratic
ml2_sp <- brm(sizeNext ~ size + size2 + (1|individual_ID) + (1|year),
              iter = iter, thin = thin, warmup = warmup,
              prior = priors,
              control = list(adapt_delta = .975, max_treedepth = 20),
              data = spinosa_no_break,
              family = gaussian(),
              cores = 8, backend = "cmdstanr",
              file = cache("ml2_sp"), file_refit = REFIT_CACHE)

# Automated WAIC-based selection — best model assigned directly
mgrowth_sp <- select_best_brm(list(
  linear_heterosk = ml1_sp,
  quadratic       = ml2_sp))

# Zosteroides ----------------------------------------------------------------------

# Recruit threshold defined here (before growth models) so that the growth
# data filter below is consistent with the survival and Beta-Binomial sections.
recruit_threshold_z <- 4

zosteroides_long <- zosteroides_long |>
  mutate(size2 = size^2,
         surv  = code_survival(size, sizeNext, gap))

# Growth data filter — mirrors the spinosa treatment:
# adults only  (size >= recruit_threshold_z)
# complete transitions (both size and sizeNext observed, i.e. alive-alive)
# Zosteroides has no dedicated breakage model, so size-decrease events are kept
# in the growth data (the growth kernel will absorb sub-diagonal mass naturally).
zosteroides_obs <- zosteroides_long |>
  filter(!is.na(size), !is.na(sizeNext), size >= recruit_threshold_z)

# Linear (heteroskedastic)
ml1_z <- brm(bf(sizeNext ~ size + (1|individual_ID) + (1|year),
                sigma ~ size),
              iter = iter, thin = thin, warmup = warmup,
              prior = priors,
              data = zosteroides_obs,
              family = gaussian(),
              cores = 8, backend = "cmdstanr",
              file = cache("ml1_z"), file_refit = REFIT_CACHE)

# Quadratic
ml2_z <- brm(sizeNext ~ size + size2 + (1|individual_ID) + (1|year),
              iter = iter, thin = thin, warmup = warmup,
              prior = priors,
              data = zosteroides_obs,
              family = gaussian(),
              cores = 8, backend = "cmdstanr",
              file = cache("ml2_z"), file_refit = REFIT_CACHE)

# Automated WAIC-based selection
mgrowth_z <- select_best_brm(list(
  linear_heterosk = ml1_z,
  quadratic       = ml2_z))

# Plot it

# define the range of sizes we'd like to feed into `fitted()`
nd <- tibble(size = seq(from = min(zosteroides_long$size, na.rm = T), 
                        to = max(zosteroides_long$size, na.rm = T), 
                        length.out = 100))

# now use `fitted()` to get the model-implied trajectories
f <- 
  fitted(mgrowth_z, newdata = nd,re_formula = NA) |>
  as_tibble() |>
  # tack the `nd` data onto the `fitted()` results
  bind_cols(nd)

# plot

ggplot(data = f, 
       aes(x = size, y = Estimate)) +
  geom_smooth(aes(ymin = Q2.5, ymax = Q97.5),
              stat = "identity",
              fill = "firebrick", color = "firebrick4", alpha = 1/5, size = 1/4) +
  geom_point(data = zosteroides_long, 
             aes(y = sizeNext), 
             size = 2, color = "firebrick4") +
  ylab("sizeNext")+
  coord_cartesian(xlim = range(zosteroides_long$size, na.rm = T), 
                  ylim = range(zosteroides_long$sizeNext, na.rm = T)) +
  theme(panel.grid = element_blank())                   


# Survival #####################################################################

# Spinosa ----------------------------------------------------------------------
# Note: surv, break_event, recruit_threshold_sp, spinosa_adults, and the
# spinosa_obs/no_break/break subsets are all computed in the pre-processing
# block above (before the growth models) so they are available everywhere.

# For survival modelling, we also need the recruit-only subset:
spinosa_recruits_surv <- spinosa_long |>
  filter(!is.na(size), size < recruit_threshold_sp, !is.na(surv))

# Augment recruit survival with the cleared-quadrat juveniles ------------------
# The 50m census contains very few recruit-stage (size < 4 cm) transitions.
# The juvenile time series of the six quadrats cleared at 27 m in June 1994
# (surveyed 1999-2005) provides additional consecutive year-to-year
# transitions where size_t < 4 cm. They are pooled with the census because
# both track individually tagged individuals in the Scandola reserve and apply
# the same size threshold.

joves_raw <- read_excel("Data/cleared_quadrats_27m_1999_2015.xls",sheet = "C. spinosa joves 2015" )
names(joves_raw) <- as.character(names(joves_raw))   # ensure character col names

# The joves file contains four species: spinosa, zosteroides, funkii, jabukae.
# Only spinosa and zosteroides are present in the main census datasets.
# the zosteroides survival section below (joves_raw stays in scope).
# the zosteroides survival section below (joves_raw stays in scope).
joves_sp <- joves_raw |> filter(Especie == "spinosa")

# Build all consecutive year-to-year transitions from the joves time series
joves_year_cols <- c("1999", "2000", "2001", "2002", "2003", "2004", "2005")

joves_trans <- do.call(rbind, lapply(
  seq_along(joves_year_cols[-length(joves_year_cols)]),
  function(i) {
    yr_t  <- joves_year_cols[i]
    yr_t1 <- joves_year_cols[i + 1]
    data.frame(
      size     = as.numeric(joves_sp[[yr_t]]),
      sizeNext = as.numeric(joves_sp[[yr_t1]]),
      year     = as.integer(joves_year_cols[i]),
      stringsAsFactors = FALSE
    )
  }
)) |> filter(!is.na(size))  # must be observed at t to count as a transition

joves_trans$surv <- as.integer(!is.na(joves_trans$sizeNext))

# Isolate joves recruit transitions (size < threshold at t)
joves_recruits <- joves_trans |> filter(size < recruit_threshold_sp)

joves_n_recruit_obs  <- nrow(joves_recruits)
joves_n_recruit_surv <- sum(joves_recruits$surv, na.rm = TRUE)

# Discrete recruit survival: Beta-Binomial approach
# -------------------------------------------------------
# We treat recruit survival as a discrete Bernoulli parameter with a conjugate
# Beta(1,1) (uniform, non-informative) prior updated with all observed recruit
# transitions: the census PLUS the cleared-quadrat juveniles. The resulting
# posterior Beta(alpha, beta) is passed to the IPM functions
# (Code/utils/ipm_fn.R), where one draw per kernel replaces the continuous
# model prediction for all mesh points below the recruit threshold.
n_recruit_obs  <- nrow(spinosa_recruits_surv) + joves_n_recruit_obs
n_recruit_surv <- sum(spinosa_recruits_surv$surv, na.rm = TRUE) + joves_n_recruit_surv

# Store as a named list consumed by the kernel builders (Code/utils/ipm_fn.R)
# Fields:
#   n_obs, n_surv  — raw counts (for reporting)
#   alpha, beta    — Beta posterior parameters
#   mean           — posterior mean survival probability
#   threshold      — size (cm) below which this discrete estimate applies
recruit_surv_sp <- list(
  n_obs  = n_recruit_obs,
  n_surv = n_recruit_surv,
  alpha  = 1 + n_recruit_surv,          # uniform prior: Beta(1,1) -> Beta(1+k, 1+n-k)
  beta   = 1 + (n_recruit_obs - n_recruit_surv),
  mean   = (1 + n_recruit_surv) / (2 + n_recruit_obs),
  threshold = recruit_threshold_sp
)

# Breakage #####################################################################

# Spinosa ----------------------------------------------------------------------
# Large C. spinosa thalli are increasingly susceptible to physical breakage
# (wave action, hydrodynamic drag, herbivory). In the data, this appears as an
# observed size decrease between t and t+1 — 21% of adult transitions. Two
# models capture this process:
#
#   mbreak_sp        : Bernoulli — P(breakage | size, year)
#                      Expected to increase with size (logistic curve).
#   mgrowth_sp_break : Gaussian  — expected size AFTER breakage given current size.
#                      Fitted on the spinosa_break subset (sizeNext < size).
#
# In the IPM kernel these are combined as a mixture:
#   G(z'|z) = p_break(z) * G_break(z'|z) + (1 - p_break(z)) * G_grow(z'|z)
# so that larger individuals contribute disproportionately to the sub-diagonal
# (shrinkage) part of the growth kernel.

# Breakage probability: logistic regression on adult observed transitions
mbreak_sp <- brm(break_event ~ size + (1|individual_ID) + (1|year),
                 iter = iter, thin = thin, warmup = warmup,
                 prior = priors,
                 control = list(adapt_delta = .975, max_treedepth = 20),
                 data = spinosa_obs,
                 family = bernoulli(),
                 cores = 8, backend = "cmdstanr",
                 file = cache("mbreak_sp"), file_refit = REFIT_CACHE)

plot(conditional_effects(mbreak_sp))

# Post-breakage growth: linear model on breakage transitions only.
# A simple homoskedastic model is used because breakage magnitude is driven
# more by the type of disturbance event than by baseline individual size.
mgrowth_sp_break <- brm(bf(sizeNext ~ size + (1|individual_ID) + (1|year)),
                        iter = iter, thin = thin, warmup = warmup,
                        prior = priors,
                        data = spinosa_break,
                        family = gaussian(),
                        cores = 8, backend = "cmdstanr",
                        file = cache("mgrowth_sp_break"), file_refit = REFIT_CACHE)

plot(conditional_effects(mgrowth_sp_break))

# Quick diagnostic: compare predicted vs observed post-breakage size
nd_brk <- tibble(size = seq(from = min(spinosa_break$size, na.rm = TRUE),
                             to   = max(spinosa_break$size, na.rm = TRUE),
                             length.out = 80))

f_brk <- fitted(mgrowth_sp_break, newdata = nd_brk, re_formula = NA) |>
  as_tibble() |>
  bind_cols(nd_brk)

ggplot(f_brk, aes(x = size, y = Estimate)) +
  geom_smooth(aes(ymin = Q2.5, ymax = Q97.5), stat = "identity",
              fill = "steelblue", color = "steelblue4", alpha = 0.3, linewidth = 0.5) +
  geom_point(data = spinosa_break, aes(y = sizeNext), color = "steelblue4", size = 2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  labs(x = "Size at t (cm)", y = "Size at t+1 after breakage (cm)",
       title = "Post-breakage size — C. spinosa") +
  theme(panel.grid = element_blank())

# Zosteroides ----------------------------------------------------------------------

# recruit_threshold_z and surv are already defined in the growth section above.

# Subsets: recruits (for Beta-Binomial), adults (for continuous survival model)
zosteroides_recruits_surv <- zosteroides_long |>
  filter(!is.na(size), size < recruit_threshold_z, !is.na(surv))

zosteroides_adults <- zosteroides_long |>
  filter(!is.na(size), !is.na(surv), size >= recruit_threshold_z)

# Zosteroides joves recruit transitions ----------------------------------------
# Extract year-to-year transitions for zosteroides from the cleared-quadrat juveniles.
# joves_raw is already loaded; joves_year_cols defined in the spinosa section.
joves_z <- joves_raw |> filter(Especie == "zosteroides")

joves_trans_z <- do.call(rbind, lapply(
  seq_along(joves_year_cols[-length(joves_year_cols)]),
  function(i) {
    yr_t  <- joves_year_cols[i]
    yr_t1 <- joves_year_cols[i + 1]
    data.frame(
      size     = as.numeric(joves_z[[yr_t]]),
      sizeNext = as.numeric(joves_z[[yr_t1]]),
      year     = as.integer(joves_year_cols[i]),
      stringsAsFactors = FALSE
    )
  }
)) |> filter(!is.na(size))

joves_trans_z$surv <- as.integer(!is.na(joves_trans_z$sizeNext))

joves_recruits_z      <- joves_trans_z |> filter(size < recruit_threshold_z)
joves_n_recruit_obs_z  <- nrow(joves_recruits_z)
joves_n_recruit_surv_z <- sum(joves_recruits_z$surv, na.rm = TRUE)

# Beta-Binomial recruit survival for zosteroides (census + joves) --------------
# Mirrors the spinosa approach: uniform Beta(1,1) prior updated with all
# observed recruit-stage transitions from both the 50m census and the joves
# dataset.
n_recruit_obs_z  <- nrow(zosteroides_recruits_surv) + joves_n_recruit_obs_z
n_recruit_surv_z <- sum(zosteroides_recruits_surv$surv, na.rm = TRUE) + joves_n_recruit_surv_z


recruit_surv_z <- list(
  n_obs  = n_recruit_obs_z,
  n_surv = n_recruit_surv_z,
  alpha  = 1 + n_recruit_surv_z,
  beta   = 1 + (n_recruit_obs_z - n_recruit_surv_z),
  mean   = (1 + n_recruit_surv_z) / (2 + n_recruit_obs_z),
  threshold = recruit_threshold_z
)

# Survival model fitted on ADULTS ONLY (size >= recruit_threshold_z),
# CEILING-CAPPED at CEILING_VALUE_Z: almost no deaths of large individuals were
# recorded, so an unconstrained model lets survival approach 1 and implies
# implausibly long lifespans.
CEILING_VALUE_Z <- 0.99

bf_msurv_z <- bf(
  as.formula(paste0("surv ~ ", CEILING_VALUE_Z, " * inv_logit(eta)")),
  eta ~ size + (1 | year),
  nl = TRUE
)

msurv_z <- brm(
  bf_msurv_z,
  data   = zosteroides_adults,
  family = bernoulli(link = "identity"),
  prior  = prior(normal(0, 10), nlpar = "eta"),  # sd class: brms default
  iter = iter, warmup = warmup, thin = thin,
  control = list(adapt_delta = .975, max_treedepth = 20),
  cores = 8, backend = "cmdstanr",
  file = cache("msurv_z_ceiling099"), file_refit = REFIT_CACHE)

cat(sprintf("\nZosteroides survival model (msurv_z), ceiling fixed at %.3f:\n", CEILING_VALUE_Z))
print(fixef(msurv_z)[, c("Estimate", "Q2.5", "Q97.5")])

# Plot: adult continuous model (>= threshold) + discrete recruit estimate
nd_z <- tibble(size = seq(from = recruit_threshold_z,
                          to   = max(zosteroides_long$size, na.rm = TRUE),
                          length.out = 100),
               size2 = size^2)

f <- fitted(msurv_z, newdata = nd_z, re_formula = NA) |>
  as_tibble() |>
  bind_cols(nd_z)

ggplot(data = f, aes(x = size, y = Estimate)) +
  geom_smooth(aes(ymin = Q2.5, ymax = Q97.5),
              stat = "identity",
              fill = "firebrick", color = "firebrick4", alpha = 1/5, size = 1/4) +
  geom_pointrange(data = tibble(
    size = recruit_threshold_z / 2,
    y    = recruit_surv_z$mean,
    ymin = qbeta(0.025, recruit_surv_z$alpha, recruit_surv_z$beta),
    ymax = qbeta(0.975, recruit_surv_z$alpha, recruit_surv_z$beta)
  ), aes(x = size, y = y, ymin = ymin, ymax = ymax),
  color = "steelblue", size = 1) +
  geom_vline(xintercept = recruit_threshold_z, linetype = "dashed",
             color = "grey50", linewidth = 0.5) +
  geom_point(data = zosteroides_long |> filter(!is.na(surv)),
             aes(y = surv), size = 2, color = "firebrick4") +
  ylab("Survival") +
  coord_cartesian(xlim = range(zosteroides_long$size, na.rm = TRUE),
                  ylim = c(0, 1)) +
  theme(panel.grid = element_blank())

# Fertility ####################################################################

fert <- read.csv("Data/fertility_ezosteroides.csv")

# We change the names in the dataset

fert <- fert |> mutate(size=Mida,
                        Year=Poblacio,
                        size2=size^2,
                        size3=size^3)


# Logistic regression

mfert1 <- brm(F ~ size + (1|Year),
             iter = iter, thin = thin, warmup = warmup,
             prior= priors,
             control = list(adapt_delta = .975, max_treedepth = 20),
             data = fert,
             family = bernoulli(),
             cores = 8, backend = "cmdstanr",
             file = cache("mfert1"), file_refit = REFIT_CACHE)

mfert2 <- brm(F ~ size + size2 + (1|Year),
              iter = iter, thin = thin, warmup = warmup,
              prior= priors,
              control = list(adapt_delta = .975, max_treedepth = 20),
              data = fert,
              family = bernoulli(),
              cores = 8, backend = "cmdstanr",
              file = cache("mfert2"), file_refit = REFIT_CACHE)

mfert3 <- brm(F ~ size + size2+size3+ (1|Year),
              iter = iter, thin = thin, warmup = warmup,
              prior= priors,
              control = list(adapt_delta = .975, max_treedepth = 20),
              data = fert,
              family = bernoulli(),
              cores = 8, backend = "cmdstanr",
              file = cache("mfert3"), file_refit = REFIT_CACHE)

# Plot them

plot(conditional_effects(mfert1))
plot(conditional_effects(mfert2))
plot(conditional_effects(mfert3))

# Automated WAIC-based selection
mfert <- select_best_brm(list(
  linear    = mfert1,
  quadratic = mfert2,
  cubic     = mfert3))

# Recruits per adult ###########################################################

# We consider all individuals below 4 cm as recruits

spinosa_long <- spinosa_long |> 
  mutate(stage=ifelse(size<4, "Recruits", "Adult"))

# Count number of recruits per adult

adult <- spinosa_long |> 
  group_by(year, stage) |> 
  drop_na(stage) |> 
  summarise(n=n()) |> 
  filter(stage=="Adult")

recruits <- spinosa_long |> 
  group_by(year, stage) |> 
  drop_na(stage) |> 
  summarise(n=n()) |> 
  filter(stage=="Recruits")

rec_ad <- adult |> 
  left_join(recruits, by=c("year"="year")) |> 
  mutate(n.y=replace_na(n.y, 0)) |> 
  group_by(year) |> 
  mutate(rec_ad=n.y/n.x)

fec_dist <- rec_ad |>
  summarise(mean = mean(rec_ad), sd = sd(rec_ad))

# Zosteroides ------------------------------------------------------------------

# Stage classification uses recruit_threshold_z (4 cm), consistent with the
# Beta-Binomial recruit survival estimate and the IPM kernel override threshold.
zosteroides_long <- zosteroides_long |>
  mutate(stage = ifelse(size < recruit_threshold_z, "Recruits", "Adult"))

# Count number of recruits per adult

adult <- zosteroides_long |> 
  group_by(year, stage) |> 
  drop_na(stage) |> 
  summarise(n=n()) |> 
  filter(stage=="Adult")

recruits <- zosteroides_long |> 
  group_by(year, stage) |> 
  drop_na(stage) |> 
  summarise(n=n()) |> 
  filter(stage=="Recruits")

rec_ad_z <- adult |> 
  left_join(recruits, by=c("year"="year")) |> 
  mutate(n.y=replace_na(n.y, 0)) |> 
  group_by(year) |> 
  mutate(rec_ad=n.y/n.x)

fec_dist_z <- rec_ad_z |>
  summarise(mean = mean(rec_ad), sd = sd(rec_ad))


# Size distribution of the recruits ############################################

# Spinosa ----------------------------------------------------------------------

recruits_size <- spinosa_long |> 
  filter(stage=="Recruits") |> 
  summarise(mean=mean(size),
            sd=sd(size))
# Zosteroides ------------------------------------------------------------------

recruits_size_z <- zosteroides_long |> 
  filter(stage=="Recruits") |> 
  summarise(mean=mean(size),
            sd=0.1)

# C. spinosa 27m ###############################################################
# A second C. spinosa population monitored at 27 m depth in Scandola (Corsica).
# The 27m site is deeper and may experience different hydrodynamic disturbance
# and light regimes than the 50m site. All vital-rate models are fitted
# independently on the 27m data, except survival, which is fitted jointly with
# the 50m population (depth as a covariate; see below). Fertility (mfert) and the
# recruit size distribution (recruits_size) are SHARED with the 50m population:
# the fertility curve comes from E. zosteroides data and recruit size is assumed
# invariant with depth.

# ---- 27m data loading and reshaping ------------------------------------------

dades_27m <- read_excel("Data/census_27m_2001_2015.xlsx")
names(dades_27m) <- as.character(names(dades_27m))   # ensure character col names

# Rename year columns to add "X" prefix (matches existing pipeline convention).
# The Excel file stores year headers as "2001.0", "2002.0", ... (a common
# artefact when the sheet was originally created from Python/pandas), so we
# match against the ".0"-suffixed names and strip them in the same step.
yr_cols_27m_raw <- paste0(2001:2015, ".0")   # actual names in the file
names(dades_27m)[names(dades_27m) %in% yr_cols_27m_raw] <- paste0("X", 2001:2015)

# The 27m sheet contains three types of rows:
#   "spinosa"  — 177 C. spinosa individuals (the target)
#   "S.t"      —   8 individuals of a different species (likely C. tamariscifolia
#                  or Sargassum sp.) that share the same transect; excluded here.
#   NA (Espècie) — empty Excel rows used as separators; excluded.
# Note: no C. zosteroides individuals are present in the 27m dataset.
dades_27m <- dades_27m |>
  filter(`Espècie` == "spinosa") |>  # keep ONLY C. spinosa; drops S.t and empty rows
  rename(Num = `Nº`, Rectangle = Quadrat)

# Apply the same training window: t = 2001–2011, t+1 = 2002–2012
# Years 2013–2015 are withheld for out-of-sample validation.
dades1_27m <- dades_27m |>
  # unique individual ID: sheet row + Num + Marca + Rectangle
  mutate(individual_ID = paste0("27m_r", dplyr::row_number(), "_", Num, Marca, Rectangle)) |>
  gather(year, size, c(X2001:X2011)) |>
  select(-c(X2012, X2013, X2014, X2015)) |>
  mutate(size = as.numeric(size), year = gsub("X", "", year))

dades2_27m <- dades_27m |>
  mutate(individual_ID = paste0("27m_r", dplyr::row_number(), "_", Num, Marca, Rectangle)) |>
  gather(yearNext, sizeNext, c(X2002:X2012)) |>
  select(-c(X2001, X2013, X2014, X2015)) |>
  mutate(sizeNext = as.numeric(sizeNext), yearNext = gsub("X", "", yearNext))

spinosa27_long <- cbind(dades1_27m, dades2_27m[, c("sizeNext", "yearNext")])

# Fill sizes of individuals that were missed in one census and found later
spinosa27_long <- fill_between_sightings(spinosa27_long)

# Identify recruits (first year observed)
spinosa27_long <- spinosa27_long |>
  group_by(individual_ID) |>
  mutate(first_year = min(as.numeric(year)[!is.na(size)]),
         recruit    = (as.numeric(year) == first_year)) |>
  ungroup()

# ---- 27m pre-processing (mirrors 50m spinosa) --------------------------------

spinosa27_long <- spinosa27_long |>
  mutate(size2 = size^2,
         size3 = size^3,
         depth = "27m",           # depth label for shared cross-population models
         surv  = code_survival(size, sizeNext, gap),
         break_event = case_when(
           !is.na(size) & !is.na(sizeNext) & sizeNext < size ~ 1L,
           !is.na(size) & !is.na(sizeNext)                   ~ 0L,
           TRUE ~ NA_integer_
         ))

# Same recruit threshold as 50m spinosa
recruit_threshold_sp27 <- 4

spinosa27_obs      <- spinosa27_long |>
  filter(!is.na(size), !is.na(sizeNext), size >= recruit_threshold_sp27)
spinosa27_no_break <- spinosa27_obs |> filter(break_event == 0)
spinosa27_break    <- spinosa27_obs |> filter(break_event == 1)
spinosa27_adults   <- spinosa27_long |>
  filter(!is.na(size), !is.na(surv), size >= recruit_threshold_sp27)

cat("27m transitions (adults):  total =", nrow(spinosa27_obs),
    "  no-break =", nrow(spinosa27_no_break),
    "  break =",    nrow(spinosa27_break), "\n")

# ---- 27m growth model ---------------------------------------------------------
# The 27m growth model (mgrowth_sp27) is fitted below, after the shared
# survival data are assembled.

# ---- 27m recruit survival (Beta-Binomial) ------------------------------------
# Augmented with the cleared-quadrat juveniles (same pooling as 50m spinosa above).

spinosa27_recruits_surv <- spinosa27_long |>
  filter(!is.na(size), size < recruit_threshold_sp27, !is.na(surv))

n_recruit_obs_27m  <- nrow(spinosa27_recruits_surv) + joves_n_recruit_obs
n_recruit_surv_27m <- sum(spinosa27_recruits_surv$surv, na.rm = TRUE) + joves_n_recruit_surv

cat("27m recruit survival (census + joves): ",
    n_recruit_surv_27m, "/", n_recruit_obs_27m,
    " = ", round(n_recruit_surv_27m / max(n_recruit_obs_27m, 1), 3), "\n")

recruit_surv_sp27 <- list(
  n_obs  = n_recruit_obs_27m,
  n_surv = n_recruit_surv_27m,
  alpha  = 1 + n_recruit_surv_27m,
  beta   = 1 + (n_recruit_obs_27m - n_recruit_surv_27m),
  mean   = (1 + n_recruit_surv_27m) / (2 + n_recruit_obs_27m),
  threshold = recruit_threshold_sp27
)

cat("27m recruit posterior: Beta(", recruit_surv_sp27$alpha, ",",
    recruit_surv_sp27$beta, ") -> mean =", round(recruit_surv_sp27$mean, 3), "\n")

# ---- 27m survival model -------------------------------------------------------
# Adult survival at 27m comes from the shared survival model (msurv_sp), fitted
# on the combined 50m + 27m data below.

# ---- 27m breakage models -----------------------------------------------------
# Same structure as 50m spinosa: logistic probability of breakage, then
# a separate Gaussian model for the post-breakage size.

mbreak_sp27 <- brm(break_event ~ size + (1|individual_ID) + (1|year),
                   iter = iter, thin = thin, warmup = warmup,
                   prior = priors,
                   control = list(adapt_delta = .975, max_treedepth = 20),
                   data = spinosa27_obs,
                   family = bernoulli(),
                   cores = 8, backend = "cmdstanr",
                   file = cache("mbreak_sp27"), file_refit = REFIT_CACHE)

plot(conditional_effects(mbreak_sp27))

# Post-breakage growth: fitted on 27m breakage events only
mgrowth_sp27_break <- brm(bf(sizeNext ~ size + (1|individual_ID) + (1|year)),
                           iter = iter, thin = thin, warmup = warmup,
                           prior = priors,
                           data = spinosa27_break,
                           family = gaussian(),
                           cores = 8, backend = "cmdstanr",
                           file = cache("mgrowth_sp27_break"), file_refit = REFIT_CACHE)

plot(conditional_effects(mgrowth_sp27_break))

# ---- 27m recruits per adult --------------------------------------------------
# Used to scale the fertility kernel in the IPM for the 27m population.

spinosa27_long <- spinosa27_long |>
  mutate(stage = ifelse(size < 4, "Recruits", "Adult"))

adult_27m <- spinosa27_long |>
  group_by(year, stage) |>
  drop_na(stage) |>
  summarise(n = n()) |>
  filter(stage == "Adult")

recruits_27m <- spinosa27_long |>
  group_by(year, stage) |>
  drop_na(stage) |>
  summarise(n = n()) |>
  filter(stage == "Recruits")

rec_ad_sp27 <- adult_27m |>
  left_join(recruits_27m, by = c("year" = "year")) |>
  mutate(n.y = replace_na(n.y, 0)) |>
  group_by(year) |>
  mutate(rec_ad = n.y / n.x)

fec_dist_sp27 <- rec_ad_sp27 |>
  summarise(mean = mean(rec_ad), sd = sd(rec_ad))

# Size distribution of 27m recruits (shared with 50m spinosa)
recruits_size_sp27 <- recruits_size   # shared from 50m spinosa

# ============================================================
# SHARED C. spinosa SURVIVAL MODEL (both depths); GROWTH IS POPULATION-SPECIFIC
# ============================================================
# Survival is estimated jointly from the 50m and 27m C. spinosa datasets,
# with `depth` as a fixed-effect covariate. This pools mortality information
# across depths, preventing the near-zero mortality signal at 27m from
# producing unrealistically high survival predictions for that population.
# Depth-specific survival predictions are recovered at prediction time by
# conditioning on depth = "50m" or depth = "27m" via the `depth` argument of
# the kernel builders in Code/utils/ipm_fn.R.
#
# Growth is NOT pooled across depths: mgrowth_sp (50m) is fitted above on
# spinosa_no_break only, and mgrowth_sp27 (below) only on 27m data.

# Combined dataset for survival only — depth is already set in each long
# dataset (see above). The 50m data come from a CSV (Num stored as integer)
# and the 27m data from Excel (Num stored as character), so ID columns are
# coerced to character before binding to avoid type-mismatch errors in
# bind_rows().
align_id_types <- function(df) {
  df |> mutate(across(any_of(c("Num", "Marca", "Rectangle")), as.character))
}

spinosa_adults_both <- bind_rows(
  align_id_types(spinosa_adults),
  align_id_types(spinosa27_adults)
) |> mutate(depth = factor(depth, levels = c("50m", "27m")))

cat("Combined survival data: n =", nrow(spinosa_adults_both),
    "  (50m:", sum(spinosa_adults_both$depth == "50m"),
    "  27m:", sum(spinosa_adults_both$depth == "27m"), ")\n")

# ---- 27m-specific growth model with slope-constraining prior -----------------
# Large individuals are scarce at 27 m, so the size slope of the growth model
# is given an informative prior, Normal(0.78, 0.05), centred on a slope that
# implies a growth equilibrium z* = alpha / (1 - beta) within the 27m size
# range. The posterior slope is reported in the Supplementary Material (S3.3).

priors_grow27 <- c(
  prior(normal(0.78, 0.05), class = "b", coef = "size"),  # z* = α/(1-β) ≤ U_sp27
  prior(normal(0, 10),      class = "b"),                  # all other b coefficients
  prior(normal(0, 1e6),     class = "Intercept")
  # No prior on the group-level SDs: brms default half-Student-t(3,0,2.5).
)

mgrowth_sp27 <- brm(
  bf(sizeNext ~ size + (1|individual_ID) + (1|year), sigma ~ size),
  iter = iter, thin = thin, warmup = warmup,
  prior = priors_grow27,
  control = list(adapt_delta = .975, max_treedepth = 20),
  data = spinosa27_no_break,
  family = gaussian(),
  cores = 8, backend = "cmdstanr",
  file = cache("mgrowth_sp27"), file_refit = REFIT_CACHE)

plot(conditional_effects(mgrowth_sp27))
cat("\n27m growth model (mgrowth_sp27):\n")
print(fixef(mgrowth_sp27)[, c("Estimate", "Q2.5", "Q97.5")])

# Sanity check: growth equilibrium should be within the 27m domain
b_27m    <- fixef(mgrowth_sp27)["size", "Estimate"]
a_27m    <- fixef(mgrowth_sp27)["Intercept", "Estimate"]
equil_27 <- a_27m / (1 - b_27m)
cat(sprintf("  Growth equilibrium (posterior mean): %.1f cm  (U_sp27 ≈ %.1f cm)\n",
            equil_27,
            quantile(spinosa27_long$size, 0.99, na.rm = TRUE)))

# ---- Shared survival model: CEILING-CAPPED ------------------------------------
# The 2001-2011 census contains almost no recorded deaths of large C. spinosa
# individuals at either depth, so an unconstrained logistic model saturates
# survival at a value indistinguishable from 1 and implies lifespans of
# centuries. Survival is therefore modelled as CEILING_VALUE * inv_logit(eta),
# with the ceiling fixed at 0.985 (0.99 for E. zosteroides, above). The cache
# file keeps its historical name ("msurv_sp_ceiling099") so that existing fits
# are reused; the ceiling actually fitted is CEILING_VALUE.
CEILING_VALUE <- 0.985

bf_msurv_sp <- bf(
  as.formula(paste0("surv ~ ", CEILING_VALUE, " * inv_logit(eta)")),
  eta ~ size + depth + (1 | year),
  nl = TRUE
)

msurv_sp <- brm(
  bf_msurv_sp,
  data   = spinosa_adults_both,
  family = bernoulli(link = "identity"),
  prior  = prior(normal(0, 10), nlpar = "eta"),  # sd class: brms default
  iter = iter, warmup = warmup, thin = thin,
  control = list(adapt_delta = .975, max_treedepth = 20),
  cores = 8, backend = "cmdstanr",
  file = cache("msurv_sp_ceiling099"), file_refit = REFIT_CACHE)

cat("\n50m growth model (mgrowth_sp):\n")
print(fixef(mgrowth_sp)[, c("Estimate", "Q2.5", "Q97.5")])
cat(sprintf("\nShared survival model (msurv_sp), ceiling fixed at %.2f:\n", CEILING_VALUE))
print(fixef(msurv_sp)[, c("Estimate", "Q2.5", "Q97.5")])

# ---- Survival-model sanity check ---------------------------------------------
# Adapted for the nonlinear ceiling formulation: fixef() names for a nl-brms
# model are prefixed with the non-linear parameter name ("eta_..."), and
# posterior_epred() already returns predictions on the probability scale
# (CEILING_VALUE * inv_logit(eta)) -- NOT the logit scale -- so, unlike the
# old unconstrained model, no extra plogis() should be applied here.
#  (a) depth27m contrast is plausible (< ~3 logit units, on the eta scale)
#  (b) 50m survival at a typical adult size is not pathologically low
{
  surv_coefs <- fixef(msurv_sp)
  depth_contrast <- surv_coefs["eta_depth27m", "Estimate"]
  cat(sprintf(
    "\n  Survival model depth contrast (eta_depth27m): %.3f logit units\n",
    depth_contrast))
  if (abs(depth_contrast) > 3)
    warning("eta_depth27m contrast > 3 logit units — possible separation; check prior.")

  size_grid_check <- seq(5, 30, by = 5)
  nd_50m <- data.frame(size  = size_grid_check,
                       size2 = size_grid_check^2,
                       depth = factor("50m", levels = c("50m", "27m")))
  nd_27m <- nd_50m; nd_27m$depth <- factor("27m", levels = c("50m", "27m"))
  surv_50 <- posterior_epred(msurv_sp, newdata = nd_50m,
                             re_formula = NA, allow_new_levels = TRUE,
                             ndraws = 500)
  surv_27 <- posterior_epred(msurv_sp, newdata = nd_27m,
                             re_formula = NA, allow_new_levels = TRUE,
                             ndraws = 500)
  cat("\n  Survival predictions (posterior mean, ceiling-capped scale) at selected sizes:\n")
  cat(sprintf("  %-6s  %8s  %8s\n", "size", "50m", "27m"))
  for (i in seq_along(size_grid_check))
    cat(sprintf("  %-6.0f  %8.4f  %8.4f\n",
                size_grid_check[i],
                mean(surv_50[, i]), mean(surv_27[, i])))
}

# Store the models #############################################################

dir.create("Results/models", showWarnings = FALSE, recursive = TRUE)

save(# Spinosa models — shared and depth-specific
     # mgrowth_sp: 50m-specific growth model (no depth covariate; linear vs
     #   quadratic candidates chosen by WAIC on 50m data only).
     # msurv_sp:   shared survival model with depth covariate (used for BOTH
     #   50m and 27m IPMs; pass depth = "50m" or "27m" accordingly), fitted as
     #   a nonlinear model with survival capped at CEILING_VALUE.
     # mgrowth_sp27: 27m-specific growth model with slope prior normal(0.78, 0.05).
     mgrowth_sp,        # 50m-specific growth model (no depth covariate)
     msurv_sp,          # shared survival model (depth covariate; CEILING-CAPPED)
     CEILING_VALUE,     # survival ceiling used to fit msurv_sp (0.985)
     mgrowth_sp27,      # 27m-specific growth model (slope-constrained prior)
     # Spinosa 50m-specific models
     mgrowth_sp_break,  # growth conditional on breakage (50m only)
     mbreak_sp,         # breakage probability (50m only)
     recruit_surv_sp,   # discrete recruit survival (Beta posterior, census+joves)
     mfert,             # probability of reproduction (fertility; shared 50m+27m)
     fec_dist,          # recruits-per-adult distribution (50m)
     recruits_size,     # size distribution of new recruits (50m)
     spinosa_long,
     # Spinosa 27m-specific models
     mgrowth_sp27_break, # growth after breakage event (27m only)
     mbreak_sp27,        # breakage probability (27m only)
     recruit_surv_sp27,  # recruit survival (Beta posterior, census+joves)
     rec_ad_sp27,        # recruits-per-adult time series (27m)
     fec_dist_sp27,      # recruits-per-adult distribution (27m)
     recruits_size_sp27, # recruit size distribution (shared with 50m)
     spinosa27_long,
     # Zosteroides vital-rate models
     mgrowth_z,
     msurv_z,           # survival model (CEILING-CAPPED at CEILING_VALUE_Z)
     CEILING_VALUE_Z,   # survival ceiling used to fit msurv_z (0.99)
     recruit_surv_z,   # discrete recruit survival (Beta posterior, census+joves)
     fec_dist_z,
     recruits_size_z,
     zosteroides_long,
     file = "Results/models/demographic_models.RData")
