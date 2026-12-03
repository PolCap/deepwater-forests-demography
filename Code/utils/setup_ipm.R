# --------------------------------------------------------------------------------------- #
# - FILE NAME:   setup_ipm.R
# - DATE:        27/09/2026
# - DESCRIPTION: Shared set-up for the scripts that build IPM kernels (Figure2.R,
#                Elasticities.R, Figure3.R, OutOfSampleValidation.R and
#                ReconstructionKernels.R): loads the fitted vital-rate models and the IPM
#                functions, defines the helpers and the population registry (mesh limits,
#                models and data of each population), and reads the digitised 1994/1995/
#                2005 size distributions. Source it from the project root.
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

suppressPackageStartupMessages({
  library(tidyverse); library(brms); library(posterior); library(readxl)
})

# Load the vital-rate models (Code/VitalRateModels.R) and the IPM functions

stopifnot("Run Code/VitalRateModels.R first (from the project root)." =
            file.exists("Results/models/demographic_models.RData"))
load("Results/models/demographic_models.RData", envir = globalenv())
source("Code/utils/ipm_fn.R")

if (!exists("CEILING_VALUE")) CEILING_VALUE <- 0.98

m    <- 200   # mesh resolution
seed <- 123
set.seed(seed)

sp_colours <- c(
  "G. montagnei 27m"   = "#9B6FE8",
  "G. montagnei 50m"   = "#4E19B0",
  "E. zosteroides 50m" = "#B0A707"
)

# ============================================================
# SESSION PATCHES
# ============================================================
# msurv_sp hides size/depth/year inside an "eta ~ ..." sub-formula; these
# versions read the covariates from the sub-formulas as well (same as in
# Code/utils/ipm_fn.R).

get_base_formula <- function(fit) {
  bf <- if (!is.null(fit$formula$formula)) fit$formula$formula else stats::formula(fit)
  pforms <- fit$formula$pforms
  if (!is.null(pforms) && length(pforms) > 0) {
    resp <- all.vars(bf)[1]
    extra_vars <- unique(unlist(lapply(pforms, function(f) {
      av <- all.vars(f); if (length(av) > 1) av[-1] else character(0)
    })))
    bf <- stats::as.formula(paste(resp, "~", paste(extra_vars, collapse = " + ")))
  }
  bf
}

one_draw_epred <- function(fit, newdata, draw_id, re_formula = NULL,
                           allow_new_levels = FALSE, sample_new_levels = "gaussian") {
  n_fit <- posterior::ndraws(posterior::as_draws_df(fit))
  draw_id_local <- ((draw_id - 1) %% n_fit) + 1
  out <- tryCatch(
    brms::posterior_epred(fit, newdata = newdata, re_formula = re_formula,
                          draw_ids = draw_id_local, allow_new_levels = allow_new_levels,
                          sample_new_levels = sample_new_levels),
    error = function(e) NULL)
  if (!is.null(out)) return(as.numeric(out[1, ]))
  all_draws <- brms::posterior_epred(fit, newdata = newdata, re_formula = re_formula,
                                     allow_new_levels = allow_new_levels,
                                     sample_new_levels = sample_new_levels)
  as.numeric(all_draws[draw_id_local, ])
}

one_draw_sigma <- function(fit, newdata, draw_id, re_formula = NULL,
                           allow_new_levels = FALSE, sample_new_levels = "gaussian") {
  n_fit <- posterior::ndraws(posterior::as_draws_df(fit))
  draw_id_local <- ((draw_id - 1) %% n_fit) + 1
  sig <- brms::posterior_epred(fit, newdata = newdata, dpar = "sigma",
                               re_formula = re_formula, draw_ids = draw_id_local,
                               allow_new_levels = allow_new_levels,
                               sample_new_levels = sample_new_levels)
  as.numeric(sig[1, ])
}

# ============================================================
# HELPERS
# ============================================================

keyfitz_delta <- function(n1, n2) 0.5 * sum(abs(n1 / sum(n1) - n2 / sum(n2)))

obs_to_mesh <- function(sizes, y, h) {
  bw   <- bw.nrd0(sizes)
  dens <- sapply(y, function(yi) mean(dnorm(yi, mean = sizes, sd = bw)))
  dens <- dens / sum(dens * h)
  dens / sum(dens)
}

recompute_rec_ad <- function(long_df) {
  adults   <- long_df |> filter(stage == "Adult")   |>
    group_by(year) |> summarise(n_ad  = n(), .groups = "drop")
  recruits <- long_df |> filter(stage == "Recruits") |>
    group_by(year) |> summarise(n_rec = n(), .groups = "drop")
  out <- adults |>
    left_join(recruits, by = "year") |>
    mutate(n_rec  = replace_na(n_rec, 0),
           rec_ad = n_rec / n_ad)
  # Keep each year's adult sizes, used by fec_draw() (Code/utils/ipm_fn.R) to turn
  # recruits per adult into recruits per unit fertility
  ad <- long_df |> filter(stage == "Adult", !is.na(size))
  attr(out, "adult_sizes") <- split(ad$size, as.character(ad$year))
  out
}

rec_ad_sp   <- recompute_rec_ad(spinosa_long)
rec_ad_sp27 <- recompute_rec_ad(spinosa27_long)
rec_ad_z    <- recompute_rec_ad(zosteroides_long)

# A few hand-entered cells are not numbers: "?" for an unknown size, and one
# size entered "29,5" with a comma decimal separator, which plain as.numeric()
# turns into NA and thereby loses a real measurement. A column holding either
# is read as character while its neighbours are double, which is what makes
# pivot_longer() refuse to combine them.
as_size <- function(x) {
  x <- gsub(",", ".", as.character(x), fixed = TRUE)
  x[!grepl("^\\s*-?[0-9.]+\\s*$", x) | is.na(x)] <- NA_character_
  as.numeric(x)
}

# ============================================================
# POPULATION REGISTRY
# ============================================================

recruit_threshold <- 4

pops <- list(
  sp27 = list(
    label = "G. montagnei 27m", long_data = spinosa27_long,
    mgrowth = mgrowth_sp27, msurv = msurv_sp, mfert = mfert,
    mbreak = mbreak_sp27, mgrowth_break = mgrowth_sp27_break,
    fec_dist = fec_dist_sp27, recruits_size = recruits_size_sp27,
    recruit_surv = recruit_surv_sp27, rec_ad = rec_ad_sp27,
    L = 0.5, U = 60,
    years = unique(na.omit(as.character(mgrowth_sp27$data$year))),
    depth = "27m", growth_fixed_vals = list(),
    surv_fixed_vals = list(depth = "27m"), recruit_threshold = recruit_threshold),
  sp50 = list(
    label = "G. montagnei 50m", long_data = spinosa_long,
    mgrowth = mgrowth_sp, msurv = msurv_sp, mfert = mfert,
    mbreak = mbreak_sp, mgrowth_break = mgrowth_sp_break,
    fec_dist = fec_dist, recruits_size = recruits_size,
    recruit_surv = recruit_surv_sp, rec_ad = rec_ad_sp,
    L = 0.5, U = max(spinosa_long$size, na.rm = TRUE),
    years = unique(na.omit(as.character(mgrowth_sp$data$year))),
    depth = "50m", growth_fixed_vals = list(),
    surv_fixed_vals = list(depth = "50m"), recruit_threshold = recruit_threshold),
  zost = list(
    label = "E. zosteroides 50m", long_data = zosteroides_long,
    mgrowth = mgrowth_z, msurv = msurv_z, mfert = mfert,
    mbreak = NULL, mgrowth_break = NULL,
    fec_dist = fec_dist_z, recruits_size = recruits_size_z,
    recruit_surv = recruit_surv_z, rec_ad = rec_ad_z,
    L = min(zosteroides_long$size, na.rm = TRUE),
    U = max(zosteroides_long$size, na.rm = TRUE),
    years = unique(na.omit(as.character(mgrowth_z$data$year))),
    depth = NULL, growth_fixed_vals = list(),
    surv_fixed_vals = list(), recruit_threshold = recruit_threshold)
)
pop_ids <- names(pops)

# ============================================================
# KERNEL MACHINERY
# ============================================================

build_lib <- function(pid, time_lib = 100) {
  pop <- pops[[pid]]
  lib <- mk_K_library(
    time_lib = time_lib, m = m,
    mgrowth = pop$mgrowth, msurv = pop$msurv, mfert = pop$mfert,
    mbreak = pop$mbreak, mgrowth_break = pop$mgrowth_break,
    fec_dist = pop$fec_dist, recruits_size = pop$recruits_size,
    rec_ad = pop$rec_ad, recruit_surv = pop$recruit_surv,
    L = pop$L, U = pop$U, year_mode = "observed", years = pop$years,
    draw_mode = "resample_each_year", truncate_growth = TRUE,
    depth = pop$depth, seed = seed)
  list(Ks = kernels_to_arrays(lib$Klib)$Ks,
       y  = lib$Klib[[1]]$y, h = lib$Klib[[1]]$h)
}

# ============================================================
# THE DIGITISED PUBLISHED SURVEYS
# ============================================================

# The digitised published distributions
hist_raw <- read_csv("Data/historical_size_distributions.csv", show_col_types = FALSE)
hist_dat <- hist_raw |>
  inner_join(tribble(
    ~pid,   ~species,         ~site,
    "sp27", "G. montagnei",   "Garganelu",
    "sp50", "G. montagnei",   "Garganelu",
    "zost", "E. zosteroides", "Garganelu"),
    by = c("species", "site"), relationship = "many-to-many") |>
  filter(!(pid == "sp27" & year != 1994), !(pid == "sp50" & year == 1994)) |>
  mutate(label = map_chr(pid, ~ pops[[.x]]$label))

# Published axis labels are class CENTRES, not lower edges: taking them as
# centres reproduces the papers' own means, taking them as lower edges
# inflates every mean by half a class width.
expand_hist <- function(df, n_target, seed_offset = 0) {
  set.seed(seed + seed_offset)
  cnt <- round(df$freq_pct / 100 * n_target)
  unlist(Map(function(lo, w, k) {
    if (k <= 0) return(numeric(0))
    runif(k, min = max(lo - w / 2, 0), max = lo + w / 2)
  }, df$size_class_cm, df$class_width_cm, cnt))
}

hist_expanded <- hist_dat |>
  group_by(pid, label, year) |>
  group_modify(~ tibble(size = expand_hist(.x, unique(.x$n), .y$year))) |>
  ungroup()

message("setup_ipm.R: models, registry and published surveys ready.")
