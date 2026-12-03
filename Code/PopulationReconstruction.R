# --------------------------------------------------------------------------------------- #
# - FILE NAME:   PopulationReconstruction.R
# - DATE:        28/09/2026
# - DESCRIPTION: Reconstruction of the history of the three stands (Methods,
#                "Reconstruction of population history"; Results, "Population
#                reconstruction simulation"; Supplementary Material S9, Tables S18-S26,
#                Figure S6). Each stand is simulated FORWARD under alternative
#                recruitment histories and every history is scored against ALL observed
#                size distributions at once (1994/1995 and 2005 published quadrats;
#                2001, 2008 and 2015 census of the individuals tagged in 2001):
#                  M0_dev  reset at d, developing-stand kernel
#                  M0_old  reset at d, old-stand kernel throughout
#                  M1      background recruitment + a 3-yr pulse at d, closed stand
#                  M2      constant recruitment that changes level at d, closed stand
#                  M3      M1 + a die-off of large individuals in a year e (1995-2000)
#                  gap     M1 + a size-selective loss of large individuals in a year
#                          estimated independently of the pulse (section 6b)
#                Recruitment switches to a free "invaded" level from T_INV (1989) in M0,
#                M1 and M3. Multinomial likelihood, bins below FR_ZMIN dropped, a
#                detection curve for small individuals in the census targets, and QAIC
#                and intervals corrected for overdispersion (c_hat = deviance / df of the
#                best model).
#                The old-stand survival-growth kernel is the main IPM's (posterior mean,
#                Code/ReconstructionKernels.R). After a reset, the kernel of a
#                developing stand comes from the six quadrats cleared at 27 m in June
#                1994 (founders only, with time since clearing held within the observed
#                5-20 yr), fitted here with lm()/glm(), and blends linearly into the IPM
#                kernel between stand ages 20 and FR_A2 (35). At 50 m the 27-m
#                developing-vs-old difference is transferred onto each stand's rates.
#                The procedure is validated first on the cleared quadrats, whose start
#                is known (positive control).
#                Run options (set before sourcing): FR_KERNEL = "simple" and
#                FR_FIT_TMAX = 2015 give the sensitivity run with simple lm()/glm()
#                kernels fitted to all years up to 2015 (Results/reconstruction_fit2015).
#                About 10 min plus ~1 min per uncertainty replicate (parallel).
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

rm(list = grep("^FR_", ls(all = TRUE), value = TRUE, invert = TRUE)) #remove everything except run options

# Settings

if (!exists("FR_NBOOT")) FR_NBOOT <- 100    # uncertainty replicates
if (!exists("FR_ZMIN"))  FR_ZMIN  <- 4      # cm; smaller individuals excluded from all targets
if (!exists("FR_A2"))    FR_A2    <- 35     # age at which the old-stand kernel fully applies
if (!exists("FR_FIT_TMAX")) FR_FIT_TMAX <- 2011  # last start year of fitted transitions (tagged stands), as in VitalRateModels.R
if (!exists("FR_KERNEL")) FR_KERNEL <- "ipm"     # "ipm": main IPM kernels; "simple": lm()/glm() refit
stopifnot(FR_KERNEL %in% c("ipm", "simple"))
if (FR_KERNEL == "ipm" && FR_FIT_TMAX != 2011)
  stop("The IPM kernels are fitted to 2001-2011 transitions; use FR_KERNEL = \"simple\" with FR_FIT_TMAX = ", FR_FIT_TMAX)
if (!exists("FR_GAP_FROM")) FR_GAP_FROM <- 1950 # gap test: earliest loss / pulse year searched
if (!exists("FR_GAP_STEP")) FR_GAP_STEP <- 1    # gap test: grid step (years)
if (!exists("FR_NBOOT_GAP")) FR_NBOOT_GAP <- 30  # bootstrap replicates that also refit the gap model (slow)
if (!exists("FR_CORES")) FR_CORES <- max(1, parallel::detectCores())
if (!exists("FR_Z50_GRID")) FR_Z50_GRID <- c(NA, 6, 8, 10, 12, 14)  # census detection, cm (NA = perfect)
T_INV   <- 1989                              # first W. setacea record, Scandola
SCRAPE  <- 1994
# In this model a cohort "born" in year b is at the recruit size c0
# (~1.5 cm) at the census of year b. Settlement after the June 1994
# scraping reaches that size by the 1995 census at the latest, so the
# correct answer for the known-age stand is b = 1994 or 1995.
TRUE_D  <- c(1994, 1995)
AMAX    <- 120
BIRTH   <- 1880:2015
D_GRID  <- 1900:2000

source("Code/utils/reconstruction_fn.R")
suppressPackageStartupMessages(library(ggplot2))
if (!exists("FR_OUT_SUFFIX")) FR_OUT_SUFFIX <- ""
OUT <- paste0("Results/reconstruction", FR_OUT_SUFFIX)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(123)
mesh <- make_mesh(0, 60, 120)
c0   <- recruit_dist(mesh, 1.5, 0.8)   # first sizes of individuals flagged "recluta" in the 27 m sheet: median ~2 cm, many 0.5-2

# ============================================================
# 1. DATA
# ============================================================

# Old 27 m stand (tagged, 2001-2015)
o27 <- read_excel("Data/census_27m_2001_2015.xlsx")
names(o27) <- sub("\\.0$", "", names(o27))
names(o27)[grepl("^Esp", names(o27))] <- "sp"
long_old27 <- o27 |> filter(!is.na(Quadrat), sp == "spinosa") |>
  wide_to_long(as.character(2001:2015), "Quadrat")

# Known-age stand: six quadrats scraped June 1994, measured 1999-2015.
# Only individuals already present in 1999 are used to FIT the young kernel,
# so that "age = year - 1994" is the individual's age and not just the stand's.
jv <- read_excel("Data/cleared_quadrats_27m_1999_2015.xls", sheet = "C. spinosa joves 2015")
names(jv) <- as.character(names(jv))
long_cleared <- jv |> filter(!is.na(Quadrat), Especie == "spinosa") |>
  wide_to_long(as.character(1999:2015), "Quadrat")
founders <- long_cleared |> filter(year == 1999, !is.na(size), size > 0) |> pull(id)

# 50 m stands (tagged, 2001-2015)
c50 <- read_csv("Data/census_50m_2001_2015.csv", show_col_types = FALSE)
names(c50) <- sub("^﻿", "", names(c50))
long_sp50 <- c50 |> filter(Sp == "spinosa") |> wide_to_long(as.character(2001:2015), "Rectangle")
long_zost <- c50 |> filter(Sp == "zosteroides") |> wide_to_long(as.character(2001:2015), "Rectangle")

tr_old27   <- make_transitions(long_old27) |> filter(year <= FR_FIT_TMAX)
tr_cleared <- make_transitions(long_cleared) |> filter(id %in% founders) |> mutate(age = year - SCRAPE)
tr_cleared_all <- make_transitions(long_cleared) |> mutate(age = year - SCRAPE)
tr_sp50    <- make_transitions(long_sp50) |> filter(year <= FR_FIT_TMAX)
tr_zost    <- make_transitions(long_zost) |> filter(year <= FR_FIT_TMAX)

hist   <- read_csv("Data/historical_size_distributions.csv", show_col_types = FALSE)

# ============================================================
# 2. VITAL RATES AND THE EVIDENCE FOR AGE-DEPENDENCE
# ============================================================

AGE_RANGE <- range(tr_cleared$age)          # 5-20: no extrapolation outside
A1 <- AGE_RANGE[2]

vr_old27  <- fit_vital_rates(tr_old27)
vr_young  <- fit_vital_rates(tr_cleared, use_age = TRUE, age_range = AGE_RANGE)
vr_sp50   <- fit_vital_rates(tr_sp50)
vr_zost   <- fit_vital_rates(tr_zost)

# (a) Same size, different stand: growth by size class
both <- bind_rows(tr_old27 |> mutate(stand = "old stand"),
                  tr_cleared_all |> mutate(stand = "known-age stand")) |>
  filter(surv == 1) |>
  mutate(size_class = cut(size, c(0, 10, 20, 25, 30, 60)))
diag_growth <- both |> group_by(size_class, stand) |>
  summarise(n = n(), growth_cm_yr = mean(sizeNext - size), .groups = "drop")
m_regime <- lm(sizeNext ~ size * stand, data = both)
m_null   <- lm(sizeNext ~ size, data = both)

# (b) Within the known-age stand: age vs quadrat canopy
canopy <- long_cleared |> filter(!is.na(size), size > 0) |>
  group_by(group, year) |> summarise(canopy_cm = sum(size), .groups = "drop")
trc <- tr_cleared |> filter(surv == 1) |> left_join(canopy, by = c("group", "year"))
m_age    <- lm(sizeNext ~ size + age, data = trc)
m_canopy <- lm(sizeNext ~ size + canopy_cm, data = trc)
m_both   <- lm(sizeNext ~ size + age + canopy_cm, data = trc)

sink(file.path(OUT, "vital_rate_diagnostics.txt"))
cat("Transitions: old 27 m", nrow(tr_old27), "| known-age founders", nrow(tr_cleared),
    "| 50 m montagnei", nrow(tr_sp50), "| 50 m zosteroides", nrow(tr_zost), "\n\n")
cat("(a) Growth (cm/yr) at the same size, known-age vs old 27 m stand\n")
print(as.data.frame(diag_growth |> pivot_wider(names_from = stand, values_from = c(n, growth_cm_yr))))
cat("\nF-test, stand effect on growth at a given size:\n"); print(anova(m_null, m_regime))
cat("\n(b) Within the known-age stand (founders only): age vs quadrat canopy\n")
cat("size + age        AIC", round(AIC(m_age), 1), "\n")
cat("size + canopy     AIC", round(AIC(m_canopy), 1), "\n")
cat("size + age + can. AIC", round(AIC(m_both), 1), "\n")
print(summary(m_both)$coefficients)
cat("\n(c) Protocol check, 2005 sampled twice at 50 m: share of individuals (>= ", FR_ZMIN,
    " cm) smaller than 10 cm\n", sep = "")
for (sp in c("G. montagnei", "E. zosteroides")) {
  h <- hist |> filter(species == sp, site == "Garganelu", depth_m == 45, year == 2005,
                      size_class_cm >= FR_ZMIN)
  lg <- if (sp == "G. montagnei") long_sp50 else long_zost
  cz <- lg$size[lg$year == 2005 & !is.na(lg$size) & lg$size >= FR_ZMIN]
  cat(sprintf("  %-15s quadrats %.3f | tagged census %.3f\n", sp,
              sum(h$freq_pct[h$size_class_cm < 10]) / sum(h$freq_pct), mean(cz < 10)))
}
cat("\nYoung kernel coefficients:\n"); print(vr_young$coef)
cat("\nOld 27 m kernel coefficients:\n"); print(vr_old27$coef)
sink()

# ============================================================
# 3. KERNELS
# ============================================================

P_simple <- list(sp27 = make_P(vr_old27, mesh), sp50 = make_P(vr_sp50, mesh),
                 zost = make_P(vr_zost, mesh))
if (FR_KERNEL == "ipm") {
  KFILE <- "Results/models/reconstruction_ipm_kernels.rds"
  if (!file.exists(KFILE)) stop("Run Code/ReconstructionKernels.R first.")
  IPMK <- readRDS(KFILE)
  stopifnot(IPMK$mesh$L == mesh$L, IPMK$mesh$U == mesh$U, IPMK$mesh$m == mesh$m)
  P_old <- IPMK$P_mean[c("sp27", "sp50", "zost")]
} else P_old <- P_simple
writeLines(c(paste("old-stand kernel:", if (FR_KERNEL == "ipm")
  "main IPM (reconstruction_ipm_kernels.rds, posterior mean)" else "lm()/glm() refit"),
  paste("FR_FIT_TMAX:", FR_FIT_TMAX)), file.path(OUT, "kernel_source.txt"))
B_old <- lapply(P_old, function(P) make_basis(rep(list(P), AMAX), c0))
Pdev_for <- function(pid, A2 = FR_A2, young = vr_young, old27 = vr_old27,
                     Po = P_old[[pid]]) {
  if (pid == "sp27") return(kernels_by_stand_age(old27, young, mesh, A1, A2, Po = Po))
  old <- switch(pid, sp50 = vr_sp50, zost = vr_zost)
  kernels_by_stand_age(old, transfer_vital_rates(old, young, old27), mesh, A1, A2, Po = Po)
}

# ============================================================
# 4. TARGETS
# ============================================================

# The 2001-2015 census follows the individuals tagged in 2001; the handful of
# recruits added later ("recluta 2008", ...) are not a sample of recruitment.
# So each census target is the 2001-tagged cohort in that year, and its
# prediction excludes every cohort born after 2001 (max_birth).
census_targets <- function(long, label, years = c(2001, 2008, 2015)) {
  alive <- long |> filter(!is.na(size), size > 0)
  ids0 <- alive$id[alive$year == years[1]]
  lapply(years, function(y) {
    tg <- target_from_sizes(alive$size[alive$year == y & alive$id %in% ids0], y,
                            weight = 1 / length(years), zmin = FR_ZMIN,
                            label = paste(label, y, "census"))
    tg$max_birth <- years[1]
    tg
  })
}
hist_target <- function(species, depth, year) {
  h <- hist |> filter(.data$species == !!species, site == "Garganelu",
                      depth_m == depth, .data$year == !!year)
  target_from_hist(h, year, weight = 1, zmin = FR_ZMIN,
                   label = paste(species, depth, "m", year, "quadrats"))
}
# The 2001-2015 census follows the SAME individuals every year, so the three
# census years share a total weight of 1 (one sample of the population);
# each published quadrat survey is an independent sample and weighs 1.
TARGETS <- list(
  sp27 = c(list(hist_target("G. montagnei", 27, 1994)), census_targets(long_old27, "G. montagnei 27m")),
  sp50 = c(list(hist_target("G. montagnei", 45, 1995), hist_target("G. montagnei", 45, 2005)),
           census_targets(long_sp50, "G. montagnei 50m")),
  zost = c(list(hist_target("E. zosteroides", 45, 1995), hist_target("E. zosteroides", 45, 2005)),
           census_targets(long_zost, "E. zosteroides 50m"))
)
LABELS <- c(sp27 = "G. montagnei 27m", sp50 = "G. montagnei 50m", zost = "E. zosteroides 50m")

# ============================================================
# 5. POSITIVE CONTROL: the known-age stand (true reset = 1994)
# ============================================================
# M0 fitted to the known-age stand with
#   M0_old            : old-stand kernel throughout (the original assumption)
#   M0_dev, in-sample : developing-stand kernel fitted on all 6 quadrats
#   M0_dev, fold k    : kernel fitted on 3 quadrats, scored on the other 3
# each on one anchor alone (2001, 2008, 2015; as in the original test) and
# on all three jointly. PASS = the 95 % profile interval overlaps TRUE_D.

cleared_targets <- function(quads, years = c(2001, 2008, 2015), w = 1) {
  lapply(years, function(y) {
    s <- long_cleared$size[long_cleared$year == y & long_cleared$group %in% quads &
                             !is.na(long_cleared$size) & long_cleared$size > 0]
    target_from_sizes(s, y, weight = w, zmin = FR_ZMIN, label = paste("known-age stand", y))
  })
}

control_row <- function(f, tag, what, last) {
  tibble(kernel = tag, target = what, d_hat = f$d, d_lo = f$d_lo, d_hi = f$d_hi,
         age_hat = last - f$d, pass = f$d_lo <= max(TRUE_D) & f$d_hi >= min(TRUE_D))
}
run_control <- function(tag, targets, Pdev = NULL) {
  one <- function(tgs, what) {
    last <- min(sapply(tgs, `[[`, "year")); dg <- 1900:(last - 1)
    f <- if (is.null(Pdev)) {
      fit_model("M0", prep_engine(B_old$sp27, tgs, mesh, BIRTH), BIRTH, dg, T_INV)
    } else fit_M0_dev(Pdev, c0, tgs, mesh, BIRTH, dg, T_INV)
    control_row(f, tag, what, last)
  }
  bind_rows(lapply(targets, function(tg) one(list(tg), as.character(tg$year))),
            one(lapply(targets, function(tg) { tg$weight <- 1 / length(targets); tg }), "joint"))
}

all_q <- sort(unique(long_cleared$group))
ctrl <- bind_rows(
  run_control("M0_old (old-stand kernel)", cleared_targets(all_q)),
  run_control("M0_dev, in-sample", cleared_targets(all_q), Pdev_for("sp27")))
folds <- list(all_q[1:3], all_q[4:6])
for (k in 1:2) {
  vr_y_k <- fit_vital_rates(tr_cleared |> filter(group %in% folds[[k]]), use_age = TRUE,
                            age_range = AGE_RANGE)
  ctrl <- bind_rows(ctrl, run_control(paste0("M0_dev, fold ", k, " (held-out quadrats)"),
                                      cleared_targets(setdiff(all_q, folds[[k]])),
                                      Pdev_for("sp27", young = vr_y_k)))
}
write_csv(ctrl, file.path(OUT, "positive_control.csv"))
message("Positive control:"); print(as.data.frame(ctrl))

# Which history does the known-age stand select? M0_dev should win.
tg_c <- cleared_targets(all_q, w = 1 / 3)
eng_c <- prep_engine(B_old$sp27, tg_c, mesh, BIRTH)
ctrl_fits <- c(list(M0_dev = fit_M0_dev(Pdev_for("sp27"), c0, tg_c, mesh, BIRTH, 1900:2000, T_INV)),
               lapply(c(M0_old = "M0", M1 = "M1", M2 = "M2"), fit_model, eng = eng_c,
                      birth_years = BIRTH, d_grid = 1900:2000, T_inv = T_INV))
ctrl_models <- tibble(model = names(ctrl_fits), d = sapply(ctrl_fits, `[[`, "d"),
                      d_lo = sapply(ctrl_fits, `[[`, "d_lo"), d_hi = sapply(ctrl_fits, `[[`, "d_hi"),
                      AIC = sapply(ctrl_fits, `[[`, "aic")) |> mutate(dAIC = AIC - min(AIC))
write_csv(ctrl_models, file.path(OUT, "positive_control_model_choice.csv"))
print(as.data.frame(ctrl_models))

# ============================================================
# 6. RECONSTRUCTION OF THE THREE STANDS
# ============================================================
# For the 50 m stands the developing-stand kernel is the 27 m young-vs-old
# difference TRANSFERRED onto their own old-stand rates: there is no
# known-age stand at 50 m, so M0_dev there is a sensitivity run, and the
# table says so in the "kernel" column.

z_event <- function(tg) { cum <- cumsum(tg$n) / sum(tg$n); tg$hi[which(cum >= 0.9)[1]] }

summ_row <- function(f, pid, eng_anchor = NULL, B = NULL, anchor, kernel) {
  sh <- if (!is.null(f$eng)) {
    age_shares_eng(f$r, f$eng[[which.min(sapply(f$eng, `[[`, "year"))]], BIRTH)
  } else age_shares(f$r, B, BIRTH, anchor, mesh, FR_ZMIN)
  tibble(pop = LABELS[[pid]], model = f$model, kernel = kernel, d = f$d,
         d_lo = f$d_lo, d_hi = f$d_hi, logLik = f$ll, AIC = f$aic,
         event_year = if (!is.null(f[["e"]])) f[["e"]] else NA_real_,
         event_pi = if (!is.null(f$pi)) f$pi else NA_real_,
         anchor = anchor, older10 = sh[1], older20 = sh[2], older30 = sh[3],
         # d at the edge of the grid = the data do not identify it
         d_at_grid_edge = f$d_lo <= min(D_GRID))
}

pred_for <- function(f, R, k) {
  e <- if (!is.null(f$eng)) f$eng[[k]] else R$eng[[k]]
  if (!is.null(f[["e"]]) && e$year > f[["e"]]) {           # M3: apply the die-off
    Dev <- prep_event(R$eng, B_old[[R$pid]], rep(list(P_old[[R$pid]]), AMAX), mesh, BIRTH, f[["e"]],
                      if (!is.null(f$z_e)) f$z_e else z_event(TARGETS[[R$pid]][[1]]))
    p <- pmax(as.vector(e$Bb %*% f$r) - f$pi * as.vector(Dev[[k]] %*% f$r), 0)
    if (!is.null(e$det)) p <- p * e$det
    return(p / sum(p))
  }
  predicted_dist(f$r, e)
}

# Overdispersion-adjusted interval for d from a stored profile
q_interval <- function(prof, c_hat) {
  inside <- prof$d[2 * (max(prof$ll) - prof$ll) / c_hat <= 3.84]
  c(min(inside), max(inside))
}

recon <- list(); sens <- list(); z50_log <- list()
for (pid in names(TARGETS)) {
  message("Reconstructing ", LABELS[[pid]])
  tgs <- TARGETS[[pid]]; first <- min(sapply(tgs, `[[`, "year"))
  dg <- D_GRID[D_GRID < first]
  # Detection threshold of the tagged census, chosen once per stand with
  # the two closed-stand models (fast) and then held fixed for all models,
  # so it cannot favour one history over another.
  z50_ll <- sapply(FR_Z50_GRID, function(z) {
    e_z <- prep_engine(B_old[[pid]], set_detection(tgs, z), mesh, BIRTH)
    max(fit_model("M1", e_z, BIRTH, dg, T_INV)$ll, fit_model("M2", e_z, BIRTH, dg, T_INV)$ll)
  })
  z50_hat <- FR_Z50_GRID[which.max(z50_ll)]
  z50_log[[pid]] <- tibble(pop = LABELS[[pid]], z50 = FR_Z50_GRID, best_closed_logLik = z50_ll)
  message("  census detection z50 = ", z50_hat, " cm")
  tgs <- set_detection(tgs, z50_hat); TARGETS[[pid]] <- tgs
  eng <- prep_engine(B_old[[pid]], tgs, mesh, BIRTH)
  fits <- lapply(c(M0_old = "M0", M1 = "M1", M2 = "M2"), fit_model, eng = eng,
                 birth_years = BIRTH, d_grid = dg, T_inv = T_INV)
  fits$M0_old$model <- "M0_old"
  fits$M0_dev <- fit_M0_dev(Pdev_for(pid), c0, tgs, mesh, BIRTH, dg, T_INV)
  fits$M3 <- fit_M3(eng, B_old[[pid]], rep(list(P_old[[pid]]), AMAX), mesh, BIRTH,
                    d_grid = seq(min(dg), max(dg), by = 2), e_grid = 1995:2000,
                    z_e = z_event(tgs[[1]]), T_inv = T_INV)
  kern <- c(M0_old = "old stand", M1 = "old stand", M2 = "old stand", M3 = "old stand",
            M0_dev = if (pid == "sp27") "developing (27 m known-age stand)"
                     else "developing (TRANSFERRED from 27 m)")
  tab <- bind_rows(lapply(names(fits), function(n)
    summ_row(fits[[n]], pid, B = B_old[[pid]], anchor = first, kernel = kern[[n]]))) |>
    mutate(dAIC = AIC - min(AIC)) |> arrange(AIC)
  R <- list(table = tab, fits = fits, eng = eng, pid = pid)
  # c_hat from the best model; QAIC and widened intervals for every model
  best <- fits[[tab$model[1]]]
  ch <- c_hat_deviance(lapply(seq_along(eng), function(k) pred_for(best, R, k)), eng,
                      round((tab$AIC[1] + 2 * tab$logLik[1]) / 2))
  qi <- t(sapply(tab$model, function(mn) q_interval(fits[[mn]]$profile, ch)))
  R$table <- tab |> mutate(census_z50 = z50_hat, c_hat = ch, d_lo_q = qi[, 1], d_hi_q = qi[, 2],
                           QAIC = -2 * logLik / ch + (AIC + 2 * logLik),
                           dQAIC = QAIC - min(QAIC))
  recon[[pid]] <- R
  if (pid == "sp27") for (a2 in c(25, 50)) {
    f <- fit_M0_dev(Pdev_for(pid, A2 = a2), c0, tgs, mesh, BIRTH, dg, T_INV)
    f$model <- paste0("M0_dev (A2 = ", a2, ")")
    sens[[length(sens) + 1]] <- summ_row(f, pid, anchor = first, kernel = "developing") |>
      mutate(dAIC_vs_best = AIC - min(tab$AIC))
  }
}
model_table <- bind_rows(lapply(recon, `[[`, "table"))
write_csv(model_table, file.path(OUT, "model_comparison.csv"))
write_csv(bind_rows(sens), file.path(OUT, "sensitivity_A2_sp27.csv"))
write_csv(bind_rows(z50_log), file.path(OUT, "census_detection_profile.csv"))
print(as.data.frame(model_table |> mutate(across(where(is.numeric), ~ round(.x, 3)))))

# ============================================================
# 6b. GAP TEST: was the pulse preceded by a loss of large individuals?
# ============================================================
# Reading to test: a storm (or similar) opened clearings
# in a mature stand, and the pulse is the recruitment into those gaps. In
# a shape-only likelihood a loss of individuals of ALL sizes is not identifiable
# (it is the same as a larger pulse relative to the survivors), so what can
# be tested is a SIZE-SELECTIVE loss: a fraction pi of individuals above z_e
# removed in a year e shortly before or at the pulse. Two thresholds: the
# median and the 90th percentile of the first anchor. Compared with M1 by
# QAIC using the stand's c_hat.
z_quant <- function(tg, q) { cum <- cumsum(tg$n) / sum(tg$n); tg$hi[which(cum >= q)[1]] }
# Share of individuals (>= FR_ZMIN) older than 10/20/30 yr at the first anchor
# under a gap history, i.e. AFTER the loss of large individuals is applied.
gap_age_shares <- function(f, R, pid, thresholds = c(10, 20, 30)) {
  e1 <- R$eng[[1]]
  Dev <- prep_event(R$eng, B_old[[pid]], rep(list(P_old[[pid]]), AMAX), mesh, BIRTH, f[["e"]], f$z_e)
  keep <- colSums(e1$Bb)
  lost <- if (is.null(Dev[[1]])) 0 else colSums(Dev[[1]])
  n_by <- pmax(f$r * (keep - f$pi * lost), 0); ages <- e1$year - BIRTH
  sapply(thresholds, function(th) sum(n_by[ages > th]) / sum(n_by))
}
gap_jobs <- expand.grid(pid = names(recon), q = c(0.5, 0.9), stringsAsFactors = FALSE)
gap_rows <- parallel::mclapply(seq_len(nrow(gap_jobs)), function(j) {
  pid <- gap_jobs$pid[j]; q <- gap_jobs$q[j]
  R <- recon[[pid]]; tgs <- TARGETS[[pid]]; first <- min(sapply(tgs, `[[`, "year"))
  d1 <- R$fits$M1$d; ch <- R$table$c_hat[1]
  m1 <- R$table[R$table$model == "M1", ]; best <- R$table[1, ]
  dgrid <- seq(FR_GAP_FROM, first - 1, by = FR_GAP_STEP)
  egrid <- seq(FR_GAP_FROM, first - 1, by = FR_GAP_STEP)
  ze <- z_quant(tgs[[1]], q)
  f <- fit_M3(R$eng, B_old[[pid]], rep(list(P_old[[pid]]), AMAX), mesh, BIRTH,
              d_grid = dgrid, e_grid = egrid, z_e = ze, T_inv = T_INV)
  f$z_e <- ze; f$model <- paste0("gap_", "q", q * 100)
  sh <- gap_age_shares(f, R, pid)
  qaic <- -2 * f$ll / ch + 2 * 5
  qi <- q_interval(f$profile, ch)
  qe <- q_interval(f$profile_e |> rename(d = e), ch)
  list(row = tibble(pop = LABELS[[pid]], threshold = paste0("q", q * 100), z_e_cm = ze,
                    loss_year = f[["e"]], loss_lo_q = qe[1], loss_hi_q = qe[2], pulse_year = f$d, pulse_lo_q = qi[1], pulse_hi_q = qi[2],
                    fraction_lost = f$pi, dQAIC_vs_M1 = qaic - m1$QAIC,
                    dQAIC_vs_best_main = qaic - best$QAIC, best_main_model = best$model,
                    M1_pulse_year = d1, older20 = sh[2], older30 = sh[3]),
       fit = f)
}, mc.cores = FR_CORES)
gap_fits <- lapply(gap_rows, `[[`, "fit"); names(gap_fits) <- paste(gap_jobs$pid, gap_jobs$q)
gap_rows <- lapply(gap_rows, `[[`, "row")
gap_test <- bind_rows(gap_rows)
write_csv(gap_test, file.path(OUT, "gap_test.csv"))
print(as.data.frame(gap_test |> mutate(across(where(is.numeric), ~ round(.x, 3)))))

# ============================================================
# 7. UNCERTAINTY REPLICATES
# ============================================================
# With FR_KERNEL = "ipm" the old-stand kernel of replicate b is posterior draw b
# of the IPM kernel; the known-age stand (and the lm rates used to transfer it
# to 50 m) are resampled by individual. With FR_KERNEL = "simple" the old-stand
# rates are also refitted to individuals resampled with replacement. Each
# replicate rebuilds the kernels and refits M0_dev, M1 and M2. Reports how often
# each wins and the spread of its date. M3 and M0_old are left out for
# speed (M3 never needs the die-off except where the table above says so).

boot_ids <- function(tr) {
  ids <- unique(tr$id); pick <- sample(ids, replace = TRUE)
  bind_rows(lapply(seq_along(pick), function(i) tr[tr$id == pick[i], ] |> mutate(id = i)))
}
one_boot <- function(b) {
  set.seed(123 + b)
  vo27 <- fit_vital_rates(boot_ids(tr_old27))
  vy   <- fit_vital_rates(boot_ids(tr_cleared), use_age = TRUE, age_range = AGE_RANGE)
  vold <- list(sp27 = vo27, sp50 = fit_vital_rates(boot_ids(tr_sp50)),
               zost = fit_vital_rates(boot_ids(tr_zost)))
  bind_rows(lapply(names(TARGETS), function(pid) {
    Po <- if (FR_KERNEL == "ipm") {
      IPMK$P_draws[[pid]][[(b - 1) %% length(IPMK$P_draws[[pid]]) + 1]]
    } else make_P(vold[[pid]], mesh)
    Bo <- make_basis(rep(list(Po), AMAX), c0)
    Pd <- kernels_by_stand_age(vold[[pid]],
                               if (pid == "sp27") vy else transfer_vital_rates(vold[[pid]], vy, vo27),
                               mesh, A1, FR_A2, Po = Po)
    tgs <- TARGETS[[pid]]; first <- min(sapply(tgs, `[[`, "year")); dg <- D_GRID[D_GRID < first]
    eng <- prep_engine(Bo, tgs, mesh, BIRTH)
    fs <- list(M0_dev = fit_M0_dev(Pd, c0, tgs, mesh, BIRTH, dg, T_INV),
               M1 = fit_model("M1", eng, BIRTH, dg, T_INV),
               M2 = fit_model("M2", eng, BIRTH, dg, T_INV))
    do_gap <- b <= FR_NBOOT_GAP && pid %in% c("sp27", "zost")
    if (do_gap) {
      gg <- seq(1960, first - 1, by = 2)
      fs$gap_q50 <- fit_M3(eng, Bo, rep(list(Po), AMAX), mesh, BIRTH, d_grid = gg, e_grid = gg,
                           z_e = z_quant(tgs[[1]], 0.5), T_inv = T_INV)
    }
    aic <- sapply(fs, `[[`, "aic")
    tibble(rep = b, pop = LABELS[[pid]], with_gap = do_gap, best_model = names(fs)[which.min(aic)],
           d_M0_dev = fs$M0_dev$d, d_M1 = fs$M1$d, d_M2 = fs$M2$d,
           d_gap = if (do_gap) fs$gap_q50$d else NA_real_,
           e_gap = if (do_gap) fs$gap_q50[["e"]] else NA_real_,
           pi_gap = if (do_gap) fs$gap_q50$pi else NA_real_)
  }))
}
boot <- list()
if (FR_NBOOT > 0) {
  RNGkind("L'Ecuyer-CMRG"); set.seed(123)
  message("bootstrap: ", FR_NBOOT, " replicates on ", FR_CORES, " cores")
  boot <- parallel::mclapply(seq_len(FR_NBOOT), one_boot, mc.cores = FR_CORES, mc.set.seed = TRUE)
  ok <- !sapply(boot, inherits, "try-error")
  if (any(!ok)) warning(sum(!ok), " bootstrap replicates failed and were dropped")
  boot <- boot[ok]
}
if (length(boot)) {
  boot <- bind_rows(boot)
  write_csv(boot, file.path(OUT, "bootstrap_replicates.csv"))
  q <- function(x, p) unname(quantile(x, p))
  boot_summary <- boot |> group_by(pop) |>
    summarise(n = n(), wins_M0_dev = mean(best_model == "M0_dev"),
              wins_M1 = mean(best_model == "M1"), wins_M2 = mean(best_model == "M2"),
              d_M0_dev = sprintf("%d [%d-%d]", as.integer(median(d_M0_dev)), as.integer(q(d_M0_dev, .025)), as.integer(q(d_M0_dev, .975))),
              d_M1 = sprintf("%d [%d-%d]", as.integer(median(d_M1)), as.integer(q(d_M1, .025)), as.integer(q(d_M1, .975))),
              .groups = "drop")
  write_csv(boot_summary, file.path(OUT, "bootstrap_summary.csv"))
  gb <- boot |> filter(with_gap)
  if (nrow(gb)) {
    boot_gap <- gb |> group_by(pop) |>
      summarise(n = n(), wins_gap = mean(best_model == "gap_q50"), wins_M0_dev = mean(best_model == "M0_dev"),
                wins_M1 = mean(best_model == "M1"), wins_M2 = mean(best_model == "M2"),
                pulse_year = sprintf("%d [%d-%d]", as.integer(median(d_gap)), as.integer(q(d_gap, .025)), as.integer(q(d_gap, .975))),
                loss_year = sprintf("%d [%d-%d]", as.integer(median(e_gap)), as.integer(q(e_gap, .025)), as.integer(q(e_gap, .975))),
                fraction_lost = sprintf("%.2f [%.2f-%.2f]", median(pi_gap), q(pi_gap, .025), q(pi_gap, .975)),
                .groups = "drop")
    write_csv(boot_gap, file.path(OUT, "bootstrap_gap_summary.csv"))
    print(as.data.frame(boot_gap))
  }
  print(as.data.frame(boot_summary))
}

# ============================================================
# 8. FIGURES (no titles inside; captions in figure_captions.md)
# ============================================================


figA <- bind_rows(lapply(names(recon), function(pid) {
  R <- recon[[pid]]
  bind_rows(lapply(c("M0_dev", "M1", "M2"), function(mn) {
    f <- R$fits[[mn]]
    bind_rows(lapply(seq_along(R$eng), function(k) {
      e <- R$eng[[k]]
      tibble(pop = LABELS[[pid]], target = e$label, mid = (e$lo + e$hi) / 2,
             width = e$hi - e$lo, observed = e$n / sum(e$n),
             predicted = pred_for(f, R, k), model = mn)
    }))
  }))
}))
pA <- ggplot(figA, aes(mid)) +
  geom_rect(data = distinct(figA, target, mid, width, observed),
            aes(xmin = mid - 0.45 * width, xmax = mid + 0.45 * width, ymin = 0, ymax = observed),
            fill = "grey78", inherit.aes = FALSE) +
  geom_line(aes(y = predicted, colour = model), linewidth = 0.7) +
  scale_colour_manual(values = c(M0_dev = "#D55E00", M1 = "#4E19B0", M2 = "#009E73")) +
  facet_wrap(~ target, scales = "free_y", ncol = 3) +
  labs(x = "Main-axis length (cm)", y = "Proportion", colour = NULL) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "figA_fit_to_all_anchors.pdf"), pA, width = 9, height = 10)

figB <- bind_rows(lapply(names(recon), function(pid) {
  R <- recon[[pid]]
  bind_rows(lapply(R$fits, function(f)
    tibble(pop = LABELS[[pid]], model = f$model, year = BIRTH, r = f$r / max(f$r),
           dAIC = R$table$dAIC[R$table$model == f$model])))
})) |> filter(year >= 1900) |>
  mutate(model = paste0(model, " (dAIC ", round(dAIC, 1), ")"))
pB <- ggplot(figB, aes(year, r)) + geom_step(colour = "#4E19B0") +
  facet_wrap(pop ~ model, ncol = 5) +
  geom_vline(xintercept = T_INV, linetype = 2, colour = "grey50") +
  labs(x = "Birth year", y = "Relative recruitment") + theme_bw(base_size = 7)
ggsave(file.path(OUT, "figB_recruitment_histories.pdf"), pB, width = 12, height = 7)

figC <- bind_rows(lapply(names(recon), function(pid) {
  R <- recon[[pid]]
  bind_rows(lapply(R$fits, function(f) f$profile |> mutate(pop = LABELS[[pid]], model = f$model)))
})) |> group_by(pop) |> mutate(dll = ll - max(ll)) |> ungroup()
pC <- ggplot(figC, aes(d, pmax(dll, -30), colour = model)) + geom_line() +
  geom_hline(yintercept = -1.92, linetype = 2) + facet_wrap(~ pop, ncol = 1) +
  labs(x = "Year d (reset / pulse / level change)", y = "Log-likelihood relative to best model") +
  theme_bw(base_size = 9)
ggsave(file.path(OUT, "figC_profiles.pdf"), pC, width = 7, height = 8)

writeLines(c(
  "# Figure captions, PopulationReconstruction.R (Results/reconstruction)",
  "",
  paste0("**figA_fit_to_all_anchors.pdf.** Observed size distributions (grey bars; individuals >= ", FR_ZMIN, " cm) at every anchor, and the distributions predicted by the maximum-likelihood history under M0_dev (reset, developing-stand kernel), M1 (pulse over survivors) and M2 (continuous recruitment with a level change). Census panels show the individuals tagged in 2001 only, and their predicted curves include the census detection curve (census_z50 in model_comparison.csv). One history per stand must fit all of its anchors at once."),
  "",
  "**figB_recruitment_histories.pdf.** Maximum-likelihood recruitment history under each model, scaled to its maximum. Dashed line: switch to the invaded recruitment regime (1989). dAIC relative to the best model for that stand.",
  "",
  "**figC_profiles.pdf.** Profile log-likelihood of the key year d for each model, relative to the best model for that stand. Points above the dashed line (-1.92) form each model's approximate 95 % interval."
), file.path(OUT, "figure_captions.md"))

# ---- Figure S6: stand history (fig5_stand_history) ----
# (a) observed size structure (bars, individuals >= FR_ZMIN) at the first
#     published survey and at the last census, with the structure predicted
#     by each stand's best-supported history (solid) and by a recruitment
#     pulse without any loss of individuals (M1, dashed);
# (b) the reconstructed recruitment history under the best-supported
#     history; tick = year of the loss of large individuals. Shaded: 1989 onwards
#     (W. setacea recorded). Colours follow the manuscript palette.
sp_col <- c("G. montagnei 27m" = "#9B6FE8", "G. montagnei 50m" = "#4E19B0",
            "E. zosteroides 50m" = "#8A8205")
best_fit <- function(pid) {
  g <- gap_test |> filter(pop == LABELS[[pid]], threshold == "q50")
  if (nrow(g) && g$dQAIC_vs_best_main < -2) gap_fits[[paste(pid, 0.5)]] else
    recon[[pid]]$fits[[recon[[pid]]$table$model[1]]]
}
lab_best <- "Best-supported history"; lab_m1 <- "Recruitment pulse, no loss of individuals"
f5a <- bind_rows(lapply(names(recon), function(pid) {
  R <- recon[[pid]]; ks <- c(1, length(R$eng))
  fl <- list(best = best_fit(pid), m1 = R$fits$M1)
  bind_rows(lapply(names(fl), function(mn) bind_rows(lapply(ks, function(k) {
    e <- R$eng[[k]]
    tibble(pop = LABELS[[pid]], anchor = sub(".*(\\d{4}).*", "\\1", e$label),
           kind = ifelse(grepl("census", e$label), "census", "quadrats"),
           mid = (e$lo + e$hi) / 2, width = e$hi - e$lo, observed = e$n / sum(e$n),
           predicted = pred_for(fl[[mn]], R, k),
           model = ifelse(mn == "best", lab_best, lab_m1))
  }))))
})) |> mutate(pop = factor(pop, levels = names(sp_col)),
              panel = paste0(pop, ", ", anchor, " (", kind, ")"),
              model = factor(model, levels = c(lab_best, lab_m1)))
f5a$panel <- factor(f5a$panel, levels = unique(f5a$panel[order(f5a$pop, f5a$anchor)]))
p5a <- ggplot(f5a, aes(mid)) +
  geom_rect(data = distinct(f5a, panel, pop, mid, width, observed),
            aes(xmin = mid - 0.45 * width, xmax = mid + 0.45 * width, ymin = 0, ymax = observed),
            fill = "grey82", inherit.aes = FALSE) +
  geom_line(aes(y = predicted, colour = pop, linetype = model), linewidth = 0.6) +
  scale_colour_manual(values = sp_col, guide = "none") +
  scale_linetype_manual(values = c("solid", "22")) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  labs(x = "Main-axis length (cm)", y = "Proportion of individuals", linetype = NULL) +
  theme_classic(base_size = 8) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(hjust = 0, face = "italic"))
f5b <- bind_rows(lapply(names(recon), function(pid) {
  f <- best_fit(pid)
  tibble(pop = LABELS[[pid]], year = BIRTH, r = f$r / max(f$r),
         loss = if (!is.null(f[["e"]])) f[["e"]] else NA_real_)
})) |> filter(year >= 1940, year <= 2001) |> mutate(pop = factor(pop, levels = names(sp_col)))
p5b <- ggplot(f5b, aes(year, r, colour = pop)) +
  annotate("rect", xmin = T_INV, xmax = 2001, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_step(linewidth = 0.5) +
  geom_point(data = distinct(filter(f5b, !is.na(loss)), pop, loss), aes(x = loss, y = 1.08),
             shape = 25, size = 1.8, fill = "black", colour = "black", inherit.aes = FALSE) +
  scale_colour_manual(values = sp_col, guide = "none") +
  scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.5, 1)) +
  facet_wrap(~ pop, ncol = 1) +
  labs(x = "Year of recruitment", y = "Relative recruitment") +
  theme_classic(base_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(hjust = 0, face = "italic"))
if (requireNamespace("patchwork", quietly = TRUE)) {
  p5 <- patchwork::wrap_plots(p5a, p5b, widths = c(2, 1)) +
    patchwork::plot_annotation(tag_levels = "a")
  ggsave(file.path(OUT, "fig5_stand_history.pdf"), p5, width = 7.2, height = 6.5)
  ggsave(file.path(OUT, "fig5_stand_history.png"), p5, width = 7.2, height = 6.5, dpi = 300)
}

save(recon, model_table, ctrl, ctrl_models, gap_test, gap_fits, file = file.path(OUT, "reconstruction.RData"))
message("Done. Outputs in ", OUT)
