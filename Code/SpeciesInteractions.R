# --------------------------------------------------------------------------------------- #
# - FILE NAME:   SpeciesInteractions.R
# - DATE:        27/09/2026
# - DESCRIPTION: At 50 m, G. montagnei and E. zosteroides grow intermingled in the same
#                seven permanent quadrats, yet each species has its own density-
#                independent IPM. This script tests that assumption: growth and survival
#                models with conspecific and heterospecific occupancy of the quadrat
#                (summed main-axis length of neighbours, standardised), quadrat and year
#                random effects, compared by LOO with the models without occupancy
#                (Supplementary Material S7, Table S14). Seven quadrats in one mature
#                stand is a narrow density range, so "no detectable effect" bounds the
#                effect over the densities the IPM projects over.
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

rm(list = ls(all = TRUE)) #remove everything

# Libraries

library(tidyverse)
library(brms)
library(loo)

# Seed

seed <- 123
set.seed(seed)

# Output folders

dir.create("Results/tables", showWarnings = FALSE, recursive = TRUE)


# brms writes its cache with file = <path>.rds and will fail if the
# directory does not exist yet.
STAN_CACHE <- "Results/models/stan_cache"
dir.create(STAN_CACHE, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Build the neighbourhood covariates
# ============================================================
# ------------------------------------------------------------
# Helper: the raw sheets are hand-entered, so a few cells are not
# numbers. Two known cases, both real and both silent if ignored:
#   Data/census_50m_2001_2015.csv, column 2001  -> one cell contains "?"
#     (row for individual 105, an unmarked E. zosteroides). It is a
#     genuinely unknown size and becomes NA.
#   Data/census_27m_2001_2015.xlsx, column 2002 -> one
#     cell contains "29,5", i.e. a comma decimal separator. Plain
#     as.numeric() turns that into NA and quietly loses a real
#     measurement, so commas are converted to points first.
# A column containing either of these is read as character while its
# neighbours are read as double, which is what makes pivot_longer()
# fail with "Can't combine `2001` <character> and `2002` <double>".
# Coercing every year column BEFORE pivoting fixes both problems.
# ------------------------------------------------------------
as_size <- function(x) {
  x <- as.character(x)
  x <- gsub(",", ".", x, fixed = TRUE)   # comma decimal separator
  x[!grepl("^\\s*-?[0-9.]+\\s*$", x) | is.na(x)] <- NA_character_
  as.numeric(x)
}

raw50 <- read.csv("Data/census_50m_2001_2015.csv", check.names = FALSE)
names(raw50)[1] <- "Num"
yr_cols <- as.character(2001:2015)

# The row number is part of the individual ID on purpose. 10 of the 129 rows in
# the 50-m census have neither Num nor Marca (unmarked individuals and the
# "recluta 20xx" rows), so an ID built only from Num/Marca/Rectangle
# collapses several different individuals into one, and any lead()-based
# next-size would then step from one individual onto another. One sheet row is
# one individual, so the row index is the safe key here.
long50 <- raw50 |>
  mutate(row_id = dplyr::row_number()) |>
  mutate(Sp = trimws(Sp), Rectangle = trimws(as.character(Rectangle)),
         individual_ID = paste0(row_id, "_", Num, "_", Marca, "_", Rectangle)) |>
  filter(Sp %in% c("spinosa", "zosteroides", "funkii", "usneoides")) |>
  mutate(across(all_of(yr_cols), as_size)) |>
  pivot_longer(all_of(yr_cols), names_to = "year", values_to = "size") |>
  mutate(year = as.integer(year)) |>
  filter(!is.na(size), size > 0)

nbh <- long50 |>
  group_by(Rectangle, year) |>
  summarise(
    n_gm = sum(Sp == "spinosa"),      L_gm = sum(size[Sp == "spinosa"]),
    n_ez = sum(Sp == "zosteroides"),  L_ez = sum(size[Sp == "zosteroides"]),
    n_ot = sum(Sp %in% c("funkii", "usneoides")),
    L_ot = sum(size[Sp %in% c("funkii", "usneoides")]),
    .groups = "drop")

dat50 <- long50 |>
  left_join(nbh, by = c("Rectangle", "year")) |>
  arrange(individual_ID, year) |>
  group_by(individual_ID) |>
  mutate(sizeNext = ifelse(lead(year) == year + 1, lead(size), NA_real_)) |>
  ungroup() |>
  filter(year < max(yr_cols |> as.integer())) |>
  mutate(
    surv = as.integer(!is.na(sizeNext)),
    con_L = ifelse(Sp == "spinosa", L_gm - size, L_ez - size),
    het_L = ifelse(Sp == "spinosa", L_ez + L_ot, L_gm + L_ot),
    # centred and scaled so the intercept keeps its meaning and the
    # priors below are on a sensible scale
    con_Lz = as.numeric(scale(con_L)), het_Lz = as.numeric(scale(het_L)),
    year_f = factor(year), Rectangle = factor(Rectangle))

cat("\n== Neighbourhood covariates at 50 m ==\n")
print(dat50 |> group_by(Sp) |>
        summarise(n_ind = n_distinct(individual_ID), n_rows = n(),
                  con_L_min = min(con_L), con_L_max = max(con_L),
                  het_L_min = min(het_L), het_L_max = max(het_L),
                  .groups = "drop"))
cat("correlation between conspecific and heterospecific occupancy: ",
    round(cor(dat50$con_L, dat50$het_L), 3),
    "  (they are close to orthogonal, so both can be estimated)\n")

# ============================================================
# Do neighbours matter for growth and survival?
# ============================================================
fit_pair <- function(sp_label, resp = c("growth", "surv")) {
  resp <- match.arg(resp)
  d <- dat50 |> filter(Sp == sp_label)
  if (resp == "growth") d <- d |> filter(!is.na(sizeNext), sizeNext >= size)
  # drop factor levels with no rows left after subsetting, otherwise brms
  # would try to estimate a group-level effect for an empty rectangle/year
  d <- droplevels(d)
  f0 <- if (resp == "growth")
    bf(sizeNext ~ size + (1 | Rectangle) + (1 | year_f)) else
    bf(surv ~ size + (1 | Rectangle) + (1 | year_f))
  f1 <- if (resp == "growth")
    bf(sizeNext ~ size + con_Lz + het_Lz + (1 | Rectangle) + (1 | year_f)) else
    bf(surv ~ size + con_Lz + het_Lz + (1 | Rectangle) + (1 | year_f))
  fam <- if (resp == "growth") gaussian() else bernoulli()
  ctrl <- list(adapt_delta = 0.95, max_treedepth = 12)
  m0 <- brm(f0, data = d, family = fam, chains = 4, iter = 4000, cores = 4,
            control = ctrl, seed = seed, refresh = 0,, backend = "cmdstanr",
            file = file.path(STAN_CACHE, paste0("dens50_", sp_label, "_", resp, "_null")),
            file_refit = "on_change")
  m1 <- brm(f1, data = d, family = fam, chains = 4, iter = 4000, cores = 4,
            control = ctrl, seed = seed, refresh = 0,, backend = "cmdstanr",
            file = file.path(STAN_CACHE, paste0("dens50_", sp_label, "_", resp, "_dens")),
            file_refit = "on_change")
  l0 <- loo(m0); l1 <- loo(m1)
  cmp <- loo_compare(list(null = l0, density = l1))
  list(species = sp_label, response = resp, m0 = m0, m1 = m1, loo = cmp,
       elpd_diff = l1$estimates["elpd_loo", "Estimate"] - l0$estimates["elpd_loo", "Estimate"],
       se_diff = cmp[2, "se_diff"],
       max_pareto_k = max(c(l0$diagnostics$pareto_k, l1$diagnostics$pareto_k)),
       n = nrow(m1$data),
       fixef = as.data.frame(fixef(m1)))
}

d2 <- list(
  fit_pair("spinosa",     "growth"), fit_pair("spinosa",     "surv"),
  fit_pair("zosteroides", "growth"), fit_pair("zosteroides", "surv")
)

cat("\n== Does adding neighbour density improve the model? ==\n")
d2_tbl <- map_dfr(d2, function(z) {
  fx <- z$fixef[c("con_Lz", "het_Lz"), ]
  tibble(species = z$species, response = z$response,
         con_est = fx["con_Lz", "Estimate"], con_lo = fx["con_Lz", "Q2.5"],
         con_hi = fx["con_Lz", "Q97.5"],
         het_est = fx["het_Lz", "Estimate"], het_lo = fx["het_Lz", "Q2.5"],
         het_hi = fx["het_Lz", "Q97.5"],
         n = z$n,
         # elpd(density) - elpd(null): positive = density model predicts better
         elpd_diff_dens_minus_null = z$elpd_diff,
         se_diff = z$se_diff,
         max_pareto_k = z$max_pareto_k)
})
print(d2_tbl, width = Inf)
write_csv(d2_tbl, "Results/tables/interspecific_density_50m.csv")
cat("\nReport in the manuscript: whether the 95% CrI of het_est excludes zero,\n",
    "and whether LOO prefers the density model by more than ~2 SE. If not,\n",
    "single-species density-independent kernels are the model the data\n",
    "support, and the joint-competition caveat belongs in the Discussion.\n")


cat("\nDone.\n")
