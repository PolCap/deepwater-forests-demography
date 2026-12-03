# --------------------------------------------------------------------------------------- #
# - FILE NAME:   reconstruction_fn.R
# - DATE:        28/09/2026
# - DESCRIPTION: Functions for the reconstruction of stand history
#                (Code/PopulationReconstruction.R). Nothing here reads data or writes
#                files; source this, then call the functions.
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #
#
# The model in one paragraph
#   An individual born in year b enters at the recruit size distribution c(z) and
#   is projected yearly by a survival-and-growth kernel. In a CLOSED stand
#   the kernel is the old-stand one at every age, so a cohort of age a has
#   the same size distribution B[, a] = P^a c whatever year it was born, and
#   the stand in year t is linear in the recruitment history r(b):
#
#       N(t) = sum_b  r(b) * B[, t - b]
#
#   After a RESET the kernel instead depends on time since the reset (the
#   known-age stand grows faster, and slows as it develops), handled by
#   prep_engine_dev(). Each history model (M0 reset, M1 pulse over
#   survivors, M2 continuous with a level change, M3 = M1 + a size-selective
#   die-off) is a parametric form for r(b), scored against EVERY observed
#   size distribution at once with a multinomial likelihood.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readxl); library(readr)
})

# ------------------------------------------------------------
# 0. Data helpers
# ------------------------------------------------------------

# Hand-entered sheets contain "?" and comma decimals ("29,5"). Convert
# commas first, then NA anything that is not a number.
as_size <- function(x) {
  x <- gsub(",", ".", as.character(x), fixed = TRUE)
  x[!grepl("^\\s*-?[0-9.]+\\s*$", x) | is.na(x)] <- NA_character_
  as.numeric(x)
}

# Wide sheet (one row = one individual) -> long. The ROW INDEX is the individual key:
# paste0(Num, Marca, Rectangle) is not unique in these sheets.
wide_to_long <- function(df, year_cols, group_col) {
  df |>
    mutate(id = row_number(), group = .data[[group_col]]) |>
    select(id, group, all_of(year_cols)) |>
    mutate(across(all_of(year_cols), as_size)) |>
    pivot_longer(all_of(year_cols), names_to = "year", values_to = "size") |>
    mutate(year = as.integer(sub("\\.0$", "", year)))
}

# Long -> annual transitions. An individual seen at t and t+1 survives. An individual
# seen at t and never again, with t before the last census, dies at t -> t+1
# (lost tags are therefore counted as deaths, as in the main pipeline).
# An individual that is missing at t+1 but reappears later contributes nothing
# for that interval.
make_transitions <- function(long) {
  last_census <- max(long$year)
  long |>
    arrange(id, year) |>
    group_by(id) |>
    mutate(ok = !is.na(size) & size > 0,
           last_seen = suppressWarnings(max(year[ok]))) |>
    mutate(sizeNext = lead(size), okNext = lead(ok)) |>
    ungroup() |>
    filter(ok, year < last_census) |>
    mutate(surv = case_when(okNext %in% TRUE ~ 1L,
                            year == last_seen ~ 0L,
                            TRUE ~ NA_integer_),
           sizeNext = ifelse(surv == 1L, sizeNext, NA_real_)) |>
    filter(!is.na(surv)) |>
    select(id, group, year, size, sizeNext, surv)
}

# ------------------------------------------------------------
# 1. Vital rates as closures mu(z, a), sd(z, a), s(z, a)
# ------------------------------------------------------------
# Growth: sizeNext ~ size (+ age), Gaussian.
# Growth SD: log|residual| ~ size; E[log|e|] = log(sd) - 0.635 for a normal.
# Survival: logistic, surv ~ size (+ age).
# If use_age = TRUE the age term is kept, and age is clamped to the range
# the data cover (no extrapolation beyond the oldest observed age).

fit_vital_rates <- function(tr, use_age = FALSE, age_range = NULL) {
  g_form <- if (use_age) sizeNext ~ size + age else sizeNext ~ size
  s_form <- if (use_age) surv ~ size + age else surv ~ size
  gdat <- tr[tr$surv == 1, ]
  mg <- lm(g_form, data = gdat)
  ms <- lm(log(abs(resid(mg)) + 1e-3) ~ size, data = gdat)
  mv <- glm(s_form, family = binomial, data = tr)
  cg <- coef(mg); cs <- coef(ms); cv <- coef(mv)
  clamp <- function(a) {
    if (is.null(age_range)) return(a)
    pmin(pmax(a, age_range[1]), age_range[2])
  }
  list(
    mu = function(z, a = 0) cg[1] + cg[2] * z + (if (use_age) cg[3] * clamp(a) else 0),
    sd = function(z, a = 0) exp(cs[1] + cs[2] * z + 0.635),
    s  = function(z, a = 0) plogis(cv[1] + cv[2] * z + (if (use_age) cv[3] * clamp(a) else 0)),
    coef = list(growth = cg, growth_sd = cs, surv = cv),
    use_age = use_age, n_growth = nrow(gdat), n_surv = nrow(tr))
}

# "Transfer" a young-vs-old difference estimated at one site onto another
# site's old-stand rates: mu_new(z,a) = mu_target(z) + [mu_y(z,a) - mu_o(z)],
# and the same on the logit scale for survival. Used ONLY as a sensitivity
# run for the 50 m stands, which have no known-age cohort of their own.
transfer_vital_rates <- function(target_old, source_young, source_old) {
  list(
    mu = function(z, a = 0) target_old$mu(z) + (source_young$mu(z, a) - source_old$mu(z)),
    sd = function(z, a = 0) target_old$sd(z),
    s  = function(z, a = 0) plogis(qlogis(target_old$s(z)) +
                                     qlogis(source_young$s(z, a)) - qlogis(source_old$s(z))),
    use_age = TRUE)
}

# ------------------------------------------------------------
# 2. Kernels
# ------------------------------------------------------------

make_mesh <- function(L = 0, U = 60, m = 120) {
  h <- (U - L) / m
  list(y = L + h * (seq_len(m) - 0.5), h = h, m = m, L = L, U = U)
}

# P[i, j] = s(z_j) * g(z_i | z_j). Growth columns are renormalised inside
# [L, U] so nothing is evicted by the mesh; mortality comes only from s.
make_P <- function(vr, mesh, a = 0) {
  y <- mesh$y
  mu <- vr$mu(y, a); sg <- vr$sd(y, a); s <- vr$s(y, a)
  G <- outer(y, seq_along(y), function(zi, j) dnorm(zi, mu[j], sg[j]))
  G <- sweep(G, 2, pmax(colSums(G), 1e-300), "/")
  sweep(G, 2, s, "*")
}

# Kernels for a DEVELOPING stand, indexed by stand age (years since the
# substrate was cleared), P[[k + 1]] for k = 0 .. A2:
#   k <= A1      : known-age-stand kernel at stand age k
#   A1 < k < A2  : linear blend from that kernel (at A1) to the old stand's
#   k >= A2      : old-stand kernel (the last element)
# The switch is stand age, not individual age: the old 27 m stand shows no
# growth trend over 2001-2015 at a given size, while the known-age stand
# slows by ~0.2 cm/yr per year since clearing. An individual recruited into an
# already-closed stand therefore gets the old-stand kernel at any age.
# Po: old-stand kernel as a matrix (by default the simple lm/glm kernel;
# PopulationReconstruction.R passes the survival-growth kernel of the main IPM).
kernels_by_stand_age <- function(old, young, mesh, A1 = 20, A2 = 35,
                                 Po = make_P(old, mesh)) {
  lapply(0:A2, function(k) {
    w <- if (k <= A1) 1 else if (k >= A2) 0 else (A2 - k) / (A2 - A1)
    if (w == 0) return(Po)
    w * make_P(young, mesh, a = min(k, A1)) + (1 - w) * Po
  })
}

# Cohort basis: B[, a + 1] = size distribution of a unit cohort at age a.
make_basis <- function(Plist, c0) {
  amax <- length(Plist)
  B <- matrix(0, length(c0), amax + 1)
  B[, 1] <- c0
  for (a in seq_len(amax)) B[, a + 1] <- Plist[[a]] %*% B[, a]
  B
}

recruit_dist <- function(mesh, mean = 1.5, sd = 0.8) {
  d <- dnorm(mesh$y, mean, sd); d / sum(d)
}

# ------------------------------------------------------------
# 3. Targets: observed distributions, binned, with likelihood weights
# ------------------------------------------------------------
# Each target: year, lower/upper bin edges, observed counts, weight.
# Bins below zmin are dropped from BOTH observed and predicted: small individuals
# are detected very differently by scraped quadrats and permanent plots,
# and truncating is safer than modelling detection with no data for it.

target_from_sizes <- function(sizes, year, weight = 1, zmin = 4, U = 60,
                              width = 2, label = "") {
  edges <- seq(zmin, U, by = width)
  cnt <- as.vector(table(cut(sizes[sizes >= zmin & sizes < U], edges, right = FALSE)))
  list(year = year, lo = head(edges, -1), hi = edges[-1], n = cnt,
       weight = weight, label = label)
}

target_from_hist <- function(h, year, weight = 1, zmin = 4, label = "") {
  h <- h[h$size_class_cm >= zmin, ]
  list(year = year, lo = h$size_class_cm - h$class_width_cm / 2,
       hi = h$size_class_cm + h$class_width_cm / 2,
       n = round(h$freq_pct / 100 * h$n), weight = weight, label = label)
}

# A census that follows the individuals tagged in its first year contains no
# individual born after that year (new recruits were only sporadically added).
# Such targets carry max_birth; cohorts born later are excluded from their
# prediction. Quadrat surveys have no max_birth: they sample the stand.
born_ok <- function(tg, birth_years) {
  if (is.null(tg$max_birth)) rep(TRUE, length(birth_years)) else birth_years <= tg$max_birth
}

# Detection in the tagged census. Scraped quadrats find small individuals that
# a permanent-plot census misses (and the 2001 tagging will have favoured
# established individuals), so census targets get a detection curve
# p(z) = plogis((z - z50) / slope) applied to the predicted bins. z50 = NA
# means perfect detection. Quadrat targets are left untouched.
set_detection <- function(targets, z50, slope = 1) {
  lapply(targets, function(tg) {
    tg$det <- if (is.null(tg$max_birth) || is.na(z50)) NULL else
      plogis(((tg$lo + tg$hi) / 2 - z50) / slope)
    tg
  })
}

# Matrix that sums mesh cells into a target's bins
bin_matrix <- function(tg, mesh) {
  t(sapply(seq_along(tg$lo), function(k)
    as.numeric(mesh$y >= tg$lo[k] & mesh$y < tg$hi[k])))
}

# ------------------------------------------------------------
# 4. The fitting engine
# ------------------------------------------------------------
# prep_engine() precomputes, for every target year t, the matrix Bt whose
# column for birth year b is B[, t - b + 1] (zero outside 0..amax), already
# collapsed to the target's bins. Scoring a history is then one
# matrix-vector product per target.

prep_engine <- function(B, targets, mesh, birth_years, Plist = NULL) {
  amax <- ncol(B) - 1
  lapply(targets, function(tg) {
    M <- bin_matrix(tg, mesh)
    ages <- tg$year - birth_years
    Bt <- matrix(0, nrow(B), length(birth_years))
    ok <- ages >= 0 & ages <= amax & born_ok(tg, birth_years)
    Bt[, ok] <- B[, ages[ok] + 1]
    c(tg, list(Bb = M %*% Bt, M = M, ages = ages))
  })
}

loglik_history <- function(r, eng, extra = NULL) {
  ll <- 0
  for (k in seq_along(eng)) {
    e <- eng[[k]]
    pred <- as.vector(e$Bb %*% r)
    if (!is.null(extra) && !is.null(extra[[k]])) pred <- pred - extra[[k]]
    pred <- pmax(pred, 0)
    if (!is.null(e$det)) pred <- pred * e$det
    tot <- sum(pred)
    if (!is.finite(tot) || tot <= 0) return(-1e10)
    p <- pmax(pred / tot, 1e-10)
    ll <- ll + e$weight * sum(e$n * log(p))
  }
  ll
}

# ---- recruitment-history models ----
# All histories are relative (the likelihood uses shape only), so the
# baseline level is fixed at 1 and the free parameters are log-ratios.
# T_inv = year recruitment is assumed to switch to the invaded regime.

hist_M0 <- function(by, d, th, T_inv, w = 3) {  # reset at d
  # nothing before d; a w-yr settlement pulse (level 1); then a free
  # post-pulse level exp(th[1]), switching to exp(th[2]) from T_inv
  r <- ifelse(by < d, 0, ifelse(by < T_inv, exp(th[1]), exp(th[2])))
  r[by >= d & by < d + w] <- 1
  r
}
hist_M1 <- function(by, d, th, T_inv, w = 3) {  # pulse over survivors
  r <- ifelse(by < T_inv, 1, exp(th[2]))
  pulse <- by >= d & by < d + w
  r[pulse] <- r[pulse] + exp(th[1])
  r
}
hist_M2 <- function(by, d, th) {               # continuous, drop at d
  ifelse(by < d, 1, exp(th[1]))
}

MODELS <- list(
  M0 = list(n_theta = 2, k = 3, fn = function(by, d, th, T_inv) hist_M0(by, d, th, T_inv)),
  M1 = list(n_theta = 2, k = 3, fn = function(by, d, th, T_inv) hist_M1(by, d, th, T_inv)),
  M2 = list(n_theta = 1, k = 2, fn = function(by, d, th, T_inv) hist_M2(by, d, th))
)

# Fit one model: profile over the integer year d, optimise the log-ratios
# at each d. Returns the full profile, the best fit and an approximate
# 95 % profile interval for d (2 * delta logL <= 3.84).
fit_model <- function(model, eng, birth_years, d_grid, T_inv, bounds = c(-8, 8)) {
  mod <- MODELS[[model]]
  prof <- lapply(d_grid, function(d) {
    f <- function(th) -loglik_history(mod$fn(birth_years, d, th, T_inv), eng)
    best <- NULL
    for (st in list(rep(0, mod$n_theta), rep(2, mod$n_theta), rep(-2, mod$n_theta))) {
      o <- if (mod$n_theta == 1) {
        oo <- optimize(f, bounds); list(par = oo$minimum, value = oo$objective)
      } else optim(st, f, method = "L-BFGS-B", lower = bounds[1], upper = bounds[2])
      if (is.null(best) || o$value < best$value) best <- o
      if (mod$n_theta == 1) break
    }
    list(d = d, ll = -best$value, th = best$par)
  })
  ll <- sapply(prof, `[[`, "ll")
  ib <- which.max(ll)
  inside <- d_grid[2 * (max(ll) - ll) <= 3.84]
  list(model = model, profile = tibble(d = d_grid, ll = ll),
       d = d_grid[ib], ll = ll[ib], theta = prof[[ib]]$th,
       d_lo = min(inside), d_hi = max(inside),
       aic = -2 * ll[ib] + 2 * mod$k,
       r = mod$fn(birth_years, d_grid[ib], prof[[ib]]$th, T_inv))
}

# ---- M3: M1 plus a size-selective die-off in year e ----
# A fraction pi of individuals larger than z_e die between census e and e + 1.
# Because everything is linear, the die-off enters as a subtraction:
# for targets after e, subtract pi * (propagated large-individual part of every
# cohort alive at e). Those propagated parts are precomputed per e.
prep_event <- function(eng, B, Plist, mesh, birth_years, e, z_e) {
  amax <- ncol(B) - 1
  big <- as.numeric(mesh$y > z_e)
  lapply(eng, function(tg) {
    if (tg$year <= e) return(NULL)
    D <- matrix(0, nrow(B), length(birth_years))
    for (j in seq_along(birth_years)) {
      a_e <- e - birth_years[j]; a_t <- tg$year - birth_years[j]
      if (a_e < 0 || a_t > amax || !born_ok(tg, birth_years[j])) next
      v <- B[, a_e + 1] * big
      if (a_t > a_e) for (a in a_e:(a_t - 1)) v <- Plist[[a + 1]] %*% v
      D[, j] <- v
    }
    tg$M %*% D
  })
}

fit_M3 <- function(eng, B, Plist, mesh, birth_years, d_grid, e_grid, z_e, T_inv) {
  best <- NULL; prof <- list()
  for (e in e_grid) {
    Dev <- prep_event(eng, B, Plist, mesh, birth_years, e, z_e)
    for (d in d_grid) {
      f <- function(p) {
        r <- hist_M1(birth_years, d, p[1:2], T_inv)
        extra <- lapply(Dev, function(D) if (is.null(D)) NULL else plogis(p[3]) * as.vector(D %*% r))
        -loglik_history(r, eng, extra)
      }
      o <- optim(c(0, 0, 0), f, method = "L-BFGS-B", lower = c(-8, -8, -6), upper = c(8, 8, 6))
      prof[[length(prof) + 1]] <- tibble(e = e, d = d, ll = -o$value)
      if (is.null(best) || -o$value > best$ll)
        best <- list(e = e, d = d, ll = -o$value, theta = o$par[1:2], pi = plogis(o$par[3]))
    }
  }
  prof <- bind_rows(prof)
  pd <- prof |> group_by(d) |> summarise(ll = max(ll), .groups = "drop")
  inside <- pd$d[2 * (max(pd$ll) - pd$ll) <= 3.84]
  pe <- prof |> group_by(e) |> summarise(ll = max(ll), .groups = "drop")
  c(best, list(model = "M3", profile = pd, profile_e = pe, surface = prof,
               d_lo = min(inside), d_hi = max(inside),
               aic = -2 * best$ll + 2 * 5,
               r = hist_M1(birth_years, best$d, best$theta, T_inv)))
}

# ---- M0 with a developing-stand kernel ----
# After a reset in year d, the kernel in year tau is Pdev[[stand age + 1]]
# with stand age = tau - d (capped at the last, old-stand element). The
# kernel sequence depends on d, so the basis is rebuilt for every d.
prep_engine_dev <- function(d, Pdev, c0, targets, mesh, birth_years) {
  K <- length(Pdev)
  t_max <- max(sapply(targets, `[[`, "year"))
  cols <- lapply(targets, function(tg) matrix(0, length(c0), length(birth_years)))
  for (j in which(birth_years >= d & birth_years <= t_max)) {
    v <- c0
    for (tau in birth_years[j]:t_max) {
      for (k in seq_along(targets))
        if (targets[[k]]$year == tau && born_ok(targets[[k]], birth_years[j])) cols[[k]][, j] <- v
      if (tau < t_max) v <- Pdev[[min(tau - d, K - 1) + 1]] %*% v
    }
  }
  lapply(seq_along(targets), function(k) {
    M <- bin_matrix(targets[[k]], mesh)
    c(targets[[k]], list(Bb = M %*% cols[[k]], M = M))
  })
}

fit_M0_dev <- function(Pdev, c0, targets, mesh, birth_years, d_grid, T_inv, bounds = c(-8, 8)) {
  prof <- lapply(d_grid, function(d) {
    eng <- prep_engine_dev(d, Pdev, c0, targets, mesh, birth_years)
    f <- function(th) -loglik_history(hist_M0(birth_years, d, th, T_inv), eng)
    best <- NULL
    for (st in list(c(0, 0), c(2, 2), c(-2, -2))) {
      o <- optim(st, f, method = "L-BFGS-B", lower = bounds[1], upper = bounds[2])
      if (is.null(best) || o$value < best$value) best <- o
    }
    list(d = d, ll = -best$value, th = best$par)
  })
  ll <- sapply(prof, `[[`, "ll"); ib <- which.max(ll)
  inside <- d_grid[2 * (max(ll) - ll) <= 3.84]
  d <- d_grid[ib]
  list(model = "M0_dev", profile = tibble(d = d_grid, ll = ll), d = d, ll = ll[ib],
       theta = prof[[ib]]$th, d_lo = min(inside), d_hi = max(inside),
       aic = -2 * ll[ib] + 2 * 3,
       r = hist_M0(birth_years, d, prof[[ib]]$th, T_inv),
       eng = prep_engine_dev(d, Pdev, c0, targets, mesh, birth_years))
}

# ------------------------------------------------------------
# 5. Derived quantities
# ------------------------------------------------------------

# Share of individuals (>= zmin) older than each age threshold in year t,
# under a fitted history r.
age_shares <- function(r, B, birth_years, t, mesh, zmin = 4, thresholds = c(10, 20, 30)) {
  amax <- ncol(B) - 1
  ages <- t - birth_years
  ok <- ages >= 0 & ages <= amax
  keep <- mesh$y >= zmin
  n_by_cohort <- sapply(which(ok), function(j) r[j] * sum(B[keep, ages[j] + 1]))
  tot <- sum(n_by_cohort)
  sapply(thresholds, function(th) sum(n_by_cohort[ages[ok] > th]) / tot)
}

# Same, for a fitted M0_dev (its basis depends on d): uses the engine of
# the anchor target, whose Bb columns are already per birth year.
age_shares_eng <- function(r, eng_k, birth_years, thresholds = c(10, 20, 30)) {
  n_by <- r * colSums(eng_k$Bb); tot <- sum(n_by)
  ages <- eng_k$year - birth_years
  sapply(thresholds, function(th) sum(n_by[ages > th]) / tot)
}

# Overdispersion. The multinomial treats every individual as an independent
# draw, which quadrat clustering and year-to-year noise violate, so raw
# profile intervals are too narrow. c_hat = residual deviance / df of the
# best model, pooled over its targets with the likelihood weights. (Pearson
# X2 is not used: bins with tiny expected counts, e.g. one 44 cm individual,
# inflate it by an order of magnitude.) Intervals and QAIC then use
# logLik / c_hat.
c_hat_deviance <- function(preds, eng, k_par) {
  dev <- 0; nb <- 0
  for (i in seq_along(eng)) {
    e <- eng[[i]]; N <- sum(e$n); ex <- pmax(N * preds[[i]], 1e-10)
    pos <- e$n > 0
    dev <- dev + e$weight * 2 * sum(e$n[pos] * log(e$n[pos] / ex[pos]))
    nb <- nb + e$weight * (length(e$n) - 1)
  }
  max(1, dev / max(nb - k_par, 1))
}

predicted_dist <- function(r, eng_k) {
  p <- pmax(as.vector(eng_k$Bb %*% r), 0)
  if (!is.null(eng_k$det)) p <- p * eng_k$det
  p / sum(p)
}
