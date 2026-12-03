# --------------------------------------------------------------------------------------- #
# - FILE NAME:   ipm_fn.R
# - DATE:        27/09/2026
# - DESCRIPTION: Functions to build the integral projection model (IPM) kernels from the
#                Bayesian (brms) vital-rate models: mesh, one-draw predictions, kernel
#                builders (one posterior draw, posterior mean of many draws, and a library
#                of kernels for stochastic projections).
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

# Reproduction
#
# The probability of being reproductive, p(z), comes from the fertility model fitted to
# E. zosteroides (Data/fertility_ezosteroides.csv, 84 individuals of 1-12.5 cm). It is
# only used over the sizes it was measured on: p(z) = 0 below 4 cm (individuals < 4 cm
# are not parents in the recruits-per-adult ratio) and p(z) = p(12.5 cm) above 12.5 cm.
#
# Each kernel draws one census year t. The observed ratio r_t (individuals < 4 cm /
# individuals >= 4 cm) is divided by the mean p(z) of that year's adults, so an
# individual of size z produces r_t * p(z) / mean_t(p) recruits and the average adult of
# year t produces r_t recruits, as observed. rec_ad must carry each year's adult sizes
# in attr(rec_ad, "adult_sizes") (see recompute_rec_ad() in Code/utils/setup_ipm.R).

# ============================================================

FERT_MIN_SIZE <- 4      # cm; recruits (< 4 cm) do not reproduce, as in rec_ad
FERT_MAX_SIZE <- 12.5   # cm; largest individual in the fertility data
fert_curve_F5 <- function(pb_raw, y, z_min = FERT_MIN_SIZE, z_max = FERT_MAX_SIZE) {
  pb <- pb_raw
  if (any(y > z_max)) pb[y > z_max] <- stats::approx(y, pb_raw, xout = z_max, rule = 2)$y
  pb[y < z_min] <- 0
  pb
}

# Draws one census year from rec_ad and returns the recruits per individual, per
# unit of fertility, for that year: f(z) = f_pop * wz(z), with
# f_pop = r_t and wz = p(z) / mean over year-t adults of p(z_i).
fec_draw <- function(pb_raw, y, rec_ad) {
  pb_raw <- fert_curve_F5(pb_raw, y)
  i <- if (nrow(rec_ad) > 1) sample.int(nrow(rec_ad), 1) else 1L
  sizes <- attr(rec_ad, "adult_sizes")[[as.character(rec_ad$year[i])]]
  if (is.null(sizes))
    stop("rec_ad has no 'adult_sizes' for year ", rec_ad$year[i],
         ": build it with recompute_rec_ad() from Code/utils/setup_ipm.R")
  pbar <- mean(stats::approx(y, pb_raw, xout = sizes, rule = 2)$y)
  list(f_pop = rec_ad$rec_ad[i], wz = pb_raw / max(pbar, 1e-12))
}

suppressPackageStartupMessages({
  library(brms)
  library(posterior)
})

# ---------------------------
# Mesh utilities
# ---------------------------

mk_mesh <- function(L, U, m = 100) {
  b <- L + (0:m) * (U - L) / m
  y <- 0.5 * (b[1:m] + b[2:(m + 1)])
  h <- y[2] - y[1]
  list(b = b, y = y, h = h)
}


ndraws_brms <- function(fit) {
  posterior::ndraws(posterior::as_draws_df(fit))
}

# ---------------------------
# Robust newdata construction
# ---------------------------

# Robust extraction of the model's main formula (brmsfit-safe)
# The survival models are nonlinear brms fits (surv ~ c * inv_logit(eta),
# eta ~ size + ...), so the covariates are read from the sub-formulas as well.
get_base_formula <- function(fit) {
  bf <- if (!is.null(fit$formula$formula)) fit$formula$formula else stats::formula(fit)
  pforms <- fit$formula$pforms
  if (!is.null(pforms) && length(pforms) > 0) {
    resp <- all.vars(bf)[1]
    extra_vars <- unique(unlist(lapply(pforms, function(f) {
      av <- all.vars(f)
      if (length(av) > 1) av[-1] else character(0)
    })))
    combined_str <- paste(resp, "~", paste(extra_vars, collapse = " + "))
    bf <- stats::as.formula(combined_str)
  }
  bf
}

one_draw_epred <- function(fit, newdata, draw_id,
                           re_formula = NULL, allow_new_levels = FALSE,
                           sample_new_levels = "gaussian") {
  n_fit <- posterior::ndraws(posterior::as_draws_df(fit))
  draw_id_local <- ((draw_id - 1) %% n_fit) + 1
  out <- tryCatch(
    brms::posterior_epred(fit, newdata = newdata, re_formula = re_formula,
                          draw_ids = draw_id_local,
                          allow_new_levels = allow_new_levels,
                          sample_new_levels = sample_new_levels),
    error = function(e) NULL
  )
  if (!is.null(out)) return(as.numeric(out[1, ]))
  all_draws <- brms::posterior_epred(fit, newdata = newdata, re_formula = re_formula,
                                     allow_new_levels = allow_new_levels,
                                     sample_new_levels = sample_new_levels)
  as.numeric(all_draws[draw_id_local, ])
}

one_draw_sigma <- function(fit, newdata, draw_id,
                           re_formula = NULL, allow_new_levels = FALSE,
                           sample_new_levels = "gaussian") {
  n_fit <- posterior::ndraws(posterior::as_draws_df(fit))
  draw_id_local <- ((draw_id - 1) %% n_fit) + 1
  sig <- brms::posterior_epred(fit, newdata = newdata, dpar = "sigma",
                               re_formula = re_formula, draw_ids = draw_id_local,
                               allow_new_levels = allow_new_levels,
                               sample_new_levels = sample_new_levels)
  as.numeric(sig[1, ])
}

make_newdata_from_fit <- function(fit, size, Year_value = NULL, allow_new_year_level = FALSE,
                                  fixed_vals = list()) {
  stopifnot(is.numeric(size))
  req  <- unique(all.vars(get_base_formula(fit)))
  resp <- all.vars(get_base_formula(fit))[1]
  req  <- setdiff(req, resp)

  nd <- data.frame(.row = seq_along(size))

  # ── size ──────────────────────────────────────────────────────────────────
  if ("size" %in% req) nd$size <- size

  # ── Calendar-year grouping variable ───────────────────────────────────────
  # Supports both the new name ("year", lowercase) and the legacy name ("Year")
  # for backward compatibility with models fitted before the column rename.
  # Year_value lets the caller pick a specific year level (used in mk_K_year
  # to inject inter-annual stochasticity).  When NULL the first valid level
  # from fit$data is used.
  year_col <- if ("year" %in% req) "year" else if ("Year" %in% req) "Year" else NULL

  if (!is.null(year_col)) {
    col_yr <- fit$data[[year_col]]
    valid_yr <- unique(col_yr[!is.na(col_yr)])

    if (is.null(Year_value)) {
      Year_value <- as.character(valid_yr[1])
    }

    lev_yr <- if (is.factor(col_yr)) levels(col_yr) else as.character(valid_yr)
    if (allow_new_year_level && !(as.character(Year_value) %in% lev_yr)) {
      lev_yr <- c(lev_yr, as.character(Year_value))
    }
    nd[[year_col]] <- factor(rep(as.character(Year_value), length(size)),
                             levels = lev_yr)
  }

  # ── Derived size^k variables (size2, size3, …) ────────────────────────────
  pow_vars <- grep("^size[0-9]+$", req, value = TRUE)
  for (v in pow_vars) {
    k <- as.integer(sub("^size", "", v))
    nd[[v]] <- size^k
  }

  # ── Pass 1: fill variables that are constant in fit$data ──────────────────
  missing_vars <- setdiff(req, names(nd))
  if (length(missing_vars) > 0 && !is.null(fit$data)) {
    for (v in missing_vars) {
      if (v %in% names(fit$data)) {
        uv <- unique(fit$data[[v]])
        uv <- uv[!is.na(uv)]
        if (length(uv) == 1L) nd[[v]] <- rep(uv, length(size))
      }
    }
  }

  # ── Pass 2: fill multi-level grouping variables (e.g. individual_ID) ──────
  # These variables have too many unique values to be treated as constants
  # (Pass 1), but a valid placeholder level is still required by brms even
  # when re_formula = NA marginalises the random effect away.  We pick the
  # first non-NA level present in the fitted data — the specific value has
  # no effect on population-level predictions when re_formula = NA.
  still_missing <- setdiff(req, names(nd))
  if (length(still_missing) > 0 && !is.null(fit$data)) {
    for (v in still_missing) {
      if (v %in% names(fit$data)) {
        col_vals  <- fit$data[[v]]
        valid_lvl <- unique(col_vals[!is.na(col_vals)])
        if (length(valid_lvl) > 0L) {
          first_val <- as.character(valid_lvl[1L])
          nd[[v]]   <- if (is.factor(col_vals))
                         factor(rep(first_val, length(size)), levels = levels(col_vals))
                       else
                         rep(first_val, length(size))
        }
      }
    }
  }

  # ── Caller-supplied fixed covariate overrides ─────────────────────────────
  # Used to set `depth` (or any other fixed predictor) when a shared model is
  # used for multiple populations. Overrides auto-detected values from fit$data.
  for (nm in names(fixed_vals)) {
    nd[[nm]] <- fixed_vals[[nm]]
  }

  # ── Final check ───────────────────────────────────────────────────────────
  truly_missing <- setdiff(req, names(nd))
  if (length(truly_missing) > 0) {
    stop(
      paste0(
        "Cannot construct newdata for brms model. Missing variable(s): ",
        paste(truly_missing, collapse = ", "),
        ".\nFix options:\n",
        "  (a) Add these columns to your IPM covariate construction, or\n",
        "  (b) Extend make_newdata_from_fit() with rules for your covariates."
      ),
      call. = FALSE
    )
  }

  nd$.row <- NULL
  nd
}

# ---------------------------
# One-draw brms predictions
# ---------------------------

# one_draw_epred() and one_draw_sigma() are defined above.

# ---------------------------
# Kernel builders
# ---------------------------

# Helper: return a re_formula that includes ONLY the calendar-year random
# effect, excluding individual_ID (which should be marginalised for
# population-level IPM predictions).
#
# • New models (fitted after column rename): have (1|year) + (1|individual_ID)
#   → re_formula = ~(1|year)  keeps inter-annual variation, drops individual RE
# • Legacy models (fitted before rename): have (1|Year) where Year was the
#   individual ID  → re_formula = NULL  (no change from previous behaviour)
# • Models with no recognised year RE: re_formula = NA  (full marginalisation)
.year_re_formula <- function(fit) {
  fstr <- tryCatch(deparse(get_base_formula(fit)), error = function(e) "")
  fstr <- paste(fstr, collapse = " ")
  if (grepl("\\(1[[:space:]]*\\|[[:space:]]*year\\)", fstr))  return(~(1 | year))
  if (grepl("\\(1[[:space:]]*\\|[[:space:]]*Year\\)", fstr))  return(NULL)
  NA
}

mk_K_year <- function(m = 100,
                      mgrowth, msurv, mfert,
                      fec_dist, recruits_size,
                      rec_ad=rec_ad,
                      recruit_surv  = NULL,  # optional Beta(alpha, beta) list for discrete recruit
                                             # survival (see VitalRateModels.R, recruit_surv_sp).
                                             # When provided, mesh points below recruit_surv$threshold
                                             # use rbeta(1, alpha, beta) instead of the continuous model.
                      mbreak        = NULL,  # optional brmsfit — P(breakage | size) — Bernoulli
                      mgrowth_break = NULL,  # optional brmsfit — E[size_t+1 | size_t, breakage]
                                             # When both mbreak and mgrowth_break are provided, the
                                             # growth kernel G becomes a mixture:
                                             #   G = p_break * G_break + (1-p_break) * G_grow
                      L, U,
                      Year_value,
                      draw_id = NULL,
                      year_mode = c("observed", "new"),
                      truncate_growth = TRUE,
                      depth = NULL) {

  year_mode <- match.arg(year_mode)

  mesh <- mk_mesh(L, U, m)
  y <- mesh$y
  h <- mesh$h

  if (is.null(draw_id)) {
    draw_id <- sample.int(ndraws_brms(mgrowth), 1)
  }

  # Allow "new" Year levels only for submodels where we include Year random effects
  allow_new_surv <- (year_mode == "new")
  allow_new_grow <- (year_mode == "new")

  # Fixed covariate overrides (e.g. depth for shared cross-population models)
  fv <- if (!is.null(depth)) list(depth = depth) else list()

  # re_formula for vital-rate predictions:
  # Include the calendar-year RE (inter-annual stochasticity) but exclude the
  # individual_ID RE (individual heterogeneity should be marginalised for
  # population-level IPM kernels).  .year_re_formula() detects the right
  # formula from the model structure, handling both new and legacy naming.
  re_vital <- .year_re_formula(msurv)

  nd_surv <- make_newdata_from_fit(msurv,   size = y, Year_value = Year_value,
                                   allow_new_year_level = allow_new_surv,
                                   fixed_vals = fv)
  nd_grow <- make_newdata_from_fit(mgrowth, size = y, Year_value = Year_value,
                                   allow_new_year_level = allow_new_grow,
                                   fixed_vals = fv)

  nd_fert <- make_newdata_from_fit(mfert, size = y, Year_value = NULL,
                                   allow_new_year_level = FALSE)

  s <- one_draw_epred(msurv, nd_surv, draw_id,
                      re_formula        = re_vital,
                      allow_new_levels  = allow_new_surv,
                      sample_new_levels = "gaussian")
  s[!is.finite(s)] <- 0
  s <- pmin(pmax(s, 0), 1)

  # --- Discrete recruit survival override -----------------------------------
  # For species where recruit survival data are sparse or absent (e.g. spinosa),
  # extrapolating the continuous adult survival model to small sizes produces
  # unreliable and typically over-optimistic predictions. When recruit_surv is
  # supplied, we replace the model-predicted survival for all mesh points below
  # the threshold with a single draw from the Beta posterior estimated from the
  # raw recruit transition data (Beta-Binomial with uniform prior). This draws
  # one value per kernel draw, propagating uncertainty from the small sample of
  # observed recruit transitions into the IPM stochastic projection.
  if (!is.null(recruit_surv) && !is.null(recruit_surv$threshold)) {
    recruit_idx <- which(y < recruit_surv$threshold)
    if (length(recruit_idx) > 0) {
      s_recruit <- rbeta(1, recruit_surv$alpha, recruit_surv$beta)
      s[recruit_idx] <- s_recruit
    }
  }

  # Experimental fertility curve (probability of reproduction vs size)
  pb_raw <- one_draw_epred(mfert, nd_fert, draw_id, re_formula = NA)
  pb_raw <- pmin(pmax(pb_raw,0),1)
  
  re_grow <- .year_re_formula(mgrowth)

  mu  <- one_draw_epred(mgrowth, nd_grow, draw_id, re_formula = re_grow,
                        allow_new_levels = allow_new_grow,
                        sample_new_levels = "gaussian")
  sig <- one_draw_sigma(mgrowth, nd_grow, draw_id,
                        re_formula = re_grow,
                        allow_new_levels = allow_new_grow)

  if (any(!is.finite(mu)))  mu[!is.finite(mu)]   <- median(mu[is.finite(mu)])
  if (any(!is.finite(sig))) sig[!is.finite(sig)]  <- median(sig[sig > 0 & is.finite(sig)])
  sig <- pmax(sig, 1e-6)

  # --- Mixture growth kernel ------------------------------------------------
  # If breakage models are supplied (mbreak + mgrowth_break), the growth kernel
  # G(z'|z) is constructed as a size-dependent mixture:
  #
  #   G(z'|z) = p_break(z) * G_break(z'|z)  +  (1-p_break(z)) * G_grow(z'|z)
  #
  # p_break(z) increases with size (logistic model) so large thalli contribute
  # more mass to the sub-diagonal shrinkage region of the kernel.
  # When the breakage models are NULL (e.g. for zosteroides), behaviour is
  # identical to the original single-component kernel.

  G_grow <- outer(y, mu, function(z1, mu_j) dnorm(z1, mean = mu_j, sd = sig))

  if (!is.null(mbreak) && !is.null(mgrowth_break)) {

    re_brk      <- .year_re_formula(mbreak)
    re_grow_brk <- .year_re_formula(mgrowth_break)

    nd_brk  <- make_newdata_from_fit(mbreak,        size = y, Year_value = Year_value,
                                     allow_new_year_level = allow_new_surv, fixed_vals = fv)
    nd_grow_brk <- make_newdata_from_fit(mgrowth_break, size = y, Year_value = Year_value,
                                         allow_new_year_level = allow_new_grow, fixed_vals = fv)

    p_break <- one_draw_epred(mbreak, nd_brk, draw_id,
                              re_formula        = re_brk,
                              allow_new_levels  = allow_new_surv,
                              sample_new_levels = "gaussian")
    p_break <- pmin(pmax(p_break, 0), 1)

    mu_brk  <- one_draw_epred(mgrowth_break, nd_grow_brk, draw_id,
                               re_formula        = re_grow_brk,
                               allow_new_levels  = allow_new_grow,
                               sample_new_levels = "gaussian")
    sig_brk <- one_draw_sigma(mgrowth_break, nd_grow_brk, draw_id,
                               re_formula        = re_grow_brk,
                               allow_new_levels  = allow_new_grow)

    G_break <- outer(y, mu_brk, function(z1, mu_j) dnorm(z1, mean = mu_j, sd = sig_brk))

    # Normalise each component over [L, U] before mixing to avoid eviction bias
    if (truncate_growth) {
      Z_grow <- pnorm(U, mean = mu,     sd = sig)     - pnorm(L, mean = mu,     sd = sig)
      Z_brk  <- pnorm(U, mean = mu_brk, sd = sig_brk) - pnorm(L, mean = mu_brk, sd = sig_brk)
      G_grow <- sweep(G_grow,  2, pmax(Z_grow, 1e-12), "/")
      G_break <- sweep(G_break, 2, pmax(Z_brk,  1e-12), "/")
    }

    # Weighted mixture column-by-column (each column = one size class z)
    G <- sweep(G_grow,  2, (1 - p_break), "*") +
         sweep(G_break, 2,      p_break,  "*")

  } else {

    # No breakage models: standard single-component growth kernel
    if (truncate_growth) {
      Z <- pnorm(U, mean = mu, sd = sig) - pnorm(L, mean = mu, sd = sig)
      G_grow <- sweep(G_grow, 2, Z, "/")
    }
    G <- G_grow

  }

  # Final column normalisation (guards against numerical eviction artefacts)
  G <- sweep(G, 2, pmax(colSums(G) * h, 1.0), "/")

  P <- h * sweep(G, 2, s, "*")
  
  
  if (!is.null(rec_ad)) {
    fd <- fec_draw(pb_raw, y, rec_ad)
    wz <- fd$wz
  } else {
    wz <- pb_raw / pmax(sum(pb_raw * h), 1e-12)   # fec_dist branch (not used in the paper)
  }
  
  # Population recruits per adult (monitoring)
  
  f_pop <- if (!is.null(rec_ad)) {
    fd$f_pop
  } else if (fec_dist$mean <= 0 || is.na(fec_dist$mean)) {
    0
  } else {
    exp(rnorm(1,
              mean = log(fec_dist$mean^2 / sqrt(fec_dist$sd^2 + fec_dist$mean^2)),
              sd   = sqrt(log(1 + fec_dist$sd^2 / fec_dist$mean^2))))
  }
  
  # Final size-dependent fertility
  f <- f_pop * wz
  
  cvec <- dnorm(y,
                mean = recruits_size$mean,
                sd   = recruits_size$sd)
  
  Zr <- pnorm(U, recruits_size$mean, recruits_size$sd) - pnorm(L, recruits_size$mean,
                                                               recruits_size$sd)
  
  Zr <- pmax(Zr, 1e-12)
  cvec <- cvec / Zr
  cvec <- cvec / sum(cvec * h)
  
  F <- h * outer(cvec, f, "*")
  
  list(K = P + F, P = P, F = F,
       meshpts = y, h = h, y = y,
       draw_id = draw_id, Year_value = Year_value)
}

mk_K_marginal <- function(m = 100,
                          mgrowth, msurv, mfert,
                          fec_dist, recruits_size,
                          rec_ad,
                          recruit_surv  = NULL, # see mk_K_year — same discrete recruit override
                          mbreak        = NULL, # forwarded to mixture kernel — see mk_K_year
                          mgrowth_break = NULL,
                          L, U,
                          draw_id = NULL,
                          truncate_growth = TRUE,
                          depth = NULL) {

  mesh <- mk_mesh(L, U, m)
  y <- mesh$y
  h <- mesh$h

  if (is.null(draw_id)) {
    draw_id <- sample.int(ndraws_brms(mgrowth), 1)
  }

  # Fixed covariate overrides (e.g. depth for shared cross-population models)
  fv <- if (!is.null(depth)) list(depth = depth) else list()

  nd_surv <- make_newdata_from_fit(msurv,   size = y, fixed_vals = fv)
  nd_fert <- make_newdata_from_fit(mfert,   size = y)
  nd_grow <- make_newdata_from_fit(mgrowth, size = y, fixed_vals = fv)

  # For the marginal kernel ALL random effects are averaged out (re_formula = NA).
  # Previously survival used re_formula = NULL, which with the new cross-classified
  # random effects (individual_ID + year) attempted level lookup for a specific
  # individual×year combination and could return NA.  Using NA here is both
  # statistically correct (true marginal kernel) and robust.
  s  <- one_draw_epred(msurv, nd_surv, draw_id, re_formula = NA)
  # Guard: replace any NA/out-of-range values with 0 (zero survival safer than NA)
  s[!is.finite(s)] <- 0
  s <- pmin(pmax(s, 0), 1)

  # --- Discrete recruit survival override (marginal version) ----------------
  if (!is.null(recruit_surv) && !is.null(recruit_surv$threshold)) {
    recruit_idx <- which(y < recruit_surv$threshold)
    if (length(recruit_idx) > 0) {
      s_recruit <- rbeta(1, recruit_surv$alpha, recruit_surv$beta)
      s[recruit_idx] <- s_recruit
    }
  }

  pb_raw <- one_draw_epred(mfert, nd_fert, draw_id, re_formula = NA)
  pb_raw[!is.finite(pb_raw)] <- 0
  pb_raw <- pmin(pmax(pb_raw, 0), 1)

  if (!is.null(rec_ad)) {
    fd <- fec_draw(pb_raw, y, rec_ad)
    wz <- fd$wz
  } else {
    wz <- pb_raw / pmax(sum(pb_raw * h), 1e-12)   # fec_dist branch (not used in the paper)
  }

  f_pop <- if (!is.null(rec_ad)) {
    fd$f_pop
  } else if (is.na(fec_dist$mean) || is.na(fec_dist$sd) ||
             fec_dist$mean <= 0   || fec_dist$sd  <= 0) {
    max(fec_dist$mean, 0, na.rm = TRUE)   # fallback: use mean directly
  } else {
    exp(rnorm(1,
              mean = log(fec_dist$mean^2 / sqrt(fec_dist$sd^2 + fec_dist$mean^2)),
              sd   = sqrt(log(1 + fec_dist$sd^2 / fec_dist$mean^2))))
  }
  if (!is.finite(f_pop)) f_pop <- 0
  f <- f_pop * wz

  mu  <- one_draw_epred(mgrowth, nd_grow, draw_id, re_formula = NA)
  sig <- one_draw_sigma(mgrowth, nd_grow, draw_id, re_formula = NA)

  # Guard: impute any NA/non-finite mu with the median; clamp sigma > 0
  if (any(!is.finite(mu)))  mu[!is.finite(mu)]   <- median(mu[is.finite(mu)])
  if (any(!is.finite(sig))) sig[!is.finite(sig)]  <- median(sig[sig > 0 & is.finite(sig)])
  sig <- pmax(sig, 1e-6)

  # --- Mixture growth kernel (marginal version) ------------------------------
  # Same p_break * G_break + (1-p_break) * G_grow logic as in mk_K_year,
  # but using re_formula = NA so year random effects are marginalised out.
  G_grow <- outer(y, mu, function(z1, mu_j) dnorm(z1, mean = mu_j, sd = sig))

  if (!is.null(mbreak) && !is.null(mgrowth_break)) {

    nd_brk      <- make_newdata_from_fit(mbreak,        size = y, fixed_vals = fv)
    nd_grow_brk <- make_newdata_from_fit(mgrowth_break, size = y, fixed_vals = fv)

    p_break <- one_draw_epred(mbreak, nd_brk, draw_id, re_formula = NA)
    p_break <- pmin(pmax(p_break, 0), 1)

    mu_brk  <- one_draw_epred(mgrowth_break, nd_grow_brk, draw_id, re_formula = NA)
    sig_brk <- one_draw_sigma( mgrowth_break, nd_grow_brk, draw_id, re_formula = NA)

    G_break <- outer(y, mu_brk, function(z1, mu_j) dnorm(z1, mean = mu_j, sd = sig_brk))

    if (truncate_growth) {
      Z_grow <- pnorm(U, mean = mu,     sd = sig)     - pnorm(L, mean = mu,     sd = sig)
      Z_brk  <- pnorm(U, mean = mu_brk, sd = sig_brk) - pnorm(L, mean = mu_brk, sd = sig_brk)
      G_grow  <- sweep(G_grow,  2, pmax(Z_grow, 1e-12), "/")
      G_break <- sweep(G_break, 2, pmax(Z_brk,  1e-12), "/")
    }

    G <- sweep(G_grow,  2, (1 - p_break), "*") +
         sweep(G_break, 2,      p_break,  "*")

  } else {

    if (truncate_growth) {
      Z <- pnorm(U, mean = mu, sd = sig) - pnorm(L, mean = mu, sd = sig)
      G_grow <- sweep(G_grow, 2, Z, "/")
    }
    G <- G_grow

  }

  # Column normalisation — consistent with mk_K_year
  G <- sweep(G, 2, pmax(colSums(G) * h, 1.0), "/")

  P <- h * sweep(G, 2, s, "*")
  
  cvec <- dnorm(y,
                mean = recruits_size$mean,
                sd   = recruits_size$sd)
  
  Zr <- pnorm(U,
              recruits_size$mean,
              recruits_size$sd) -
    pnorm(L,
          recruits_size$mean,
          recruits_size$sd)
  
  Zr <- pmax(Zr, 1e-12)
  cvec <- cvec / Zr
  cvec <- cvec / sum(cvec * h)
  
  F <- h * outer(cvec, f, "*")
  
  list(K = P + F, P = P, F = F,
       meshpts = y, h = h, y = y,
       draw_id = draw_id, Year_value = NA)
}

mk_K_posterior_mean <- function(n_kernels = 200, m = 100,
                                mgrowth, msurv, mfert,
                                fec_dist, recruits_size,
                                rec_ad,
                                recruit_surv  = NULL, # forwarded to mk_K_year / mk_K_marginal
                                mbreak        = NULL,
                                mgrowth_break = NULL,
                                L, U,
                                years = NULL,
                                year_mode = c("marginal", "observed", "new"),
                                truncate_growth = TRUE,
                                depth = NULL,
                                seed = NULL) {

  year_mode <- match.arg(year_mode)
  if (!is.null(seed)) set.seed(seed)

  Ksum <- Psum <- Fsum <- NULL
  y <- NULL
  h <- NULL

  for (i in seq_len(n_kernels)) {
    if (year_mode == "marginal") {
      Ki <- mk_K_marginal(m, mgrowth, msurv, mfert, fec_dist, recruits_size,
                          rec_ad = rec_ad,
                          recruit_surv  = recruit_surv,
                          mbreak        = mbreak,
                          mgrowth_break = mgrowth_break,
                          L = L, U = U,
                          draw_id = NULL, truncate_growth = truncate_growth,
                          depth = depth)
    } else {
      if (is.null(years) && year_mode == "observed") {
        if (!is.null(mgrowth$data) && "Year" %in% names(mgrowth$data)) {
          years <- unique(mgrowth$data$Year)
        } else {
          stop("Provide `years` or ensure mgrowth$data$Year exists.", call. = FALSE)
        }
      }
      if (!is.null(years) && !is.null(mgrowth$data) && "Year" %in% names(mgrowth$data)) {
        levY     <- if (is.factor(mgrowth$data$Year)) levels(mgrowth$data$Year) else unique(as.character(mgrowth$data$Year))
        years_ok <- intersect(as.character(years), levY)
        if (length(years_ok) == 0) {
          message("Provided `years` do not match the fitted model's Year levels; using the model's levels instead.")
          years <- levY
        } else {
          years <- years_ok
        }
      }
      Year_value <- if (year_mode == "observed") sample(years, 1) else paste0("newYear_", sample.int(1e9, 1))
      Ki <- mk_K_year(m, mgrowth, msurv, mfert, fec_dist, recruits_size,
                      rec_ad = rec_ad,
                      recruit_surv  = recruit_surv,
                      mbreak        = mbreak,
                      mgrowth_break = mgrowth_break,
                      L = L, U = U,
                      Year_value = Year_value, draw_id = NULL,
                      year_mode = ifelse(year_mode == "observed", "observed", "new"),
                      truncate_growth = truncate_growth,
                      depth = depth)
    }
    
    if (is.null(Ksum)) {
      Ksum <- Ki$K; Psum <- Ki$P; Fsum <- Ki$F
      y <- Ki$y;    h <- Ki$h
    } else {
      Ksum <- Ksum + Ki$K
      Psum <- Psum + Ki$P
      Fsum <- Fsum + Ki$F
    }
  }
  
  list(K = Ksum / n_kernels,
       P = Psum / n_kernels,
       F = Fsum / n_kernels,
       meshpts = y, y = y, h = h)
}

# ---------------------------
# Kernel libraries for stochastic projections
# ---------------------------

kernels_to_arrays <- function(Klib) {
  time_lib <- length(Klib)
  m <- nrow(Klib[[1]]$K)
  Ks <- array(NA, c(time_lib, m, m))
  Ps <- array(NA, c(time_lib, m, m))
  Fs <- array(NA, c(time_lib, m, m))
  for (i in seq_len(time_lib)) {
    Ks[i,,] <- Klib[[i]]$K
    Ps[i,,] <- Klib[[i]]$P
    Fs[i,,] <- Klib[[i]]$F
  }
  list(Ks = Ks, Ps = Ps, Fs = Fs)
}

mk_K_library <- function(time_lib = 100, m = 100,
                         mgrowth, msurv, mfert,
                         fec_dist, recruits_size,
                         rec_ad,
                         recruit_surv  = NULL, # forwarded to mk_K_year
                         mbreak        = NULL,
                         mgrowth_break = NULL,
                         L, U,
                         years = NULL,
                         year_mode = c("observed", "new"),
                         draw_mode = c("fixed", "resample_each_year"),
                         truncate_growth = TRUE,
                         depth = NULL,
                         seed = NULL) {
  
  year_mode <- match.arg(year_mode)
  draw_mode <- match.arg(draw_mode)
  if (!is.null(seed)) set.seed(seed)
  
  if (year_mode == "observed" && is.null(years)) {
    if (!is.null(mgrowth$data) && "Year" %in% names(mgrowth$data)) {
      years <- unique(mgrowth$data$Year)
    } else {
      stop("Provide `years` or ensure mgrowth$data$Year exists.", call. = FALSE)
    }
  }
  
  if (year_mode == "observed" && !is.null(mgrowth$data) && "Year" %in% names(mgrowth$data)) {
    levY     <- if (is.factor(mgrowth$data$Year)) levels(mgrowth$data$Year) else unique(as.character(mgrowth$data$Year))
    years_ok <- intersect(as.character(years), levY)
    if (length(years_ok) == 0) {
      message("Provided `years` do not match the fitted model's Year levels; using the model's levels instead.")
      years <- levY
    } else {
      years <- years_ok
    }
  }
  
  nd       <- ndraws_brms(mgrowth)
  draw_ids <- if (draw_mode == "fixed") rep(sample.int(nd, 1), time_lib) else sample.int(nd, time_lib, replace = TRUE)
  
  Year_values <- if (year_mode == "observed") sample(years, time_lib, replace = TRUE) else paste0("newYear_", seq_len(time_lib))
  
  Klib <- vector("list", time_lib)
  for (i in seq_len(time_lib)) {
    Klib[[i]] <- mk_K_year(
      m = m, mgrowth = mgrowth, msurv = msurv, mfert = mfert,
      fec_dist = fec_dist, recruits_size = recruits_size,
      rec_ad = rec_ad,
      recruit_surv  = recruit_surv,
      mbreak        = mbreak,
      mgrowth_break = mgrowth_break,
      L = L, U = U,
      Year_value      = Year_values[i],
      draw_id         = draw_ids[i],
      year_mode       = year_mode,
      truncate_growth = truncate_growth,
      depth           = depth
    )
  }

  list(Klib = Klib, Year_values = Year_values, draw_ids = draw_ids)
}
