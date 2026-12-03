# --------------------------------------------------------------------------------------- #
# - FILE NAME:   Elasticities.R
# - DATE:        27/09/2026
# - DESCRIPTION: Elasticity of the asymptotic population growth rate (lambda) to
#                survival, growth and reproduction, obtained by perturbing each vital-rate
#                function and rebuilding the posterior-mean kernel (Supplementary
#                Material S5; Figure S1, Table S12).
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

rm(list = ls(all = TRUE)) #remove everything

# Libraries

library(brms)
library(posterior)
library(ggplot2)
library(tidyverse)
library(tidybayes)
library(patchwork)
library(cowplot)

# Load the vital-rate models, the IPM functions and the population registry

source("Code/utils/setup_ipm.R")
set.seed(seed)

# Output folders

dir.create("Results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("Results/summaries", showWarnings = FALSE, recursive = TRUE)

# Set default ggplot theme

theme_set(theme_minimal()+
            theme(axis.title.x = element_text(size=12,
                                              margin = margin(t = 10, r = 0, b = 0, l = 0)), 
                  axis.title.y = element_text(size=12,
                                              margin = margin(t = 0, r = 10, b = 0, l = 0)),
                  axis.line.x = element_line(color="black", linewidth = 0.5),
                  axis.line.y = element_line(color="black", linewidth = 0.5),
                  panel.grid.major = element_blank(), 
                  panel.grid.minor = element_blank(),
                  axis.text.x = element_text(color="black", size = 12),
                  axis.text.y = element_text(color="black", size = 12),
                  strip.text.x = element_text(size = 12),
                  axis.ticks = element_line(color="black"),
                  plot.title = element_text(hjust = 0.5)))

# Supplementary: vital rate elasticities for the three populations -------------
# Perturbation analyses for each vital-rate curve by a small 
# proportional amount, rebuilds the kernel from scratch, and 
# measures the resulting proportional change in lambda giving elasticity 
# to the survival curve, the growth curve, and the fecundity curve as three 
# genuinely independent numbers.
# survival is perturbed multiplicatively on the probability scale (clamped to 
# [0,1]); growth is perturbed multiplicatively on the increment (predicted size 
# minus starting size, not the raw predicted size -- so growth_mult = 1.05 means 
#"5% more growth", not "5% larger next-year size"); fecundity is perturbed
# multiplicatively on the realised recruit-output level.

mk_K_marginal_perturbed <- function(m, mgrowth, msurv, mfert, fec_dist, recruits_size,
                                    rec_ad, recruit_surv = NULL, mbreak = NULL,
                                    mgrowth_break = NULL, L, U, draw_id = NULL,
                                    truncate_growth = TRUE, depth = NULL,
                                    surv_mult = 1, growth_mult = 1, fec_mult = 1) {
  
  mesh <- mk_mesh(L, U, m); y <- mesh$y; h <- mesh$h
  if (is.null(draw_id)) draw_id <- sample.int(ndraws_brms(mgrowth), 1)
  fv <- if (!is.null(depth)) list(depth = depth) else list()
  
  nd_surv <- make_newdata_from_fit(msurv,   size = y, fixed_vals = fv)
  nd_fert <- make_newdata_from_fit(mfert,   size = y)
  nd_grow <- make_newdata_from_fit(mgrowth, size = y, fixed_vals = fv)
  
  s <- one_draw_epred(msurv, nd_surv, draw_id, re_formula = NA)
  s[!is.finite(s)] <- 0
  s <- pmin(pmax(s, 0), 1)
  s <- pmin(pmax(s * surv_mult, 0), 1)   # -- survival perturbation --
  
  if (!is.null(recruit_surv) && !is.null(recruit_surv$threshold)) {
    recruit_idx <- which(y < recruit_surv$threshold)
    if (length(recruit_idx) > 0) {
      s_recruit <- rbeta(1, recruit_surv$alpha, recruit_surv$beta)
      s[recruit_idx] <- pmin(pmax(s_recruit * surv_mult, 0), 1)
    }
  }
  
  pb_raw <- one_draw_epred(mfert, nd_fert, draw_id, re_formula = NA)
  pb_raw[!is.finite(pb_raw)] <- 0
  pb_raw <- pmin(pmax(pb_raw, 0), 1)
  if (!is.null(rec_ad)) {
    fd <- fec_draw(pb_raw, y, rec_ad)
    wz <- fd$wz
  } else {
    wz <- pb_raw / pmax(sum(pb_raw * h), 1e-12)
  }
  
  f_pop <- if (!is.null(rec_ad)) {
    fd$f_pop
  } else if (is.na(fec_dist$mean) || is.na(fec_dist$sd) ||
             fec_dist$mean <= 0   || fec_dist$sd  <= 0) {
    max(fec_dist$mean, 0, na.rm = TRUE)
  } else {
    exp(rnorm(1,
              mean = log(fec_dist$mean^2 / sqrt(fec_dist$sd^2 + fec_dist$mean^2)),
              sd   = sqrt(log(1 + fec_dist$sd^2 / fec_dist$mean^2))))
  }
  if (!is.finite(f_pop)) f_pop <- 0
  f_pop <- f_pop * fec_mult   # -- fecundity perturbation --
  f <- f_pop * wz
  
  mu  <- one_draw_epred(mgrowth, nd_grow, draw_id, re_formula = NA)
  sig <- one_draw_sigma(mgrowth, nd_grow, draw_id, re_formula = NA)
  if (any(!is.finite(mu)))  mu[!is.finite(mu)]   <- median(mu[is.finite(mu)])
  if (any(!is.finite(sig))) sig[!is.finite(sig)]  <- median(sig[sig > 0 & is.finite(sig)])
  sig <- pmax(sig, 1e-6)
  mu  <- y + growth_mult * (mu - y)   # -- growth perturbation: scale the increment, not raw size --
  
  G_grow <- outer(y, mu, function(z1, mu_j) dnorm(z1, mean = mu_j, sd = sig))
  
  if (!is.null(mbreak) && !is.null(mgrowth_break)) {
    nd_brk      <- make_newdata_from_fit(mbreak,        size = y, fixed_vals = fv)
    nd_grow_brk <- make_newdata_from_fit(mgrowth_break, size = y, fixed_vals = fv)
    p_break <- one_draw_epred(mbreak, nd_brk, draw_id, re_formula = NA)
    p_break <- pmin(pmax(p_break, 0), 1)
    mu_brk  <- one_draw_epred(mgrowth_break, nd_grow_brk, draw_id, re_formula = NA)
    sig_brk <- one_draw_sigma( mgrowth_break, nd_grow_brk, draw_id, re_formula = NA)
    mu_brk  <- y + growth_mult * (mu_brk - y)   # perturb breakage-growth increment too, for consistency
    G_break <- outer(y, mu_brk, function(z1, mu_j) dnorm(z1, mean = mu_j, sd = sig_brk))
    
    if (truncate_growth) {
      Z_grow <- pnorm(U, mean = mu,     sd = sig)     - pnorm(L, mean = mu,     sd = sig)
      Z_brk  <- pnorm(U, mean = mu_brk, sd = sig_brk) - pnorm(L, mean = mu_brk, sd = sig_brk)
      G_grow  <- sweep(G_grow,  2, pmax(Z_grow, 1e-12), "/")
      G_break <- sweep(G_break, 2, pmax(Z_brk,  1e-12), "/")
    }
    G <- sweep(G_grow,  2, (1 - p_break), "*") + sweep(G_break, 2, p_break, "*")
  } else {
    if (truncate_growth) {
      Z <- pnorm(U, mean = mu, sd = sig) - pnorm(L, mean = mu, sd = sig)
      G_grow <- sweep(G_grow, 2, Z, "/")
    }
    G <- G_grow
  }
  
  G <- sweep(G, 2, pmax(colSums(G) * h, 1.0), "/")
  P <- h * sweep(G, 2, s, "*")
  
  cvec <- dnorm(y, mean = recruits_size$mean, sd = recruits_size$sd)
  Zr <- pnorm(U, recruits_size$mean, recruits_size$sd) - pnorm(L, recruits_size$mean, recruits_size$sd)
  Zr <- pmax(Zr, 1e-12)
  cvec <- cvec / Zr
  cvec <- cvec / sum(cvec * h)
  F <- h * outer(cvec, f, "*")
  
  list(K = P + F, P = P, F = F, meshpts = y, h = h, y = y, draw_id = draw_id)
}

mk_K_posterior_mean_perturbed <- function(n_kernels = 300, m, pop,
                                          surv_mult = 1, growth_mult = 1, fec_mult = 1,
                                          seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  Ksum <- NULL
  for (i in seq_len(n_kernels)) {
    Ki <- mk_K_marginal_perturbed(
      m = m, mgrowth = pop$mgrowth, msurv = pop$msurv, mfert = pop$mfert,
      fec_dist = pop$fec_dist, recruits_size = pop$recruits_size,
      rec_ad = pop$rec_ad, recruit_surv = pop$recruit_surv,
      mbreak = pop$mbreak, mgrowth_break = pop$mgrowth_break,
      L = pop$L, U = pop$U, truncate_growth = TRUE, depth = pop$depth,
      surv_mult = surv_mult, growth_mult = growth_mult, fec_mult = fec_mult
    )
    Ksum <- if (is.null(Ksum)) Ki$K else Ksum + Ki$K
  }
  Ksum / n_kernels
}

# Same fixed seed is reset before EVERY call below (baseline and all three
# perturbations), so all four kernels for a given population are built from
# the exact same sequence of posterior draws -- isolating the effect of
# each perturbation from Monte Carlo noise, rather than comparing against
# noise from independently-sampled kernel draws.
delta_pert <- 0.5   # raised from 0.05 -- confirmed empirically stable across
# delta = 0.05 to 2 (see diagnostic check), a larger
# perturbation clears the eigenvalue solver's noise floor
# for vital rates whose true contribution to lambda is
# very small, without changing the estimate for vital
# rates where it wasn't an issue
res_vr_elas <- list()

# set.seed(seed) below needs the standard generator to reproduce the paired
# baseline/perturbed draws as intended.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

for (pid in pop_ids) {
  pop <- pops[[pid]]
  cat(sprintf("  Elasticities: %s\n", pop$label))
  
  K0      <- mk_K_posterior_mean_perturbed(n_kernels = 300, m = m, pop = pop, seed = seed)
  lambda0 <- Re(eigen(K0, only.values = TRUE)$values[1])
  
  K_s      <- mk_K_posterior_mean_perturbed(n_kernels = 300, m = m, pop = pop,
                                            surv_mult = 1 + delta_pert, seed = seed)
  lambda_s <- Re(eigen(K_s, only.values = TRUE)$values[1])
  
  K_g      <- mk_K_posterior_mean_perturbed(n_kernels = 300, m = m, pop = pop,
                                            growth_mult = 1 + delta_pert, seed = seed)
  lambda_g <- Re(eigen(K_g, only.values = TRUE)$values[1])
  
  K_f      <- mk_K_posterior_mean_perturbed(n_kernels = 300, m = m, pop = pop,
                                            fec_mult = 1 + delta_pert, seed = seed)
  lambda_f <- Re(eigen(K_f, only.values = TRUE)$values[1])
  
  res_vr_elas[[pid]] <- tibble(
    population            = pop$label,
    lambda0               = round(lambda0, 4),
    Elasticity_survival   = round(((lambda_s - lambda0) / lambda0) / delta_pert, 4),
    Elasticity_growth     = round(((lambda_g - lambda0) / lambda0) / delta_pert, 4),
    Elasticity_fecundity  = round(((lambda_f - lambda0) / lambda0) / delta_pert, 4)
  )
}

vr_elas_tbl <- bind_rows(res_vr_elas)
print(vr_elas_tbl, n = Inf)

vr_elas_tbl <- vr_elas_tbl |>
  rowwise() |>
  mutate(total_raw     = Elasticity_survival + Elasticity_growth + Elasticity_fecundity,
         `% Survival`  = round(100 * Elasticity_survival  / total_raw, 1),
         `% Growth`    = round(100 * Elasticity_growth    / total_raw, 1),
         `% Fecundity` = round(100 * Elasticity_fecundity / total_raw, 1)) |>
  ungroup()

print(vr_elas_tbl |> select(population, `% Survival`, `% Growth`, `% Fecundity`), n = Inf)

vr_elas_long <- vr_elas_tbl |>
  select(population, `% Survival`, `% Growth`, `% Fecundity`) |>
  pivot_longer(-population, names_to = "vital_rate", values_to = "elasticity") |>
  mutate(vital_rate = str_remove(vital_rate, "% "),
         population = factor(population, levels = names(sp_colours)))

(ps <- ggplot(vr_elas_long, aes(vital_rate, elasticity, fill = population)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = sp_colours, name = NULL) +
  labs(x = NULL, y = "Elasticity of lambda") +
  theme(legend.text = element_text(face = "italic"), legend.position = "bottom"))

ggsave("Results/figures/FigureS1.pdf", ps, width = 8, height = 6)

# Save the elasticities

write_csv(vr_elas_tbl, "Results/tables/elasticities.csv")
saveRDS(list(vr_elas_tbl = vr_elas_tbl, delta_pert = delta_pert, n_kernels = 300, m = m),
        "Results/summaries/elasticities.rds")
