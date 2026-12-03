# --------------------------------------------------------------------------------------- #
# - FILE NAME:   Figure4.R
# - DATE:        27/09/2026
# - DESCRIPTION: Figure 4 and the analysis of the recruitment experiment (Bayesian
#                zero-inflated negative binomial model of recruit counts; Supplementary
#                Material S8, Tables S16-S17, Figures S4-S5).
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

# Output folders

dir.create("Results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("Results/summaries", showWarnings = FALSE, recursive = TRUE)

# Seed (the Stan seeds are drawn from R's random number generator)

set.seed(123)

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

# Colour palette

treat_colours <- c(
  "Control"           = "#4E4E4E",
  "Gong. removed"     = "#4E19B0",
  "Wom. removed"      = "#9B6FE8",
  "Gong. & Wom."      = "#B0A707",
  "New substrate"     = "#E85D04"
)

# Figure 4: recruitment change vs treatment ------------------------------------

exp_raw <- read.csv2("Data/recruitment_experiment_2009_2015.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
colnames(exp_raw) <- c("season", "quadrat", "treatment", paste0("y", 2009:2015), "surface_cm2")
exp_raw <- exp_raw |>
  mutate(treatment = recode(treatment,
                            "control"               = "Control",
                            "Gongolaria removed"    = "Gong. removed",
                            "Womersleyella removed" = "Wom. removed",
                            "Gong & Wom removed"    = "Gong. & Wom.",
                            "New substrate*"        = "New substrate"
  )) |>
  mutate(plot_id = paste(season, quadrat, sep = "_"))
exp_long <- exp_raw |>
  pivot_longer(cols = starts_with("y"), names_to = "year", values_to = "recruits") |>
  mutate(year = as.integer(sub("y", "", year)))
# Data prep -- surface_cm2 (500 for New substrate, 2500 for everyone else) is
# already carried through exp_long/exp_model_df untouched by pivot_longer.
exp_model_df <- exp_long |>
  filter(!is.na(recruits)) |>
  arrange(plot_id, year) |>
  mutate(year_c = year - min(year),
         treatment = relevel(factor(treatment), ref = "Control"))

# Fit both candidate families on the SAME formula
# Sampling-area correction: New substrate plots are 500 cm2 vs 2500 cm2 for
# every other treatment. rate(surface_cm2) adds log(surface_cm2) as a fixed
# offset, so the model estimates recruits PER UNIT AREA rather than being
# biased by New substrate's smaller search area.
form_exp <- bf(recruits ~ offset(log(surface_cm2)) + treatment * year_c + season +
                 (1 | plot_id) +
                 ar(time = year, gr = plot_id, p = 1))
m_negbin <- brm(
  form_exp, data = exp_model_df, family = negbinomial(),
  prior = prior(normal(0, 2), class = "b"),  # sd class: brms default
  chains = 4, iter = 2000, warmup = 1000,
  cores = 4, backend = "cmdstanr",
  control = list(adapt_delta = 0.95)
)
m_zinb <- brm(
  form_exp, data = exp_model_df, family = zero_inflated_negbinomial(),
  prior = prior(normal(0, 2), class = "b"),  # sd class: brms default
  chains = 4, iter = 2000, warmup = 1000,
  cores = 4, backend = "cmdstanr",
  control = list(adapt_delta = 0.95)
)
# Model comparison via LOO
m_negbin <- add_criterion(m_negbin, "loo")
m_zinb   <- add_criterion(m_zinb, "loo")
loo_compare(m_negbin, m_zinb)   # negative elpd_diff means it's preferred
pp_check(m_negbin, type = "bars", ndraws = 200)
pp_check(m_zinb,   type = "bars", ndraws = 200)

# Pick the better-fitting model for everything downstream
m_exp_final <- m_zinb   
print(fixef(m_exp_final))

# Pairwise treatment contrasts, posterior-based
# surface_cm2 = 2500 fixes the reference area for the prediction grid --
# without it the offset term has no value to predict at.
treat_levels <- levels(exp_model_df$treatment)
epred_draws <- exp_model_df |>
  modelr::data_grid(treatment, year_c = 0, season = "oct-07", surface_cm2 = 2500) |>
  add_epred_draws(m_exp_final, re_formula = NA, incl_autocor = FALSE)
pairwise_draws <- epred_draws |>
  ungroup() |>
  select(.draw, treatment, .epred) |>
  pivot_wider(names_from = treatment, values_from = .epred) |>
  select(-.draw)
pair_names <- combn(treat_levels, 2, simplify = FALSE)
ratio_summary <- map_dfr(pair_names, function(pr) {
  r <- pairwise_draws[[pr[1]]] / pairwise_draws[[pr[2]]]
  tibble(contrast = paste0(pr[1], " / ", pr[2]),
         median_ratio = median(r),
         lo95 = quantile(r, 0.025), hi95 = quantile(r, 0.975),
         p_gt1 = mean(r > 1))
})
print(ratio_summary, n = Inf)

# Multipanel figure
# Panel A: raw data -- rescaled to a common 2500 cm2 reference area so New
# substrate's raw counts (from 500 cm2 plots) aren't visually understated
# next to the other treatments.
raw_pts <- exp_model_df |>
  mutate(treatment = factor(treatment, levels = treat_levels),
         recruits_scaled = recruits / surface_cm2 * 2500)
(p_raw <- ggplot(raw_pts, aes(x = factor(year), y = recruits_scaled, fill = treatment)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75),
                 alpha = 0.6, width = 0.6) +
    geom_point(position = position_jitterdodge(dodge.width = 0.75, jitter.width = 0.12),
               shape = 21, colour = "black", size = 1.3, alpha = 0.6) +
    scale_fill_manual(values = treat_colours, name = "Treatment") +
    labs(x = "Year", y = "Number of recruits"))+
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.text = element_text(size = 8),
        legend.key.size = unit(0.35, "cm"),
        legend.spacing.x = unit(0.2, "cm"))

# Panel B: marginal (year-averaged) treatment effect
nd_c <- expand_grid(treatment = treat_levels,
                    year      = sort(unique(exp_model_df$year))) |>
  mutate(year_c      = year - min(exp_model_df$year),
         season      = "oct-07",
         plot_id     = "new_plot",
         surface_cm2 = 2500)   # fixed reference area, same reasoning as epred_draws above
epred_c <- posterior_epred(m_exp_final, newdata = nd_c,
                           re_formula = ~ (1 | plot_id),
                           allow_new_levels = TRUE,
                           sample_new_levels = "gaussian",
                           incl_autocor = FALSE)
# average across years (columns) within each treatment, per draw
treat_year_idx <- split(seq_len(nrow(nd_c)), nd_c$treatment)
treat_draws <- map_dfc(treat_year_idx, ~ rowMeans(epred_c[, .x, drop = FALSE])) |>
  as_tibble() |>
  mutate(draw = row_number()) |>
  pivot_longer(-draw, names_to = "treatment", values_to = "rate") |>
  mutate(treatment = factor(treatment, levels = treat_levels))
effect_summary <- treat_draws |>
  group_by(treatment) |>
  summarise(median = median(rate), lo95 = quantile(rate, 0.025), hi95 = quantile(rate, 0.975),
            lo66 = quantile(rate, 0.17), hi66 = quantile(rate, 0.83), .groups = "drop")
(p_effect <- ggplot(effect_summary, aes(x = treatment, y = median, colour = treatment)) +
    geom_linerange(aes(ymin = lo95, ymax = hi95), linewidth = 0.6) +
    geom_linerange(aes(ymin = lo66, ymax = hi66), linewidth = 1.6) +
    geom_point(size = 3) +
    scale_colour_manual(values = treat_colours, guide = "none") +
    scale_x_discrete(labels = function(x) str_wrap(x, width = 10)) +
    labs(x = NULL, y = "Recruitment rate"))

# Panel C: pairwise contrasts
pairs_tbl <- combn(treat_levels, 2, simplify = FALSE)
contrast_draws <- map_dfr(pairs_tbl, function(pr) {
  a <- treat_draws |> filter(treatment == pr[1]) |> pull(rate)
  b <- treat_draws |> filter(treatment == pr[2]) |> pull(rate)
  tibble(contrast = paste(pr[1], "/", pr[2]), ratio = a / b)
})
contrast_summary <- contrast_draws |>
  group_by(contrast) |>
  summarise(median = median(ratio),
            lo95   = quantile(ratio, 0.025),
            hi95   = quantile(ratio, 0.975),
            lo66   = quantile(ratio, 0.17),
            hi66   = quantile(ratio, 0.83),
            p_gt1  = mean(ratio > 1),
            .groups = "drop") |>
  arrange(median) |>
  mutate(contrast = factor(contrast, levels = contrast))
(p_contrast <- ggplot(contrast_summary, aes(x = median, y = contrast)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0, linewidth = 0.6) +
    geom_errorbarh(aes(xmin = lo66, xmax = hi66), height = 0, linewidth = 1.3) +
    geom_point(size = 2.5) +
    scale_x_log10() +
    labs(x = "Ratio (log scale)", y = NULL))

# Assemble
th_f4 <- theme(legend.position = "bottom",
               panel.spacing = unit(0.1, "lines"),
               plot.margin   = margin(t = 0, r = 1, b = 1, l = 1),
               plot.tag      = element_text(face = "bold"))
(fig4 <- ((p_raw + guides(fill = guide_legend(nrow = 2, byrow = TRUE)) + th_f4 +
             theme(legend.text = element_text(size = 8),
                   legend.key.size = unit(0.35, "cm"),
                   legend.spacing.x = unit(0.2, "cm")) | (p_effect + th_f4)) /
           free(p_contrast + th_f4)) +
    plot_annotation(tag_levels = "a"))
ggsave("Results/figures/Figure4.pdf",plot = fig4, width=10, height=8)

# To write the results
print(effect_summary |> arrange(desc(median)), n = Inf)
print(contrast_summary |> arrange(desc(median)), n = Inf)
raw_summary <- exp_model_df |>
  group_by(treatment) |>
  summarise(total_recruits         = sum(recruits),
            mean_recruits          = mean(recruits),
            mean_recruits_2500cm2  = mean(recruits / surface_cm2 * 2500),  # area-standardised
            n_obs                  = n(), .groups = "drop") |>
  arrange(desc(mean_recruits_2500cm2))
print(raw_summary, n = Inf)

# Supplementary results recruitment experiment ---------------------------------

# S1. Convergence diagnostics (Rhat, ESS) for the final model

diag_tbl <- as_draws_df(m_zinb) |>
  summarise_draws(rhat, ess_bulk, ess_tail) |>
  filter(!variable %in% c("lp__", "lprior"))

print(diag_tbl, n = Inf)

write.csv(diag_tbl, "Results/tables/recruitment_model_rhat.csv", 
          row.names = FALSE)

# flag anything below standard thresholds
diag_tbl |> filter(rhat > 1.01 | ess_bulk < 400 | ess_tail < 400)

b_pars <- variables(m_zinb)[grepl("^b_", variables(m_zinb))]

(fsx <- bayesplot::mcmc_trace(m_zinb, pars = b_pars))

ggsave("Results/figures/FigureS4.pdf", plot=fsx, height = 10, width = 12)

# S2. Full parameter table: fixed effects, dispersion, zero-inflation,
#     AR coefficient, random-effect SD

fixef_tbl <- as_tibble(fixef(m_zinb), rownames = "parameter") |>
  rename(estimate = Estimate, se = Est.Error, lo95 = Q2.5, hi95 = Q97.5)
print(fixef_tbl, n = Inf)

write.csv(fixef_tbl, "Results/tables/recruitment_model_fixef.csv", 
          row.names = FALSE)

# S4. Posterior predictive checks

(fsx2 <- pp_check(m_zinb, ndraws = 100, type = "dens_overlay") +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1)))

ggsave("Results/figures/FigureS5.pdf", plot=fsx2, height = 6, width = 8)

# S5. Full pairwise contrast table, formatted for a supplementary file

contrast_supp <- contrast_summary |>
  transmute(Contrast        = contrast,
            `Median ratio`  = round(median, 3),
            `95% CrI`       = sprintf("[%.3f, %.3f]", lo95, hi95),
            `66% CrI`       = sprintf("[%.3f, %.3f]", lo66, hi66),
            `P(ratio > 1)`  = round(p_gt1, 3))
print(contrast_supp, n = Inf)
write.csv(contrast_supp, "Results/tables/recruitment_pairwise_contrasts.csv", 
          row.names = FALSE)

# Save the numbers quoted in the Supplementary Material

saveRDS(list(
  loo_exp          = as.data.frame(loo_compare(m_negbin, m_zinb)),
  effect_summary   = effect_summary,
  contrast_summary = contrast_summary,
  raw_summary      = raw_summary,
  exp_n            = exp_model_df |> summarise(n_plots = n_distinct(plot_id), n_obs = n(),
                                                first_year = min(year), last_year = max(year),
                                                total_recruits = sum(recruits))),
  "Results/summaries/Figure4.rds")
