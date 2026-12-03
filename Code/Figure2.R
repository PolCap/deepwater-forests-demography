# --------------------------------------------------------------------------------------- #
# - FILE NAME:   Figure2.R
# - DATE:        27/09/2026
# - DESCRIPTION: Figure 2 (vital rates of the three populations: growth, survival and
#                breakage) and the vital-rate numbers quoted in the Results ("Demography
#                metrics"): size at which growth crosses the 1:1 line, recruit survival,
#                and breakage probability at the median and maximum observed size.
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

# Helper: fitted curve of a vital-rate model over a size grid, without random effects

fitted_curve <- function(fit, size_range, re_formula = NA, fixed_vals = list()) {
  nd <- make_newdata_from_fit(fit, size = size_range,
                              allow_new_year_level = TRUE,
                              fixed_vals = fixed_vals)
  f  <- fitted(fit, newdata = nd, re_formula = re_formula)
  tibble(size = size_range, estimate = f[, "Estimate"],
         lo = f[, "Q2.5"], hi = f[, "Q97.5"])
}

# Figure 2: Vital rates --------------------------------------------------------

res_growth <- list() 
res_surv <- list()
res_break <- list()
res_surv_thresh <- list()   # recruit-survival threshold marker, per population (if any)
res_surv_raw    <- list() 
for (pid in pop_ids) {
  pop <- pops[[pid]]
  sz_grid <- seq(pop$L, pop$U, length.out = 120)
  
  res_growth[[pid]] <- fitted_curve(pop$mgrowth, sz_grid, fixed_vals = pop$growth_fixed_vals) |>
    mutate(population = pop$label)
  
  # Survival: a single continuous adult-model curve,
  # the discrete recruit-survival estimate shown separately as a point + CI
  # (the kernel builders in Code/utils/ipm_fn.R use that discrete draw below
  # recruit_surv$threshold instead of extrapolating this curve -- see
  # mk_K_year, "Discrete recruit survival override"), and raw 0/1 transitions
  # underneath.
  res_surv[[pid]] <- fitted_curve(pop$msurv, sz_grid, fixed_vals = pop$surv_fixed_vals) |>
    mutate(population = pop$label)
  
  rs <- pop$recruit_surv
  if (!is.null(rs) && !is.null(rs$threshold)) {
    res_surv_thresh[[pid]] <- tibble(
      population = pop$label,
      threshold  = rs$threshold,
      x          = rs$threshold / 2,
      y          = rs$mean,
      ymin       = qbeta(0.025, rs$alpha, rs$beta),
      ymax       = qbeta(0.975, rs$alpha, rs$beta)
    )
  }
  
  res_surv_raw[[pid]] <- pop$long_data |>
    filter(!is.na(surv)) |>
    transmute(population = pop$label, size = size, surv = surv)
  
  if (!is.null(pop$mbreak)) {
    res_break[[pid]] <- fitted_curve(pop$mbreak, sz_grid) |> mutate(population = pop$label)
  }
}

gr_df  <- bind_rows(res_growth) |> mutate(population = factor(population, levels = names(sp_colours)))
sv_df  <- bind_rows(res_surv)   |> mutate(population = factor(population, levels = names(sp_colours)))
surv_thresh_tbl <- if (length(res_surv_thresh)) bind_rows(res_surv_thresh) |>
  mutate(population = factor(population, levels = names(sp_colours))) else NULL
surv_raw_df <- bind_rows(res_surv_raw) |>
  mutate(population = factor(population, levels = names(sp_colours)))
brk_df <- if (length(res_break)) bind_rows(res_break) |>
  mutate(population = factor(population, levels = names(sp_colours))) else NULL

p3_growth <- ggplot(gr_df, aes(size)) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = population), alpha = 0.25) +
  geom_line(aes(y = estimate, colour = population), linewidth = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = sp_colours) + scale_fill_manual(values = sp_colours) +
  facet_wrap(~population, scales = "free") +
  labs(x = "Size at t (cm)", y = "Size at t+1 (cm)") +
  theme(legend.position = "none", 
        strip.text = element_text(face= "italic"))

# Survival: continuous adult model
# (ribbon + line), the discrete recruit-survival estimate as a steelblue
# point + 95% CI, a dashed vline at the recruit threshold, and raw observed
# 0/1 survival transitions jittered underneath.
p3_surv <- ggplot(sv_df, aes(size)) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = population), alpha = 0.25) +
  geom_line(aes(y = estimate, colour = population), linewidth = 0.9) +
  geom_point(data = surv_raw_df, aes(y = surv, colour = population),
             position = position_jitter(height = 0.03, width = 0),
             alpha = 0.15, size = 1.5, show.legend = FALSE) +
  geom_pointrange(data = surv_thresh_tbl,
                    aes(x = x, y = y, ymin = ymin, ymax = ymax),
                    colour = "steelblue", size = 0.8, inherit.aes = FALSE) +
  geom_vline(data = surv_thresh_tbl, aes(xintercept = threshold),
               linetype = "dashed", colour = "grey50", linewidth = 0.5)  +
  geom_text(data = surv_thresh_tbl,
              aes(x = threshold, y = 0.05, label = "recruit\nthreshold"),
              hjust = -0.1, vjust = 0, size = 2.8, colour = "grey50") +
  coord_cartesian(ylim = c(0, 1)) +
  scale_colour_manual(values = sp_colours) + 
  scale_fill_manual(values = sp_colours) +
  facet_wrap(~population, scales = "free_x") +
  labs(x = "Size (cm)", y = "P(survival)") +
  theme(legend.position = "none", 
        strip.text = element_text(color = "transparent"),
        panel.spacing.y = unit(-0.8, "lines"))

p3_break <- ggplot(brk_df, aes(size)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = population), alpha = 0.25) +
    geom_line(aes(y = estimate, colour = population), linewidth = 0.9) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_colour_manual(values = sp_colours) + scale_fill_manual(values = sp_colours) +
    facet_wrap(~population, scales = "free_x", drop = FALSE) +
    labs(x = "Size (cm)", y = "P(breakage)") +
    theme(legend.position = "none", 
          strip.text = element_text(color = "transparent"),
          panel.spacing.y = unit(-0.8, "lines"))

# Theme added to each panel rather than with patchwork's `&`, which fails
# with ggplot2 >= 4.0 and patchwork < 1.3.2 ("operations are possible only
# for numeric, logical or complex types").
th_p3 <- theme(panel.spacing = unit(0.1, "lines"),
               plot.margin   = margin(t = 0, r = 1, b = 1, l = 1),
               plot.tag      = element_text(face = "bold"))
(p3 <- (p3_growth + th_p3) / (p3_surv + th_p3) / (p3_break + th_p3) +
    plot_annotation(tag_levels = "a"))

# Save the plot

ggsave("Results/figures/Figure2.pdf", plot = p3,
       height= 8, width = 10)


# Parameters for the different vital rates

# Growth: size at which each fitted curve crosses the 1:1 line 
# (the "equilibrium" size: below it individuals grow on average, above it
# they shrink/stay flat on average)

growth_crossing <- gr_df |>
  arrange(population, size) |>
  group_by(population) |>
  summarise(
    crossing_size = {
      d <- estimate - size
      idx <- which(diff(sign(d)) != 0)[1]
      if (is.na(idx)) NA_real_ else {
        x0 <- size[idx];   x1 <- size[idx + 1]
        y0 <- d[idx];      y1 <- d[idx + 1]
        x0 - y0 * (x1 - x0) / (y1 - y0)   # linear interpolation to d = 0
      }
    },
    .groups = "drop"
  )
print(growth_crossing, width = Inf)

# Recruit-size threshold + discrete recruit-survival estimate 

recruit_info <- map_dfr(pop_ids, function(pid) {
  pop <- pops[[pid]]
  rs  <- pop$recruit_surv
  tibble(
    population        = pop$label,
    recruit_threshold = if (!is.null(rs)) rs$threshold else NA_real_,
    recruit_surv_mean = if (!is.null(rs)) rs$mean else NA_real_,
    recruit_surv_lo   = if (!is.null(rs)) qbeta(0.025, rs$alpha, rs$beta) else NA_real_,
    recruit_surv_hi   = if (!is.null(rs)) qbeta(0.975, rs$alpha, rs$beta) else NA_real_,
    n_obs             = if (!is.null(rs)) rs$n_obs else NA_integer_,
    n_surv            = if (!is.null(rs)) rs$n_surv else NA_integer_
  )
})
print(recruit_info, width = Inf)

# Breakage probability at median and max observed size, per population 

breakage_at_ref <- map_dfr(pop_ids, function(pid) {
  pop <- pops[[pid]]
  if (is.null(pop$mbreak)) return(NULL)
  med_sz <- median(pop$long_data$size, na.rm = TRUE)
  max_sz <- max(pop$long_data$size, na.rm = TRUE)
  fc <- fitted_curve(pop$mbreak, c(med_sz, max_sz))
  tibble(population = pop$label,
         median_size = med_sz, breakage_at_median = fc$estimate[1],
         max_size = max_sz, breakage_at_max = fc$estimate[2])
})
print(breakage_at_ref, width = Inf)

# Save the numbers quoted in the text

write_csv(growth_crossing, "Results/tables/growth_crossing.csv")
write_csv(recruit_info, "Results/tables/recruit_survival.csv")
write_csv(breakage_at_ref, "Results/tables/breakage_reference_sizes.csv")
