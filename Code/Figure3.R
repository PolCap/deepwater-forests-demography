# --------------------------------------------------------------------------------------- #
# - FILE NAME:   Figure3.R
# - DATE:        27/09/2026
# - DESCRIPTION: Figure 3 (current versus stable-stage size distribution, and time for
#                the current structure to converge on it) and the asymptotic population
#                growth rate of each population (Table S11).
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
library(furrr)
library(future)

# Load the vital-rate models, the IPM functions and the population registry

source("Code/utils/setup_ipm.R")
set.seed(seed)

# Output folders

dir.create("Results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("Results/summaries", showWarnings = FALSE, recursive = TRUE)

# Parallel backend for the stochastic projections

n_workers <- max(1L, parallel::detectCores() - 2L)
plan(multisession, workers = n_workers)
cat(sprintf("Parallel workers: %d\n", n_workers))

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

# Figure 3: Population structure to "climax" -----------------------------------

n_proj <- 200   # projection horizon in years
n_rep  <- 30    # stochastic kernel-library replicates

res_dist   <- list()
res_delta  <- list()
res_lambda <- list()

for (pid in pop_ids) {
  pop <- pops[[pid]]
  cat(sprintf("  Stable stage: %s\n", pop$label))
  
  # ---- Posterior-mean kernel -> stable-stage ("climax") distribution -------
  Kbar_obj <- mk_K_posterior_mean(
    n_kernels = 300, m = m,
    mgrowth = pop$mgrowth, msurv = pop$msurv, mfert = pop$mfert,
    mbreak = pop$mbreak, mgrowth_break = pop$mgrowth_break,
    fec_dist = pop$fec_dist, recruits_size = pop$recruits_size,
    rec_ad = pop$rec_ad, recruit_surv = pop$recruit_surv,
    L = pop$L, U = pop$U, year_mode = "marginal",
    truncate_growth = TRUE, depth = pop$depth, seed = seed
  )
  Kbar <- Kbar_obj$K; y <- Kbar_obj$y; h <- Kbar_obj$h
  
  lambda <- Re(eigen(Kbar, only.values = TRUE)$values[1])
  ev     <- Re(eigen(Kbar)$vectors[, 1])
  climax_dist <- ev / sum(ev)   # dominant right eigenvector, normalized to sum 1
  
  res_lambda[[pid]] <- tibble(population = pop$label, lambda = lambda)
  
  # ---- Current (most recent census) observed size distribution -------------
  last_year <- as.character(max(as.integer(pop$long_data$year), na.rm = TRUE))
  obs_sizes <- pop$long_data |>
    filter(year == last_year, !is.na(size), size > 0) |> pull(size)
  current_dist <- obs_to_mesh(obs_sizes, y, h)
  
  res_dist[[pid]] <- bind_rows(
    tibble(size = y, density = current_dist, population = pop$label, type = "Current"),
    tibble(size = y, density = climax_dist,  population = pop$label, type = "Climax (stable-stage)")
  )
  
  # ---- Project the current distribution forward, track convergence to climax ----
  lib <- mk_K_library(
    time_lib = 100, m = m,
    mgrowth = pop$mgrowth, msurv = pop$msurv, mfert = pop$mfert,
    mbreak = pop$mbreak, mgrowth_break = pop$mgrowth_break,
    fec_dist = pop$fec_dist, recruits_size = pop$recruits_size,
    rec_ad = pop$rec_ad, recruit_surv = pop$recruit_surv,
    L = pop$L, U = pop$U,
    year_mode = "observed", years = pop$years,
    draw_mode = "resample_each_year", truncate_growth = TRUE,
    depth = pop$depth, seed = seed
  )
  Ks <- kernels_to_arrays(lib$Klib)$Ks
  
  # keyfitz_delta() normalizes both vectors internally, so this tracks
  # convergence in size-distribution SHAPE toward climax, regardless of
  # whether total abundance is growing or shrinking (lambda above).
  one_climax_rep <- function(Ks, n0, target_dist, n_proj) {
    n_kernels <- dim(Ks)[1]; nt <- n0; deltas <- numeric(n_proj)
    for (t in seq_len(n_proj)) {
      nt <- as.vector(Ks[sample.int(n_kernels, 1L), , ] %*% nt)
      deltas[t] <- keyfitz_delta(nt, target_dist)
    }
    deltas
  }
  
  delta_mat <- do.call(rbind, future_map(
    seq_len(n_rep), ~ one_climax_rep(Ks, current_dist, climax_dist, n_proj),
    .options = furrr_options(seed = TRUE)
  ))
  
  delta_traj <- tibble(
    time = seq_len(n_proj),
    mean_delta = colMeans(delta_mat, na.rm = TRUE),
    lo_delta   = apply(delta_mat, 2, quantile, 0.10, na.rm = TRUE),
    hi_delta   = apply(delta_mat, 2, quantile, 0.90, na.rm = TRUE),
    population = pop$label
  )
  
  # "Time to reach climax": stochastic year-resampling keeps the kernel
  # jittering from year to year, so delta settles onto a residual floor
  # rather than hitting exactly 0. Convergence time = first year within the
  # 0.02 margin, i.e. "practically converged", not "exactly converged".
  floor_delta    <- min(delta_traj$mean_delta)
  time_to_climax <- delta_traj$time[delta_traj$mean_delta <= floor_delta + 0.02][1]
  
  res_delta[[pid]] <- list(
    traj = delta_traj,
    summary = tibble(population = pop$label, lambda = round(lambda, 4),
                     floor_delta = round(floor_delta, 4),
                     time_to_climax = time_to_climax)
  )
}

dist_compare <- bind_rows(res_dist) |>
  mutate(population = factor(population, levels = names(sp_colours)))
lambda_tbl <- bind_rows(res_lambda)
print(lambda_tbl)

delta_traj_climax <- map_dfr(res_delta, "traj") |>
  mutate(population = factor(population, levels = names(sp_colours)))

climax_time_tbl <- map_dfr(res_delta, "summary") |>
  mutate(population = factor(population, levels = names(sp_colours))) |>
  left_join(delta_traj_climax |> select(population, time, delta_at_time = mean_delta),
            by = c("population", "time_to_climax" = "time"))
print(climax_time_tbl)

# ---- Panel A: current vs. climax size distribution ----

(pa <- ggplot(dist_compare, aes(size, density, colour = type, fill = type)) +
   geom_area(position = "identity", alpha = 0.25) +
   geom_line(linewidth = 0.9) +
   facet_wrap(~population, scales = "free", nrow = 1) +
   scale_colour_manual(values = c("Current" = "steelblue", "Climax (stable-stage)" = "grey30"), name = NULL) +
   scale_fill_manual(values = c("Current" = "steelblue", "Climax (stable-stage)" = "grey30"), name = NULL) +
   labs(x = "Size (cm)", y = "Proportion of individuals") +
   theme(legend.position = "bottom",
         strip.text = element_text(face = "italic"))) 

# ---- Panel B: time required to reach the climax distribution ----

climax_time_tbl <- climax_time_tbl |>
  arrange(time_to_climax) |>
  mutate(label_y = seq(0.29, by = -0.025, length.out = n()))

(pb <- ggplot(delta_traj_climax, aes(time, mean_delta, colour = population, fill = population)) +
    geom_ribbon(aes(ymin = lo_delta, ymax = hi_delta), alpha = 0.15, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.9) +
    geom_vline(data = climax_time_tbl, aes(xintercept = time_to_climax, colour = population),
               linetype = "dashed", linewidth = 0.6, show.legend = FALSE) +
    geom_point(data = climax_time_tbl, aes(x = time_to_climax, y = delta_at_time), size = 3) +
    geom_label(data = climax_time_tbl,
               aes(x = time_to_climax, y = label_y, label = paste0(time_to_climax, " yr"), colour = population),
               inherit.aes = FALSE, hjust = -0.15, size = 4.2, fontface = "bold",
               fill = scales::alpha("white", 0.85), label.size = 0, label.padding = unit(0.15, "lines"),
               show.legend = FALSE) +
    scale_colour_manual(values = sp_colours, name = NULL) +
    scale_fill_manual(values = sp_colours, name = NULL) +
    labs(x = "Projection year", y = "Mean Keyfitz delta") +
    theme(legend.position = c(0.85, 0.8),
          legend.text = element_text(size = 12, face = "italic"),
          legend.background = element_rect(fill = scales::alpha("white", 0.7), colour = NA)))

th_tag <- theme(plot.tag = element_text(face = "bold"))
(fig3 <- (pa + th_tag) / (pb + th_tag) + plot_annotation(tag_levels = "a"))

ggsave("Results/figures/Figure3.pdf", plot=fig3,
       width = 12, height = 8)

# For results writing

# exact convergence time + residual floor per population (already computed)
print(climax_time_tbl, n = Inf)

# asymptotic growth rate, to state whether each population is converging
# toward climax while still growing, shrinking, or stable in total size
print(lambda_tbl, n = Inf)

# initial mismatch (current vs. climax) before any projection
delta_traj_climax |> filter(time == 1) |> select(population, mean_delta)

# quantify "excess of small individuals" precisely: proportion of the
# distribution below a threshold size, current vs. climax, per population
threshold_tbl <- tibble(population = names(sp_colours),
                        thresh = c(15, 15, 10))  # adjust cm thresholds per population as appropriate
dist_compare |>
  left_join(threshold_tbl, by = "population") |>
  group_by(population, type) |>
  summarise(pct_below_threshold = 100 * sum(density[size < first(thresh)]) / sum(density), .groups = "drop") |>
  pivot_wider(names_from = type, values_from = pct_below_threshold)

# Save the numbers quoted in the text and in the Supplementary Material

write_csv(lambda_tbl, "Results/tables/lambda.csv")
write_csv(climax_time_tbl, "Results/tables/time_to_stable_stage.csv")
saveRDS(list(lambda_tbl = lambda_tbl, climax_time_tbl = climax_time_tbl,
             dist_compare = dist_compare,
             settings = list(m = m, n_kernels = 300, n_proj = n_proj, n_rep = n_rep)),
        "Results/summaries/Figure3.rds")
