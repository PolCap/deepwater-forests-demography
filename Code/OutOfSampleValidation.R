# --------------------------------------------------------------------------------------- #
# - FILE NAME:   OutOfSampleValidation.R
# - DATE:        27/09/2026
# - DESCRIPTION: Forward projection of the published 1994/1995 size structures with the
#                fitted IPM kernels, compared with the structures observed in 2001 and
#                2005 (Results, "Demography metrics"; Supplementary Material S6, Figure
#                S2). Each case projects the published starting structure with a
#                stochastic library of kernels (one kernel resampled per year, 200
#                replicates) and compares the result with the observed structure:
#                Keyfitz delta(projected, observed) vs delta(start unchanged, observed).
#                A case "beats the null" when the projection is closer than no change.
#                Slow: builds one kernel library per population.
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

rm(list = ls(all = TRUE)) #remove everything

# Libraries

library(ggplot2)

# Load the vital-rate models, the IPM functions and the population registry

source("Code/utils/setup_ipm.R")

# Output folders

dir.create("Results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Results/tables", showWarnings = FALSE, recursive = TRUE)

libs <- list()
get_lib <- function(pid) {
  if (is.null(libs[[pid]])) libs[[pid]] <<- build_lib(pid)
  libs[[pid]]
}

project_forward <- function(pid, start_sizes, n_years, n_rep = 200) {
  lib <- get_lib(pid)
  n0 <- obs_to_mesh(start_sizes, lib$y, lib$h)
  reps <- replicate(n_rep, {
    nt <- n0
    for (t in seq_len(n_years))
      nt <- as.vector(lib$Ks[sample.int(dim(lib$Ks)[1], 1L), , ] %*% nt)
    nt / sum(nt)
  })
  list(y = lib$y, h = lib$h, mean_dist = rowMeans(reps))
}

fwd <- tribble(
  ~pid,   ~from_year, ~to_year,
  "sp27", 1994,       2001,
  "sp50", 1995,       2001,
  "sp50", 1995,       2005,
  "zost", 1995,       2001,
  "zost", 1995,       2005) |>
  pmap_dfr(function(pid, from_year, to_year) {
    start <- hist_expanded |> filter(pid == !!pid, year == from_year) |> pull(size)
    obs   <- pops[[pid]]$long_data |>
      filter(as.integer(as.character(year)) == to_year, !is.na(size), size > 0) |> pull(size)
    if (!length(start) || !length(obs)) return(NULL)
    pr <- project_forward(pid, start, to_year - from_year)
    tibble(population = pops[[pid]]$label, from_year, to_year,
           mean_start_cm = mean(start), mean_observed_cm = mean(obs),
           mean_projected_cm = sum(pr$y * pr$mean_dist) / sum(pr$mean_dist),
           delta_projected = keyfitz_delta(pr$mean_dist, obs_to_mesh(obs, pr$y, pr$h)),
           delta_no_change = keyfitz_delta(obs_to_mesh(start, pr$y, pr$h),
                                           obs_to_mesh(obs, pr$y, pr$h)))
  }) |>
  mutate(beats_null = delta_projected < delta_no_change)

print(fwd, width = Inf)
message("Projection beats the no-change null in ", sum(fwd$beats_null), " of ", nrow(fwd), " cases")
write_csv(fwd, "Results/tables/out_of_sample_validation.csv")

# ---- Supplementary Figure S2 ----
theme_hbar <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = .4),
        axis.line = element_line(colour = "grey30", linewidth = .4),
        axis.ticks = element_line(colour = "grey30", linewidth = .4),
        legend.position = "none")
pSY <- fwd |>
  mutate(case = paste0(population, "\n", from_year, " to ", to_year),
         case = factor(case, levels = rev(unique(case)))) |>
  ggplot(aes(y = case)) +
  geom_segment(aes(x = delta_no_change, xend = delta_projected, yend = case, colour = population),
               linewidth = .7, arrow = grid::arrow(length = grid::unit(.22, "cm"), type = "closed")) +
  geom_point(aes(x = delta_no_change), colour = "grey55", size = 2.6) +
  geom_point(aes(x = delta_projected, colour = population), size = 3.2) +
  scale_colour_manual(values = sp_colours) +
  labs(x = "Keyfitz distance from the observed structure", y = NULL) +
  theme_hbar
ggsave("Results/figures/FigureS2.pdf", pSY, width = 9, height = 4.8)
ggsave("Results/figures/FigureS2.png", pSY, width = 9, height = 4.8, dpi = 300)
