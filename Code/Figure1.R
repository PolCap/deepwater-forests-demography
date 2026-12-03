# --------------------------------------------------------------------------------------- #
# - FILE NAME:   Figure1.R
# - DATE:        27/09/2026
# - DESCRIPTION: Figure 1 (size structure of the three populations, 1994-2011) and the
#                size-structure statistics (Results, "Evolution of size structure over
#                time"; Supplementary Material S2, Tables S1-S3):
#                  1. Trend within 2001-2011: Kendall's tau between year and the yearly
#                     median, mean and fraction of individuals < 4 cm.
#                  2. Differences between populations: Wilcoxon rank-sum tests on all
#                     individual-years pooled and on the 2011 census alone.
#                  3. Long-term change: two-sample Kolmogorov-Smirnov tests of the first
#                     published survey (June 1994 at 27 m; October 1995 at 50 m) against
#                     the 2001 and 2011 census, and of the 1995 and 2005 published
#                     surveys at 50 m. The published histograms give only class
#                     frequencies, so each class is expanded into its n individuals
#                     spread uniformly within the class (seeded).
#                Only individuals measured in each year are used (no filling).
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

rm(list = ls(all = TRUE)) #remove everything

# Libraries

library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(readxl)
library(ggplot2)

# Output folders

dir.create("Results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Results/tables", showWarnings = FALSE, recursive = TRUE)

# Settings

seed <- 123
YEARS <- 2001:2011          # census window of the IPMs
THRESH <- 4                 # cm; recruit threshold used throughout the paper

sp_colours <- c("G. montagnei 27m" = "#9B6FE8", "G. montagnei 50m" = "#4E19B0",
                "E. zosteroides 50m" = "#B0A707")
labels <- c(sp27 = "G. montagnei 27m", sp50 = "G. montagnei 50m", zost = "E. zosteroides 50m")

# ---- 1. Census: individuals measured in each year --------------------------

# Hand-entered sheets contain "?" and comma decimals ("29,5").
as_size <- function(x) {
  x <- gsub(",", ".", as.character(x), fixed = TRUE)
  x[!grepl("^\\s*-?[0-9.]+\\s*$", x) | is.na(x)] <- NA_character_
  as.numeric(x)
}
to_long <- function(df, pid) {
  yc <- as.character(YEARS)
  df |> mutate(id = row_number()) |> select(id, all_of(yc)) |>
    mutate(across(all_of(yc), as_size)) |>
    pivot_longer(all_of(yc), names_to = "year", values_to = "size") |>
    mutate(year = as.integer(year), pid = pid) |>
    filter(!is.na(size), size > 0)
}

o27 <- read_excel("Data/census_27m_2001_2015.xlsx")
names(o27) <- sub("\\.0$", "", names(o27))
names(o27)[grepl("^Esp", names(o27))] <- "sp"
c50 <- read_csv("Data/census_50m_2001_2015.csv", show_col_types = FALSE)
names(c50) <- sub("^﻿", "", names(c50))

census <- bind_rows(
  o27 |> filter(!is.na(Quadrat), sp == "spinosa") |> to_long("sp27"),
  c50 |> filter(Sp == "spinosa") |> to_long("sp50"),
  c50 |> filter(Sp == "zosteroides") |> to_long("zost")) |>
  mutate(population = labels[pid])

# ---- 2. Published surveys (digitised) --------------------------------------
# Data/historical_size_distributions.csv: Ballesteros et al. 1998 Fig. 5
# (June 1994, 27 m) and 2009 Fig. 3 (October 1995 and 2005, 45 m = our 50-m
# stand). Class labels are class centres (this reproduces the papers' means).

hist_map <- tribble(~pid, ~species, ~depth_m,
                    "sp27", "G. montagnei", 27, "sp50", "G. montagnei", 45, "zost", "E. zosteroides", 45)
expand_hist <- function(df, seed_offset) {
  set.seed(seed + seed_offset)
  cnt <- round(df$freq_pct / 100 * unique(df$n))
  unlist(Map(function(mid, w, k) if (k > 0) runif(k, max(mid - w / 2, 0), mid + w / 2) else numeric(0),
             df$size_class_cm, df$class_width_cm, cnt))
}
hist_sizes <- read_csv("Data/historical_size_distributions.csv", show_col_types = FALSE) |>
  filter(site == "Garganelu") |>
  inner_join(hist_map, by = c("species", "depth_m")) |>
  group_by(pid, year) |>
  group_modify(~ tibble(size = expand_hist(.x, .y$year))) |>
  ungroup() |>
  mutate(population = labels[pid])

# ---- 3. Figure 1 ------------------------------------------------------------

ridge_all <- bind_rows(
  census |> mutate(src = "annual census (tagged)"),
  hist_sizes |> filter(year %in% c(1994, 1995)) |> mutate(src = "published quadrats (digitised)")) |>
  mutate(population = factor(population, levels = names(sp_colours)), year = factor(year))

p1 <- ggplot(ridge_all, aes(size, year, fill = population, alpha = src, linetype = src)) +
  ggridges::geom_density_ridges(scale = 2.2, rel_min_height = .01, colour = "white",
                                quantile_lines = TRUE, quantiles = 2,
                                vline_color = "black", vline_size = .6, from = 0) +
  scale_fill_manual(values = sp_colours, guide = "none") +
  scale_alpha_manual(values = c("annual census (tagged)" = .75, "published quadrats (digitised)" = .35)) +
  scale_linetype_manual(values = c("annual census (tagged)" = "solid", "published quadrats (digitised)" = "dashed")) +
  facet_wrap(~ population, scales = "free_x", ncol = 3) +
  labs(x = "Main axis length (cm)", y = NULL, alpha = NULL, linetype = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom", strip.text = element_text(face = "italic"),
        panel.grid = element_blank(), axis.line.x = element_line(colour = "black", linewidth = .5))
ggsave("Results/figures/Figure1.pdf", p1, height = 8.5, width = 10)
ggsave("Results/figures/Figure1.png", p1, height = 8.5, width = 10, dpi = 300, bg = "white")

# ---- 4. Yearly summary and trends (2001-2011) -------------------------------

by_year <- census |>
  group_by(population, year) |>
  summarise(n = n(), median = median(size), mean = mean(size), max = max(size),
            n_below = sum(size < THRESH), frac_below = mean(size < THRESH), .groups = "drop")
write_csv(by_year, "Results/tables/size_structure_by_year.csv")

kendall <- function(x, y) {
  k <- suppressWarnings(cor.test(x, y, method = "kendall"))
  c(tau = unname(k$estimate), p = k$p.value)
}
trends <- by_year |>
  group_by(population) |>
  summarise(median_first = first(median), median_last = last(median),
            mean_first = first(mean), mean_last = last(mean),
            tau_median = kendall(year, median)["tau"], p_median = kendall(year, median)["p"],
            tau_mean = kendall(year, mean)["tau"], p_mean = kendall(year, mean)["p"],
            tau_below = kendall(year, frac_below)["tau"], p_below = kendall(year, frac_below)["p"],
            pct_below_overall = 100 * sum(n_below) / sum(n), max_pct_below = 100 * max(frac_below),
            .groups = "drop")
write_csv(trends, "Results/tables/size_structure_trends.csv")

# ---- 5. Differences between populations -------------------------------------

pairs <- combn(names(sp_colours), 2, simplify = FALSE)
between <- map_dfr(pairs, function(pr) {
  a_all <- census$size[census$population == pr[1]]; b_all <- census$size[census$population == pr[2]]
  a11 <- census$size[census$population == pr[1] & census$year == 2011]
  b11 <- census$size[census$population == pr[2] & census$year == 2011]
  tibble(pop_a = pr[1], pop_b = pr[2],
         median_a = median(a_all), median_b = median(b_all), max_a = max(a_all), max_b = max(b_all),
         p_pooled = suppressWarnings(wilcox.test(a_all, b_all))$p.value,
         median_a_2011 = median(a11), median_b_2011 = median(b11),
         p_2011 = suppressWarnings(wilcox.test(a11, b11))$p.value)
})
write_csv(between, "Results/tables/size_structure_between_populations.csv")

# ---- 6. Long-term change: published surveys vs census (KS) -----------------

ks_row <- function(a, b, pop, from, to) {
  k <- suppressWarnings(ks.test(a, b))
  tibble(population = pop, from = from, to = to, n_from = length(a), n_to = length(b),
         median_from = median(a), median_to = median(b), mean_from = mean(a), mean_to = mean(b),
         max_to = max(b), D = unname(k$statistic), p = k$p.value)
}
long_term <- bind_rows(
  map_dfr(names(labels), function(p_id) {
    h <- hist_sizes |> filter(pid == p_id, year %in% c(1994, 1995))
    map_dfr(c(2001, 2011), function(y)
      ks_row(h$size, census$size[census$pid == p_id & census$year == y],
             labels[[p_id]], paste(unique(h$year), "quadrats"), paste(y, "census")))
  }),
  map_dfr(c("sp50", "zost"), function(p_id) {
    a <- hist_sizes |> filter(pid == p_id, year == 1995); b <- hist_sizes |> filter(pid == p_id, year == 2005)
    ks_row(a$size, b$size, labels[[p_id]], "1995 quadrats", "2005 quadrats")
  }))
write_csv(long_term, "Results/tables/size_structure_long_term_tests.csv")

print(trends, width = Inf); print(between, width = Inf); print(long_term, width = Inf)
