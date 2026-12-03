# --------------------------------------------------------------------------------------- #
# - FILE NAME:   Figure5.R
# - DATE:        04/10/2026
# - DESCRIPTION: Figure 5: support for the alternative stand histories.
#                  (a) Delta QAIC of each history (0 = best supported); values above 30
#                      are drawn as arrows to the edge of the axis, with their value.
#                  (b) the dates each history implies, with 95% profile intervals
#                      corrected for overdispersion (circle = pulse / reset / change in
#                      recruitment; triangle = loss of large individuals). "not
#                      identified" = interval spans the whole period searched.
#                Reads Results/reconstruction (run Code/PopulationReconstruction.R first).
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

rm(list = ls(all = TRUE)) #remove everything

# Libraries

library(dplyr)
library(readr)
library(ggplot2)
library(patchwork)

# Load the results of the reconstruction

D <- "Results/reconstruction"
m <- read_csv(file.path(D, "model_comparison.csv"), show_col_types = FALSE)
g <- read_csv(file.path(D, "gap_test.csv"), show_col_types = FALSE) |> filter(threshold == "q50")

# Panel order and colours

pops_order <- c("G. montagnei 27m", "G. montagnei 50m", "E. zosteroides 50m")
sp_col <- c("G. montagnei 27m" = "#9B6FE8", "G. montagnei 50m" = "#4E19B0", "E. zosteroides 50m" = "#B0A707")
hist_lab <- c(gap = "Loss of large individuals\n+ recruitment pulse", M0_dev = "Reset from bare substrate",
              M2 = "Continuous recruitment,\nchange in level", M1 = "Recruitment pulse,\nintact stand")

best_main <- m |> group_by(pop) |> summarise(best = min(QAIC))
rows <- bind_rows(
  g |> left_join(best_main, by = "pop") |>
    transmute(pop, model = "gap", q = best + dQAIC_vs_best_main,
              year = pulse_year, lo = pulse_lo_q, hi = pulse_hi_q,
              loss = loss_year, loss_lo = loss_lo_q, loss_hi = loss_hi_q),
  m |> filter(model %in% c("M0_dev", "M1", "M2")) |>
    transmute(pop, model, q = QAIC, year = d, lo = d_lo_q, hi = d_hi_q,
              loss = NA_real_, loss_lo = NA_real_, loss_hi = NA_real_)) |>
  group_by(pop) |> mutate(dQAIC = q - min(q)) |> ungroup() |>
  mutate(identified = !(lo <= 1950 & hi >= 1990),
         pop = factor(pop, levels = pops_order),
         history = factor(hist_lab[model], levels = rev(hist_lab)),
         pop_lab = factor(sub(" (\\d+m)$", " \\1", pop), levels = sub(" (\\d+m)$", " \\1", pops_order)))
rows$pop_lab <- factor(sub("m$", " m", as.character(rows$pop)), levels = sub("m$", " m", pops_order))

base_theme <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "italic", hjust = 0, size = 9),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = .3),
        legend.position = "none", plot.tag = element_text(face = "bold"))

# Panel a: Delta QAIC, axis cut at Q_MAX (arrows for larger values)

Q_MAX <- 30
rows <- rows |> mutate(capped = dQAIC > Q_MAX, x_plot = pmin(dQAIC, Q_MAX))
pa <- ggplot(rows, aes(x_plot, history, colour = pop)) +
  annotate("rect", xmin = -Inf, xmax = 2, ymin = -Inf, ymax = Inf, fill = "grey94") +
  geom_segment(data = filter(rows, !capped), aes(x = 0, xend = x_plot, yend = history), linewidth = .5) +
  geom_segment(data = filter(rows, capped), aes(x = 0, xend = x_plot, yend = history), linewidth = .5,
               arrow = grid::arrow(length = grid::unit(.12, "cm"), type = "closed")) +
  geom_point(data = filter(rows, !capped), size = 2.4) +
  geom_text(aes(label = sprintf("%.1f", dQAIC), hjust = ifelse(capped, 1.15, -0.35),
                vjust = ifelse(capped, -0.6, 0.5)), size = 2.6, colour = "grey25") +
  scale_colour_manual(values = sp_col, guide = "none") +
  scale_x_continuous(limits = c(0, Q_MAX), breaks = seq(0, Q_MAX, 10),
                     expand = expansion(mult = c(0, .04))) +
  facet_wrap(~ pop_lab, ncol = 1) +
  labs(x = expression(Delta*"QAIC (0 = best supported)"), y = NULL) + base_theme

# Panel b: dates implied by each history

pb <- ggplot(rows, aes(y = history, colour = pop)) +
  annotate("rect", xmin = 1989, xmax = 1995, ymin = -Inf, ymax = Inf, fill = "grey94") +
  geom_vline(xintercept = 1989, linetype = 2, colour = "grey55", linewidth = .3) +
  geom_linerange(data = filter(rows, identified), aes(xmin = lo, xmax = hi), linewidth = 1.1) +
  geom_point(data = filter(rows, identified), aes(x = year, shape = "Year of pulse, reset or change"), size = 2.2) +
  geom_linerange(data = filter(rows, identified, !is.na(loss)), aes(xmin = loss_lo, xmax = loss_hi),
                 linewidth = .5, position = position_nudge(y = -.22)) +
  geom_point(data = filter(rows, identified, !is.na(loss)), aes(x = loss, shape = "Loss of large individuals"), size = 2.2,
             position = position_nudge(y = -.22)) +
  geom_text(data = filter(rows, !identified), aes(x = 1972, label = "not identified"),
            colour = "grey45", size = 2.6, fontface = "italic") +
  scale_colour_manual(values = sp_col, guide = "none") +
  scale_shape_manual(values = c("Year of pulse, reset or change" = 16, "Loss of large individuals" = 17),
                     breaks = c("Year of pulse, reset or change", "Loss of large individuals")) +
  scale_x_continuous(breaks = seq(1940, 1990, 10)) +
  coord_cartesian(xlim = c(1935, 1997)) +
  facet_wrap(~ pop_lab, ncol = 1) +
  labs(x = "Year", y = NULL, shape = NULL) + base_theme +
  theme(axis.text.y = element_blank(), legend.position = "bottom", legend.text = element_text(size = 8))

th_leg <- theme(legend.position = "bottom", legend.text = element_text(size = 8))
# Combine and save

p <- (pa + th_leg | pb + th_leg) + plot_layout(widths = c(1, 1.1), guides = "collect") +
  plot_annotation(tag_levels = "a", theme = th_leg)
dir.create("Results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("Results/figures/Figure5.pdf", p, width = 7.2, height = 6.2)
ggsave("Results/figures/Figure5.png", p, width = 7.2, height = 6.2, dpi = 300)
