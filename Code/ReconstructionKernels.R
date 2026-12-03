# --------------------------------------------------------------------------------------- #
# - FILE NAME:   ReconstructionKernels.R
# - DATE:        28/09/2026
# - DESCRIPTION: Survival-growth kernels (P) of the main IPM on the mesh used for the
#                reconstruction of stand history (0-60 cm, 120 classes, h = 0.5 cm), so
#                that the reconstruction uses the same vital-rate models as the rest of
#                the paper: Bayesian growth with size-dependent variance, breakage mixture
#                for G. montagnei, survival with its ceiling, Beta-Binomial survival below
#                4 cm, year effects marginalised. The mesh reaches 60 cm for all stands
#                because the 1995 quadrats at 50 m hold G. montagnei of up to 49 cm.
#                Saves Results/models/reconstruction_ipm_kernels.rds with
#                  P_mean[[pid]]   posterior-mean P (300 draws, as for lambda)
#                  P_draws[[pid]]  RK_NDRAW single-draw P, used by the uncertainty
#                                  replicates of the reconstruction.
#                Only P is used: in the reconstruction, recruitment is a parameter of
#                each history. ~15-45 min.
# - AUTHORS:     Pol Capdevila Lanzaco (pcapdevila@ub.edu)
# --------------------------------------------------------------------------------------- #

rm(list = grep("^RK_", ls(all = TRUE), value = TRUE, invert = TRUE)) #remove everything except run options

# Load the vital-rate models, the IPM functions and the population registry

source("Code/utils/setup_ipm.R")
if (!exists("RK_NDRAW")) RK_NDRAW <- 100
if (!exists("RK_NMEAN")) RK_NMEAN <- 300
RK_L <- 0; RK_U <- 60; RK_M <- 120

p_kernel <- function(pop, one_draw = TRUE, n_kernels = RK_NMEAN, seed_k = seed) {
  args <- list(m = RK_M, mgrowth = pop$mgrowth, msurv = pop$msurv, mfert = pop$mfert,
               fec_dist = pop$fec_dist, recruits_size = pop$recruits_size,
               rec_ad = pop$rec_ad, recruit_surv = pop$recruit_surv,
               mbreak = pop$mbreak, mgrowth_break = pop$mgrowth_break,
               L = RK_L, U = RK_U, truncate_growth = TRUE, depth = pop$depth)
  if (one_draw) { set.seed(seed_k); return(do.call(mk_K_marginal, args)$P) }
  do.call(mk_K_posterior_mean, c(args, list(n_kernels = n_kernels, year_mode = "marginal",
                                            seed = seed_k)))$P
}

out <- list(P_mean = list(), P_draws = list(),
            mesh = list(L = RK_L, U = RK_U, m = RK_M),
            settings = list(n_mean = RK_NMEAN, n_draw = RK_NDRAW, seed = seed,
                            ceiling = CEILING_VALUE, created = Sys.time()))
for (pid in pop_ids) {
  message("kernels: ", pops[[pid]]$label)
  out$P_mean[[pid]]  <- p_kernel(pops[[pid]], one_draw = FALSE)
  out$P_draws[[pid]] <- lapply(seq_len(RK_NDRAW), function(b) p_kernel(pops[[pid]], seed_k = seed + b))
  s <- colSums(out$P_mean[[pid]])
  message(sprintf("  survival (column sums) at 2 / 10 / 20 / 30 cm: %s",
                  paste(round(s[c(4, 20, 40, 60)], 3), collapse = " / ")))
}
saveRDS(out, "Results/models/reconstruction_ipm_kernels.rds")
message("saved Results/models/reconstruction_ipm_kernels.rds")
