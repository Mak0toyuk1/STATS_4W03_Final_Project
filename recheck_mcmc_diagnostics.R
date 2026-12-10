# Verify population-level enrollment MCMC diagnostics directly from archived fits.
# Requires R packages: brms, rstan, posterior.
# Place this script beside the two .rds files, or run with the .rds directory
# as the working directory. This does not refit or resample either model.

suppressPackageStartupMessages({
  library(brms)
  library(rstan)
  library(posterior)
})

m3 <- readRDS("model3_brms_enrollment_original_priors_v1.rds")$fit
dmm <- readRDS("participant_DMM_enrollment_fit.rds")

get_diagnostics <- function(fit, model, variables, max_depth = 12L) {
  draws <- posterior::as_draws_array(as.array(fit))
  stopifnot(all(variables %in% posterior::variables(draws)))
  s <- posterior::summarise_draws(
    posterior::subset_draws(draws, variable = variables),
    posterior::rhat, posterior::ess_bulk, posterior::ess_tail
  )
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  summary <- data.frame(
    Model = model,
    Post_warmup_draws = sum(vapply(sp, nrow, integer(1))),
    Max_Rhat = max(s$rhat),
    Min_Bulk_ESS = min(s$ess_bulk),
    Min_Tail_ESS = min(s$ess_tail),
    Divergent_transitions = sum(vapply(sp, function(x) sum(x[, "divergent__"]), numeric(1))),
    Max_treedepth_12_hits = sum(vapply(sp, function(x) sum(x[, "treedepth__"] >= max_depth), numeric(1))),
    row.names = NULL
  )
  list(summary = summary, per_parameter = data.frame(Model = model, s))
}

m3_draws <- posterior::as_draws_array(as.array(m3))
m3_vars <- grep("^(b_|sd_)", posterior::variables(m3_draws), value = TRUE)
dmm_vars <- c("pi_fast", "m", "delta", "tau_mu", "gamma0", "omega",
              "mu_fast_pop", "mu_slow_pop")

out_m3 <- get_diagnostics(m3, "Model 3", m3_vars)
out_dmm <- get_diagnostics(dmm, "DMM", dmm_vars)

print(rbind(out_m3$summary, out_dmm$summary), row.names = FALSE)
write.csv(rbind(out_m3$summary, out_dmm$summary),
          "mcmc_diagnostics_comparable_R.csv", row.names = FALSE)
write.csv(rbind(out_m3$per_parameter, out_dmm$per_parameter),
          "mcmc_diagnostics_per_parameter_R.csv", row.names = FALSE)
