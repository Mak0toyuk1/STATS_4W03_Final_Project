# Hierarchical within-participant two-Gaussian mixture for the i -> o interval.
# Fits retained intervals <= 500 ms, with a properly normalized right-truncated
# likelihood. The excluded observations are not overwritten or deleted.
# Requires R >= 4.0 and rstan using modern Stan array syntax.
# Run this entire file using source("10_hierarchical_DMM_trim500.R").

suppressPackageStartupMessages(library(rstan))
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = min(4L, parallel::detectCores()))

input_path <- "/home/evo/McMaster/keystroke_proj/scripts_evo/output/action_attempts.csv"
out_dir <- "/home/evo/McMaster/keystroke_proj/scripts_evo/output/hierarchical_dmm_i4_trim500"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# 1. Rebuild the data inside this script; no objects from the console needed
# -------------------------------------------------------------------------
stopifnot(file.exists(input_path))
action <- read.csv(input_path, stringsAsFactors = FALSE)
required <- c("participant_id", paste0("log_pp_", 1:5))
stopifnot(all(required %in% names(action)))
valid <- Reduce(`&`, lapply(action[paste0("log_pp_", 1:5)], is.finite))
action <- action[valid, , drop = FALSE]

cutoff_ms <- 500
fast_threshold_ms <- 110
retained <- action[action$log_pp_4 <= log(cutoff_ms), , drop = FALSE]
retained$participant_id <- factor(as.character(retained$participant_id))
participant_ids <- levels(retained$participant_id)
pid <- as.integer(retained$participant_id)
n_i <- tabulate(pid, nbins = length(participant_ids))
observed_fast_i <- tabulate(pid[retained$log_pp_4 < log(fast_threshold_ms)],
                            nbins = length(participant_ids))
stopifnot(nrow(retained) > 0, all(n_i > 0), all(retained$log_pp_4 <= log(cutoff_ms)))
observed_always_slow <- sum(observed_fast_i == 0L)
cat("Original attempts:", nrow(action), "\n")
cat("Removed intervals above", cutoff_ms, "ms:", nrow(action) - nrow(retained), "\n")
cat("Retained intervals:", nrow(retained), "Participants:", length(n_i), "\n")
cat("Observed always-slow participants:", observed_always_slow, "\n")

stan_data <- list(
  N = as.integer(nrow(retained)),
  I = as.integer(length(n_i)),
  pid = as.integer(pid),
  n_i = as.integer(n_i),
  y = as.numeric(retained$log_pp_4),
  upper_log = as.numeric(log(cutoff_ms)),
  fast_log = as.numeric(log(fast_threshold_ms))
)

# -------------------------------------------------------------------------
# 2. Ben's three independent hierarchies, with ordered individual means.
#    The joint prior for two independent normals is normalized after
#    restricting mu_low_i < mu_high_i, preventing label switching.
#    Shared sigma_i across the two within-person timing components.
# -------------------------------------------------------------------------
stan_code <- r"-(
data {
  int<lower=1> N;
  int<lower=1> I;
  array[N] int<lower=1, upper=I> pid;
  array[I] int<lower=1> n_i;
  vector[N] y;
  real upper_log;
  real fast_log;
}
parameters {
  // Participant-specific mixture probabilities via logit-normal hierarchy.
  real eta_pop;
  real<lower=0> tau_p;
  vector[I] eta_raw;

  // Population centers for the low and high timing components.
  real m;
  real<lower=0> delta;
  real<lower=0> tau_low;
  real<lower=0> tau_high;
  array[I] ordered[2] mu_i;

  // Participant-specific residual SDs, retained from DMM Model 2.
  real gamma0;
  real<lower=0> omega;
  vector[I] sigma_raw;
}
transformed parameters {
  real mu_low_pop = m - 0.5 * delta;
  real mu_high_pop = m + 0.5 * delta;
  vector<lower=0, upper=1>[I] p_low;
  vector<lower=0>[I] sigma_i;
  for (i in 1:I) {
    p_low[i] = inv_logit(eta_pop + tau_p * eta_raw[i]);
    sigma_i[i] = exp(gamma0 + omega * sigma_raw[i]);
  }
}
model {
  // Previously used broad component-location and residual-SD priors.
  m ~ normal(log(120), 0.4);
  delta ~ normal(0, 0.65);          // Half-Normal from delta >= 0.
  tau_low ~ normal(0, 0.30);       // Half-Normal.
  tau_high ~ normal(0, 0.30);      // Half-Normal.
  gamma0 ~ normal(log(0.35), 0.45);
  omega ~ normal(0, 0.40);         // Half-Normal.
  sigma_raw ~ std_normal();

  // New weakly regularizing priors for person-specific mixture weights.
  eta_pop ~ normal(0, 1.5);
  tau_p ~ normal(0, 1.5);          // Half-Normal.
  eta_raw ~ std_normal();

  // Independent Normal location hierarchies, conditioned on ordering.
  // Without the normalization term this would impose an unintended
  // hyperparameter-dependent prior through the ordering restriction.
  for (i in 1:I) {
    target += normal_lpdf(mu_i[i][1] | mu_low_pop, tau_low);
    target += normal_lpdf(mu_i[i][2] | mu_high_pop, tau_high);
  }
  target += -I * normal_lcdf(
    0 | mu_low_pop - mu_high_pop,
    sqrt(square(tau_low) + square(tau_high))
  );

  // Mixture is at the *observation* level; p_low is shared within person.
  // Normalize each log-density by Pr(Y <= log(500)) to fit the retained
  // observations with an explicit right-truncated likelihood.
  for (j in 1:N) {
    int i = pid[j];
    real lp_y = log_mix(
      p_low[i],
      normal_lpdf(y[j] | mu_i[i][1], sigma_i[i]),
      normal_lpdf(y[j] | mu_i[i][2], sigma_i[i])
    );
    real lp_keep = log_mix(
      p_low[i],
      normal_lcdf(upper_log | mu_i[i][1], sigma_i[i]),
      normal_lcdf(upper_log | mu_i[i][2], sigma_i[i])
    );
    target += lp_y - lp_keep;
  }
}
generated quantities {
  vector<lower=0, upper=1>[I] p_fast_retained;
  vector<lower=0, upper=1>[I] p_low_given_retained;
  int<lower=0> n_always_slow_rep = 0;
  int<lower=0> n_mixed_rep = 0;
  int<lower=0> n_always_fast_rep = 0;
  int<lower=0> total_fast_rep = 0;

  for (i in 1:I) {
    real lp_low_keep = normal_lcdf(upper_log | mu_i[i][1], sigma_i[i]);
    real lp_high_keep = normal_lcdf(upper_log | mu_i[i][2], sigma_i[i]);
    real log_keep = log_mix(p_low[i], lp_low_keep, lp_high_keep);
    real log_fast = log_mix(
      p_low[i],
      normal_lcdf(fast_log | mu_i[i][1], sigma_i[i]),
      normal_lcdf(fast_log | mu_i[i][2], sigma_i[i])
    );
    int k_fast;

    // Pr(Y < 110 ms | Y <= 500 ms, parameters).
    p_fast_retained[i] = fmin(1, exp(log_fast - log_keep));
    // Useful for interpreting the components after selection.
    p_low_given_retained[i] = exp(log(p_low[i]) + lp_low_keep - log_keep);
    k_fast = binomial_rng(n_i[i], p_fast_retained[i]);
    total_fast_rep += k_fast;

    if (k_fast == 0) {
      n_always_slow_rep += 1;
    } else if (k_fast == n_i[i]) {
      n_always_fast_rep += 1;
    } else {
      n_mixed_rep += 1;
    }
  }
}
)-"

# -------------------------------------------------------------------------
# 3. Syntax-check first; compile only if syntax check succeeds
# -------------------------------------------------------------------------
model_file <- file.path(out_dir, "hierarchical_i4_trim500_v1.stan")
fit_file <- file.path(out_dir, "hierarchical_i4_trim500_v1_fit.rds")
writeLines(stan_code, model_file)
invisible(rstan::stanc(file = model_file,
                      model_name = "hierarchical_i4_trim500_v1"))
cat("Stan syntax check passed.\n")

if (file.exists(fit_file)) {
  cat("Loading the existing fitted model:\n", fit_file, "\n")
  fit_hier <- readRDS(fit_file)
} else {
  compiled <- rstan::stan_model(
    file = model_file,
    model_name = "hierarchical_i4_trim500_v1"
  )
  fit_hier <- rstan::sampling(
    object = compiled,
    data = stan_data,
    chains = 4,
    iter = 3000,
    warmup = 1500,
    cores = min(4L, parallel::detectCores()),
    seed = 20261204,
    control = list(adapt_delta = 0.98, max_treedepth = 12),
    refresh = 250
  )
  if (fit_hier@mode != 0L) stop("Sampling did not finish successfully.")
  saveRDS(fit_hier, fit_file)
}

# -------------------------------------------------------------------------
# 4. Convergence checks (including warnings from each HMC chain)
# -------------------------------------------------------------------------
main_pars <- c("eta_pop", "tau_p", "m", "delta", "tau_low",
               "tau_high", "gamma0", "omega", "mu_low_pop",
               "mu_high_pop")
print(fit_hier, pars = main_pars, probs = c(0.025, 0.5, 0.975))

chain_info <- rstan::get_sampler_params(fit_hier, inc_warmup = FALSE)
n_div <- sum(vapply(chain_info, function(x) sum(x[, "divergent__"]), numeric(1)))
n_td <- sum(vapply(chain_info, function(x) sum(x[, "treedepth__"] >= 12), numeric(1)))
cat("Divergences:", n_div, "\n")
cat("Maximum treedepth hits:", n_td, "\n")

# -------------------------------------------------------------------------
# 5. PPC on the retained-data target (<= 500 ms)
# -------------------------------------------------------------------------
draws <- rstan::extract(fit_hier,
                        pars = c("n_always_slow_rep", "n_mixed_rep",
                                 "n_always_fast_rep", "total_fast_rep",
                                 "p_fast_retained", "p_low",
                                 "sigma_i"))
ppc <- data.frame(
  category = c("Always slow", "Mixed", "Always fast"),
  observed = c(sum(observed_fast_i == 0),
               sum(observed_fast_i > 0 & observed_fast_i < n_i),
               sum(observed_fast_i == n_i)),
  predicted_median = c(median(draws$n_always_slow_rep),
                       median(draws$n_mixed_rep),
                       median(draws$n_always_fast_rep)),
  predicted_lo = c(quantile(draws$n_always_slow_rep, .025),
                   quantile(draws$n_mixed_rep, .025),
                   quantile(draws$n_always_fast_rep, .025)),
  predicted_hi = c(quantile(draws$n_always_slow_rep, .975),
                   quantile(draws$n_mixed_rep, .975),
                   quantile(draws$n_always_fast_rep, .975))
)
cat("\nPosterior predictive counts for RETAINED attempts:\n")
print(ppc, row.names = FALSE, digits = 3)
write.csv(ppc, file.path(out_dir, "ppc_counts_v1.csv"), row.names = FALSE)
cat("Observed fast intervals:", sum(observed_fast_i),
    "Predicted median:", median(draws$total_fast_rep), "\n")

# Averages over posterior draws, then over the participants' observed attempts.
participant_summary <- data.frame(
  participant_id = participant_ids,
  n = n_i,
  observed_fast = observed_fast_i,
  observed_fast_fraction = observed_fast_i / n_i,
  predicted_fast_fraction = colMeans(draws$p_fast_retained),
  mean_low_component_weight = colMeans(draws$p_low),
  median_residual_SD = apply(draws$sigma_i, 2, median)
)
participant_summary$expected_fast <- participant_summary$n *
                                     participant_summary$predicted_fast_fraction
write.csv(participant_summary,
          file.path(out_dir, "participant_summary_v1.csv"), row.names = FALSE)

# Base R plot avoids dependencies and survives noninteractive source().
png(file.path(out_dir, "always_slow_ppc_v1.png"),
    width = 1100, height = 700, res = 130)
hist(draws$n_always_slow_rep,
     breaks = seq(-0.5, length(n_i) + 0.5, by = 1),
     col = "steelblue", border = "white",
     main = "Hierarchical DMM: always-slow posterior predictive count",
     sub = "Conditioned on i -> o intervals <= 500 ms",
     xlab = "Number of always-slow participants")
abline(v = observed_always_slow, col = "red", lwd = 3)
legend("topright", legend = paste("Observed:", observed_always_slow),
       lty = 1, lwd = 3, col = "red", bty = "n")
dev.off()

cat("\nSaved fit, CSV summaries, and PPC plot to:\n", out_dir, "\n")



# Trace plots for poorly mixing parameters
rstan::traceplot(
  fit_hier,
  pars = c(
    "eta_pop", "tau_p",
    "m", "delta",
    "tau_low", "tau_high"
  )
)

# Pairwise posterior geometry
pairs(
  fit_hier,
  pars = c(
    "eta_pop", "tau_p",
    "m", "delta"
  )
)

pairs(
  fit_hier,
  pars = c(
    "tau_low", "tau_high",
    "gamma0", "omega"
  )
)
