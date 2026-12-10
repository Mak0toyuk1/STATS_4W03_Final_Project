# DMM lightning-round ablation study (clean v1)
# One model at a time: baseline, skew-normal, Student-t, session, group SD.
# Run as a WHOLE script: source("DMM_lightning_round_clean.R")
# Do not paste the embedded Stan program into the R console.
# Requires R >= 4.0, rstan, dplyr, ggplot2.
# Note: baseline is distributionally equivalent to DMM 2 but explicitly
# samples theta instead of analytically integrating it out.
# Existing older fit files are not reused.

library(dplyr)
library(ggplot2)
library(rstan)

rstan_options(auto_write = TRUE)
options(mc.cores = 4)

input_path <- "/home/evo/McMaster/keystroke_proj/scripts_evo/output/action_attempts.csv"
out_dir <- "/home/evo/McMaster/keystroke_proj/scripts_evo/output/dmm_lightning"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obs <- read.csv(input_path) %>%
  filter(if_all(all_of(paste0("log_pp_", 1:5)), is.finite)) %>%
  mutate(
    participant_id = factor(participant_id),
    session_key = interaction(participant_id, week, session_num, drop = TRUE)
  ) %>%
  arrange(participant_id, week, session_num)

I <- nlevels(obs$participant_id)
N <- nrow(obs)
pid <- as.integer(obs$participant_id)
n_i <- tabulate(pid, nbins = I)
first_i <- cumsum(c(1L, head(n_i, -1L)))
last_i <- cumsum(n_i)
session_id <- as.integer(factor(obs$session_key))
S <- max(session_id)
stopifnot(N > 0, all(n_i > 0), last_i[I] == N)

observed_fast_i <- tabulate(pid[exp(obs$log_pp_4) < 110], nbins = I)
observed_always_slow <- sum(observed_fast_i == 0)
observed_over_1000 <- sum(exp(obs$log_pp_4) > 1000)
observed_total_fast <- sum(observed_fast_i)
cat("Participants:", I, "Attempts:", N,
    "Observed always-slow:", observed_always_slow, "\n")

stan_code <- r"-(
data {
  int<lower=1> N;
  int<lower=1> I;
  int<lower=1> S;
  vector[N] y;
  array[I] int<lower=1> first_i;
  array[I] int<lower=1> last_i;
  array[N] int<lower=1> session_id;
  int<lower=0, upper=4> variant;
  real threshold_log;
  real upper_log;
}
parameters {
  real m;
  real<lower=0> delta;
  real<lower=0> tau;
  real<lower=0, upper=1> pi_fast;
  vector[I] theta;
  real gamma0;
  real<lower=0> omega;
  vector[I] sigma_raw;

  // Only one of these extensions affects each variant's likelihood.
  real skew_alpha;
  real<lower=0> nu_extra;
  real<lower=0> kappa;
  vector[S] session_raw;
  real sd_shift;
}
transformed parameters {
  real mu_fast = m - 0.5 * delta;
  real mu_slow = m + 0.5 * delta;
  vector<lower=0>[I] sigma_base = exp(gamma0 + omega * sigma_raw);
}
model {
  // DMM2 priors (unchanged)
  m ~ normal(log(120), 0.4);
  delta ~ normal(0, 0.65);
  tau ~ normal(0, 0.30);
  pi_fast ~ beta(2, 2);
  gamma0 ~ normal(log(0.35), 0.45);
  omega ~ normal(0, 0.40);
  sigma_raw ~ std_normal();

  // New priors for ablations, unused ones integrate out.
  skew_alpha ~ normal(0, 2);     // A: skewness
  nu_extra ~ gamma(2, 0.1);      // B: nu = 2 + nu_extra
  kappa ~ normal(0, 0.15);       // C: Half-Normal session SD
  session_raw ~ std_normal();
  sd_shift ~ normal(0, 0.40);    // D: difference in group log-SDs

  for (i in 1:I) {
    if (variant == 4) {
      // D: a single class per participant controls BOTH mean and SD.
      real sig_f = sigma_base[i] * exp(0.5 * sd_shift);
      real sig_s = sigma_base[i] * exp(-0.5 * sd_shift);
      real lp_f = normal_lpdf(theta[i] | mu_fast, tau);
      real lp_s = normal_lpdf(theta[i] | mu_slow, tau);
      for (j in first_i[i]:last_i[i]) {
        lp_f += normal_lpdf(y[j] | theta[i], sig_f);
        lp_s += normal_lpdf(y[j] | theta[i], sig_s);
      }
      target += log_mix(pi_fast, lp_f, lp_s);
    } else {
      // Baseline, A, B, C: marginalize ONE class per participant.
      target += log_mix(
        pi_fast,
        normal_lpdf(theta[i] | mu_fast, tau),
        normal_lpdf(theta[i] | mu_slow, tau)
      );

      if (variant == 1) {
        // A: skew-normal, reparameterized so theta is mean,
        // sigma_base is standard deviation (not native shape scale).
        real d = skew_alpha / sqrt(1 + square(skew_alpha));
        real scale = sigma_base[i] / sqrt(1 - (2 / pi()) * square(d));
        real loc = theta[i] - scale * d * sqrt(2 / pi());
        for (j in first_i[i]:last_i[i])
          target += skew_normal_lpdf(y[j] | loc, scale, skew_alpha);
      } else if (variant == 2) {
        // B: Student-t with finite SD equal to sigma_base.
        real nu = 2 + nu_extra;
        real scale = sigma_base[i] * sqrt((nu - 2) / nu);
        for (j in first_i[i]:last_i[i])
          target += student_t_lpdf(y[j] | nu, theta[i], scale);
      } else if (variant == 3) {
        // C: same session effect for attempts in that session.
        for (j in first_i[i]:last_i[i])
          target += normal_lpdf(
            y[j] | theta[i] + kappa * session_raw[session_id[j]],
            sigma_base[i]
          );
      } else {
        // Baseline: original DMM2 likelihood.
        for (j in first_i[i]:last_i[i])
          target += normal_lpdf(y[j] | theta[i], sigma_base[i]);
      }
    }
  }
}
generated quantities {
  vector<lower=0, upper=1>[I] p_fast_class;
  vector<lower=0, upper=1>[I] p_fast_interval;
  vector<lower=0>[I] sigma_effective;
  int<lower=0> n_always_slow_rep = 0;
  int<lower=0> n_mixed_rep = 0;
  int<lower=0> n_always_fast_rep = 0;
  int<lower=0> n_fast_total_rep = 0;
  int<lower=0> n_over_1000_rep = 0;

  for (i in 1:I) {
    real lp_f = normal_lpdf(theta[i] | mu_fast, tau);
    real lp_s = normal_lpdf(theta[i] | mu_slow, tau);
    real sig = sigma_base[i];
    int n_rep_fast = 0;
    int n_obs_i = last_i[i] - first_i[i] + 1;

    if (variant == 4) {
      real sig_f = sigma_base[i] * exp(0.5 * sd_shift);
      real sig_s = sigma_base[i] * exp(-0.5 * sd_shift);
      for (j in first_i[i]:last_i[i]) {
        lp_f += normal_lpdf(y[j] | theta[i], sig_f);
        lp_s += normal_lpdf(y[j] | theta[i], sig_s);
      }
    }
    p_fast_class[i] = inv_logit(logit(pi_fast) + lp_f - lp_s);
    if (variant == 4) {
      if (bernoulli_rng(p_fast_class[i]) == 1)
        sig *= exp(0.5 * sd_shift);
      else
        sig *= exp(-0.5 * sd_shift);
    }
    sigma_effective[i] = sig;

    if (variant == 3) {
      // With session dependence, the probabilities differ by session.
      real sum_p = 0;
      for (j in first_i[i]:last_i[i]) {
        real mu_j = theta[i] + kappa * session_raw[session_id[j]];
        real p_j = Phi((threshold_log - mu_j) / sig);
        real p_upper_j = 1 - Phi((upper_log - mu_j) / sig);
        n_rep_fast += bernoulli_rng(fmin(1, fmax(0, p_j)));
        n_over_1000_rep += bernoulli_rng(fmin(1, fmax(0, p_upper_j)));
        sum_p += p_j;
      }
      p_fast_interval[i] = sum_p / n_obs_i;
    } else {
      real p;
      real p_upper;
      if (variant == 1) {
        real d = skew_alpha / sqrt(1 + square(skew_alpha));
        real scale = sig / sqrt(1 - (2 / pi()) * square(d));
        real loc = theta[i] - scale * d * sqrt(2 / pi());
        p = skew_normal_cdf(threshold_log | loc, scale, skew_alpha);
        p_upper = 1 - skew_normal_cdf(upper_log | loc, scale, skew_alpha);
      } else if (variant == 2) {
        real nu = 2 + nu_extra;
        real scale = sig * sqrt((nu - 2) / nu);
        p = student_t_cdf(threshold_log | nu, theta[i], scale);
        p_upper = 1 - student_t_cdf(upper_log | nu, theta[i], scale);
      } else {
        p = Phi((threshold_log - theta[i]) / sig);
        p_upper = 1 - Phi((upper_log - theta[i]) / sig);
      }
      p_fast_interval[i] = fmin(1, fmax(0, p));
      n_rep_fast = binomial_rng(n_obs_i, p_fast_interval[i]);
      n_over_1000_rep += binomial_rng(n_obs_i, fmin(1, fmax(0, p_upper)));
    }

    n_fast_total_rep += n_rep_fast;
    if (n_rep_fast == 0)
      n_always_slow_rep += 1;
    else if (n_rep_fast == n_obs_i)
      n_always_fast_rep += 1;
    else
      n_mixed_rep += 1;
  }
}
)-"

# A new model name avoids accidentally reusing an older compiled model.
stan_file <- file.path(out_dir, "dmm_ablation_clean_v1.stan")
writeLines(stan_code, stan_file)

# Fail here if the Stan source is invalid; never proceed to sampling.
rstan::stanc(file = stan_file, model_name = "dmm_ablation_clean_v1")
ablation_model <- rstan::stan_model(
  file = stan_file,
  model_name = "dmm_ablation_clean_v1"
)
stopifnot(
  grepl("int<lower=1> N;", rstan::get_stancode(ablation_model), fixed = TRUE),
  !grepl("N_person", rstan::get_stancode(ablation_model), fixed = TRUE)
)
cat("Stan syntax check and compilation completed.\n")

common_data <- list(
  N = N, I = I, y = obs$log_pp_4,
  first_i = as.integer(first_i),
  last_i = as.integer(last_i),
  threshold_log = log(110), upper_log = log(1000)
)
variants <- c(Baseline = 0L, A_skew = 1L, B_student_t = 2L,
              C_session = 3L, D_group_SD = 4L)

fits <- list()
for (nm in names(variants)) {
  path <- file.path(out_dir, paste0("fit_clean_v1_", nm, ".rds"))
  if (file.exists(path)) {
    cached <- readRDS(path)
    stopifnot(inherits(cached, "stanfit"), cached@mode == 0L)
    fits[[nm]] <- cached
    cat("Loaded validated cached fit:", nm, "\n")
    next
  }
  variant <- unname(variants[[nm]])
  dat <- c(common_data, list(
    S = if (variant == 3L) S else 1L,
    session_id = if (variant == 3L) session_id else rep(1L, N),
    variant = as.integer(variant)
  ))
  cat("\nFitting:", nm, "\n")
  fit <- rstan::sampling(
    ablation_model, data = dat,
    chains = 4, iter = 3000, warmup = 1500, cores = 4,
    seed = 20261204,
    control = list(adapt_delta = 0.98, max_treedepth = 12),
    refresh = 250,
    pars = c("m", "delta", "tau", "pi_fast", "gamma0", "omega",
             "mu_fast", "mu_slow", "skew_alpha", "nu_extra", "kappa",
             "sd_shift", "theta", "sigma_effective", "p_fast_class",
             "p_fast_interval", "n_always_slow_rep", "n_mixed_rep",
             "n_always_fast_rep", "n_fast_total_rep", "n_over_1000_rep")
  )
  # Do not cache a failed run.
  if (!inherits(fit, "stanfit") || fit@mode != 0L) {
    stop(paste("Stan sampling failed for", nm))
  }
  saveRDS(fit, path)
  fits[[nm]] <- fit
}

# Comparison should not run unless all five fits exist.
stopifnot(
  length(fits) == length(variants),
  identical(names(fits), names(variants)),
  all(vapply(fits, function(x) inherits(x, "stanfit") && x@mode == 0L, logical(1)))
)
cat("All five successful fits available.\n")

# ------------------------- comparison table ----------------------
comparison <- do.call(rbind, lapply(names(fits), function(nm) {
  fit <- fits[[nm]]
  z <- rstan::extract(fit, pars = c("n_always_slow_rep",
                                   "n_fast_total_rep", "n_over_1000_rep"))
  chain <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  n_div <- sum(vapply(chain, function(x) sum(x[, "divergent__"]), numeric(1)))
  n_td <- sum(vapply(chain, function(x) sum(x[, "treedepth__"] >= 12), numeric(1)))
  extra <- switch(nm, Baseline = character(), A_skew = "skew_alpha",
                  B_student_t = "nu_extra", C_session = "kappa",
                  D_group_SD = "sd_shift")
  hmc <- summary(fit, pars = c("m", "delta", "tau", "pi_fast",
                               "gamma0", "omega", extra))$summary
  pp <- rstan::extract(fit, pars = "p_fast_interval")$p_fast_interval
  mae_fast_per_person <- mean(abs(n_i * colMeans(pp) - observed_fast_i))
  data.frame(
    model = nm,
    always_slow_median = median(z$n_always_slow_rep),
    always_slow_lo = unname(quantile(z$n_always_slow_rep, .025)),
    always_slow_hi = unname(quantile(z$n_always_slow_rep, .975)),
    total_fast_median = median(z$n_fast_total_rep),
    over_1000_median = median(z$n_over_1000_rep),
    mean_abs_fast_count_error = mae_fast_per_person,
    max_Rhat = max(hmc[, "Rhat"], na.rm = TRUE),
    divergences = n_div,
    treedepth_hits = n_td
  )
}))

cat("\nObserved always-slow:", observed_always_slow,
    "| observed total fast:", observed_total_fast,
    "| observed intervals >1000 ms:", observed_over_1000, "\n")
print(comparison, row.names = FALSE, digits = 3)
write.csv(comparison, file.path(out_dir, "comparison_clean_v1.csv"), row.names = FALSE)

plot_df <- do.call(rbind, lapply(names(fits), function(nm) {
  data.frame(model = nm,
             count = rstan::extract(fits[[nm]], pars = "n_always_slow_rep")$n_always_slow_rep)
}))
plot_df$model <- factor(plot_df$model, levels = names(variants))
ppc_plot <- ggplot(plot_df, aes(x = count)) +
    geom_histogram(binwidth = 1, boundary = -0.5,
                   fill = "steelblue", colour = "white") +
    geom_vline(xintercept = observed_always_slow,
               colour = "red", linewidth = 0.9) +
    facet_wrap(~ model, ncol = 2) +
    labs(title = "DMM ablation: always-slow posterior predictive counts",
         subtitle = paste("Red line = observed", observed_always_slow),
         x = "Always-slow participants", y = "Draws") +
    theme_minimal()

print(ppc_plot)
ggsave(
  filename = file.path(out_dir, "ablation_ppc_clean_v1.png"),
  plot = ppc_plot, width = 11, height = 8, dpi = 160
)
cat("Saved comparison CSV and PPC plot in:", out_dir, "\n")
