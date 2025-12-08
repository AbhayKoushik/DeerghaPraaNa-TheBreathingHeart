# setup ####

library(brms)
library(dplyr)
library(posterior)
set.seed(123)

# functions ####

simulate_dataset <- function(
    n_subj      = 60,
    r_prepost   = 0.70,
    true_beta_c = 0
) {
  # choose noise variance to get desired pre–post correlation
  # corr(pre, post) ≈ Var(latent) / (Var(latent) + Var(noise))
  # set Var(latent) = 1
  noise_var <- (1 - r_prepost) / r_prepost
  noise_sd  <- sqrt(noise_var)
  
  subj_id <- rep(1:n_subj, each = 2)
  
  # within-subject Condition: 0 (CB) and 1 (DB), random order
  cond_pair <- t(replicate(n_subj, sample(c(0, 1), size = 2, replace = FALSE)))
  Condition <- as.vector(cond_pair)
  
  # latent subject trait
  latent     <- rnorm(n_subj, 0, 1)
  latent_rep <- rep(latent, each = 2)
  
  # simulate pre and post (unstandardized)
  HRV_pre  <- latent_rep + rnorm(n_subj * 2, 0, noise_sd)
  HRV_post <- latent_rep + rnorm(n_subj * 2, 0, noise_sd) + true_beta_c * Condition
  
  # standardize
  HRV_pre_z  <- as.numeric(scale(HRV_pre))
  HRV_post_z <- as.numeric(scale(HRV_post))
  
  data.frame(
    Subject    = factor(subj_id),
    Condition  = Condition,
    HRV_pre_z  = HRV_pre_z,
    HRV_post_z = HRV_post_z
  )
}

compute_bf_equiv_brms <- function(
    dat,
    rope      = 0.2,
    prior_sd  = 0.5,
    chains    = 2,
    iter      = 2000,
    warmup    = 1000
) {
  # Build prior as *string* and pass via prior_string()
  prior_str <- paste0("normal(0, ", prior_sd, ")")
  
  priors <- c(
    prior_string(prior_str, class = "b")
    # can add other priors here if needed, e.g. for sd, sigma, etc.
  )
  
  fit <- brm(
    HRV_post_z ~ HRV_pre_z + Condition + (1 | Subject),
    data    = dat,
    family  = student(),
    prior   = priors,
    chains  = chains,
    iter    = iter,
    warmup  = warmup,
    backend = "cmdstanr",
    refresh = 0
  )
  
  draws <- as_draws_df(fit)
  beta_draws <- draws$b_Condition
  
  # Posterior ROPE probability
  post_ROPE <- mean(abs(beta_draws) < rope)
  post_odds <- post_ROPE / (1 - post_ROPE)
  
  # Prior ROPE probability under Normal(0, prior_sd)
  prior_ROPE <- pnorm(rope, 0, prior_sd) - pnorm(-rope, 0, prior_sd)
  prior_odds <- prior_ROPE / (1 - prior_ROPE)
  
  BF_equiv <- post_odds / prior_odds
  
  list(
    BF_equiv   = BF_equiv,
    post_ROPE  = post_ROPE,
    beta_mean  = mean(beta_draws),
    beta_sd    = sd(beta_draws)
  )
}

design_analysis_brms_absence <- function(
    n_sims    = 100,
    n_subj    = 60,
    r_prepost = 0.70,
    true_beta_c = 0,
    rope      = 0.2,
    prior_sd  = 0.5,
    bf_thresh = 3
) {
  BF_vals   <- numeric(n_sims)
  rope_vals <- numeric(n_sims)
  
  for (i in seq_len(n_sims)) {
    cat("Sim", i, "of", n_sims, "\n")
    
    dat <- simulate_dataset(
      n_subj      = n_subj,
      r_prepost   = r_prepost,
      true_beta_c = true_beta_c
    )
    
    res <- compute_bf_equiv_brms(
      dat      = dat,
      rope     = rope,
      prior_sd = prior_sd,
      chains   = 2,
      iter     = 2000,
      warmup   = 1000
    )
    
    BF_vals[i]   <- res$BF_equiv
    rope_vals[i] <- res$post_ROPE
  }
  
  list(
    power_BF_equiv = mean(BF_vals > bf_thresh),
    BF_quantiles   = quantile(BF_vals, c(0.1, 0.5, 0.9, 0.95)),
    ROPE_quantiles = quantile(rope_vals, c(0.1, 0.5, 0.9, 0.95)),
    all_BF         = BF_vals,
    all_ROPE       = rope_vals
  )
}

compute_presence_bf_brms <- function(
    dat,
    prior_sd  = 0.5,
    chains    = 2,
    iter      = 2000,
    warmup    = 1000
) {
  prior_str <- paste0("normal(0, ", prior_sd, ")")
  
  priors <- c(
    prior_string(prior_str, class = "b")
  )
  
  fit <- brm(
    HRV_post_z ~ HRV_pre_z + Condition + (1 | Subject),
    data    = dat,
    family  = student(),
    prior   = priors,
    chains  = chains,
    iter    = iter,
    warmup  = warmup,
    backend = "cmdstanr",
    refresh = 0
  )
  
  draws <- as_draws_df(fit)
  beta_draws <- draws$b_Condition
  
  # Posterior P(beta > 0)
  post_prob_pos <- mean(beta_draws > 0)
  post_odds_pos <- post_prob_pos / (1 - post_prob_pos)
  
  # Prior odds for beta > 0 under Normal(0, prior_sd) are 0.5 / 0.5 = 1
  BF_pos <- post_odds_pos  # because prior_odds = 1
  
  list(
    BF_pos        = BF_pos,
    post_prob_pos = post_prob_pos,
    beta_mean     = mean(beta_draws),
    beta_sd       = sd(beta_draws)
  )
}

design_analysis_brms_presence <- function(
    n_sims      = 100,
    n_subj      = 60,
    r_prepost   = 0.70,
    true_beta_c = 0.19,  
    prior_sd    = 0.5,
    bf_thresh   = 3,
    prob_thresh = 0.95
) {
  BF_vals   <- numeric(n_sims)
  prob_vals <- numeric(n_sims)
  
  for (i in seq_len(n_sims)) {
    cat("Sim", i, "of", n_sims, "\n")
    
    dat <- simulate_dataset(
      n_subj      = n_subj,
      r_prepost   = r_prepost,
      true_beta_c = true_beta_c
    )
    
    res <- compute_presence_bf_brms(
      dat      = dat,
      prior_sd = prior_sd,
      chains   = 2,
      iter     = 2000,
      warmup   = 1000
    )
    
    BF_vals[i]   <- res$BF_pos
    prob_vals[i] <- res$post_prob_pos
  }
  
  list(
    # “Power” using BF>3
    power_BF_pos   = mean(BF_vals > bf_thresh),
    # “Power” using posterior prob > 0.95
    power_prob_pos = mean(prob_vals > prob_thresh),
    
    BF_quantiles   = quantile(BF_vals,   c(0.1, 0.5, 0.9, 0.95)),
    prob_quantiles = quantile(prob_vals, c(0.1, 0.5, 0.9, 0.95)),
    all_BF         = BF_vals,
    all_prob       = prob_vals
  )
}

# detect absence ####

res_brms_absence <- design_analysis_brms_absence(
  n_sims    = 100,
  n_subj    = 60,
  r_prepost = 0.70,
  true_beta_c = 0,
  rope      = 0.2,
  prior_sd  = 0.5,
  bf_thresh = 3
)

res_brms_absence$power_BF_equiv
res_brms_absence$BF_quantiles
res_brms_absence$ROPE_quantiles

saveRDS(res_brms_absence, file = "res_brms_absence.rds")
res_brms_absence <- load("res_brms_absence.rds")

res_brms_absence_lower_cor <- design_analysis_brms_absence(
  n_sims    = 100,
  n_subj    = 60,
  r_prepost = 0.50,
  true_beta_c = 0,
  rope      = 0.2,
  prior_sd  = 0.5,
  bf_thresh = 3
)

res_brms_absence_lower_cor$power_BF_equiv
res_brms_absence_lower_cor$BF_quantiles
res_brms_absence_lower_cor$ROPE_quantiles

saveRDS(res_brms_absence_lower_cor, file = "res_brms_absence_lower_cor.rds")
res_brms_absence_lower_cor <- load("res_brms_absence_lower_cor.rds")

# detect presence ####

res_presence <- design_analysis_brms_presence(
  n_sims      = 100,
  n_subj      = 60,
  r_prepost   = 0.70,
  true_beta_c = 0.3,
  prior_sd    = 0.5,
  bf_thresh   = 3,
  prob_thresh = 0.95
)

res_presence$power_BF_pos
res_presence$power_prob_pos
res_presence$BF_quantiles
res_presence$prob_quantiles

saveRDS(res_presence, file = "res_presence.rds")
res_presence <- load("res_presence.rds")

res_presence_lower_cor <- design_analysis_brms_presence(
  n_sims      = 100,
  n_subj      = 60,
  r_prepost   = 0.50,
  true_beta_c = 0.3,
  prior_sd    = 0.5,
  bf_thresh   = 3,
  prob_thresh = 0.95
)

res_presence_lower_cor$power_BF_pos
res_presence_lower_cor$power_prob_pos
res_presence_lower_cor$BF_quantiles
res_presence_lower_cor$prob_quantiles

saveRDS(res_presence_lower_cor, file = "res_presence_lower_cor.rds")
res_presence_lower_cor <- load("res_presence_lower_cor.rds")
