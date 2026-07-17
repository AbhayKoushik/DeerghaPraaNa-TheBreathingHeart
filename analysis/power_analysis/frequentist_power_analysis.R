## for one sample paired ttest ####
library(pwr)

smd_shao <- c(
  HR         = 0.10,
  RMSSD      = 0.37,
  SBP        = 0.45,
  SDNN       = 0.77,
  lfhf       = 0.32,
  dbp        = 0.44
)

smd_shao_half <- c(
  RMSSD      = 0.19,
  SDNN       = 0.39,
  lfhf       = 0.16
)

n<-60

power_for_n <- function(n, d_vec = smd_shao, alpha = 0.05,
                        alternative = c("two.sided", "greater", "less")) {
  alternative <- match.arg(alternative)
  sapply(d_vec, function(d)
    pwr.t.test(
      n         = n,
      d         = d,
      sig.level = alpha,
      type      = "paired",
      alternative = alternative
    )$power
  )
}

power_for_n(60)

n_for_power <- function(target_power = 0.80, d_vec = smd_shao,
                        alpha = 0.05,
                        alternative = c("two.sided", "greater", "less")) {
  alternative <- match.arg(alternative)
  sapply(d_vec, function(d)
    pwr.t.test(
      d         = d,
      power     = target_power,
      sig.level = alpha,
      type      = "paired",
      alternative = alternative
    )$n
  )
}

n_for_power(0.80)
n_for_power(0.95)

## for arbitrary pre- post- correlation ####

# Convert paired t-test effect size under chosen correlation r
convert_smd <- function(smd, r){
  smd / sqrt(2 * (1 - r))
}

# Power function that takes correlation r as argument
power_for_n_r <- function(n, d_vec = smd_shao, r = 0.5,
                          alpha = 0.05,
                          alternative = c("two.sided", "greater", "less")) {
  
  alternative <- match.arg(alternative)
  
  # transform SMDs based on chosen r
  d_transformed <- convert_smd(d_vec, r)
  
  sapply(d_transformed, function(d)
    pwr.t.test(
      n         = n,
      d         = d,
      sig.level = alpha,
      type      = "paired",
      alternative = alternative
    )$power
  )
}

power_for_n_r(n = 60, r = 0.5)   # reproduces original results
power_for_n_r(n = 60, r = 0.7)   # higher pre–post correlation → more power

## power for lower effects ####

power_for_n_r(n = 60, r = 0.5, d_vec = smd_shao_half)   
power_for_n_r(n = 60, r = 0.7, d_vec = smd_shao_half)  
