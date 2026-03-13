# =============================================================================
# Modular viral dynamics simulator
#   1. simulate_parms(n)        -> individual parameter sets
#   2. solve_viral_ode(parms, times) -> full ODE trajectories
#   3. simulate_viral_load(parm_df, sampling_times) -> observed VL with noise
# =============================================================================

library(deSolve)
library(dplyr)
library(tidyr)
library(ggplot2)

# =============================================================================
# ODE system
# =============================================================================
viral_ode <- function(t, state, parms) {
  with(as.list(c(state, parms)), {
    dT <- lambda - dT * T - beta * V * T
    dI <- beta * V * T - delta * I - kappa * E * I
    dV <- p * I - c * V
    dE <- aE + theta * E * I / (I + eta) - dE_rate * E
    list(c(dT, dI, dV, dE))
  })
}

# =============================================================================
# 1. simulate_parms(n)
#    Generates n individual parameter sets using log-normal random effects.
#    Returns a tibble with one row per individual, columns = parameter names.
# =============================================================================
simulate_parms <- function(n, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # Population parameters (log scale where relevant)
  pop <- list(
    lambda   = 38,
    dT       = 0.01,
    beta     = 10^-3.27,
    delta    = 0.3,
    p        = 40,
    c        = 23,        # fixed
    aE       = 10^-4.4,
    theta    = 0.27,
    eta      = 50,        # fixed
    dE_rate  = 0.1,
    kappa    = 1          # fixed
  )
  
  # Random effect SDs on log scale (omega)
  # 0 = fixed, no inter-individual variability
  # Calibrated to match tight upslope, ~1 log peak spread,
  # ~1.5 log setpoint spread seen in acute HIV data
  omega <- list(
    lambda   = 0.15,      # small — tight upslope
    dT       = 0,         # fixed (confounded with lambda for T0)
    beta     = 0.2,       # small — growth rate is very consistent
    delta    = 0.25,      # moderate — contributes to setpoint spread
    p        = 0.15,      # small — tight peak
    c        = 0,         # fixed
    aE       = 0.2,       # small
    theta    = 0.4,       # largest — drives post-peak & setpoint variability
    eta      = 0,         # fixed — poorly identifiable
    dE_rate  = 0.25,      # moderate — setpoint variability
    kappa    = 0          # fixed
  )
  
  # Generate individual parameters: log-normal draws
  parm_names <- names(pop)
  
  parm_df <- tibble(id = seq_len(n))
  
  for (nm in parm_names) {
    mu  <- pop[[nm]]
    om  <- omega[[nm]]
    if (om > 0) {
      # log-normal: theta_i = theta_pop * exp(eta_i), eta_i ~ N(0, omega^2)
      parm_df[[nm]] <- mu * exp(rnorm(n, mean = 0, sd = om))
    } else {
      parm_df[[nm]] <- rep(mu, n)
    }
  }
  
  parm_df
}

# =============================================================================
# 2. solve_viral_ode(parms, times)
#    Takes a named vector (or single-row df) of parameters and a time vector.
#    Returns a data.frame with columns: time, T, I, V, E
# =============================================================================
solve_viral_ode <- function(parms, times = seq(0, 120, by = 0.1)) {
  
  # If passed a 1-row tibble/df, convert to named vector
  if (is.data.frame(parms)) {
    parms <- as.list(parms)
    parms[["id"]] <- NULL
    parms <- unlist(parms)
  }
  
  # Initial conditions: T at steady state, small inoculum
  T0 <- unname(parms["lambda"] / parms["dT"])
  state0 <- c(T = T0, I = 0, V = 1e-3, E = 1)
  
  sol <- tryCatch(
    as.data.frame(
      ode(y = state0, times = times, func = viral_ode,
          parms = parms, method = "lsoda")
    ),
    error = function(e) {
      warning("ODE solver failed: ", e$message)
      data.frame(time = times, T = NA_real_, I = NA_real_,
                 V = NA_real_, E = NA_real_)
    }
  )
  
  sol
}

# =============================================================================
# 3. simulate_viral_load(parm_df, sampling_times, ...)
#    Takes a parameter data.frame (from simulate_parms) and discrete sampling
#    times. Solves ODE for each individual, samples at specified times, adds
#    log-normal assay noise, and applies LLOQ censoring.
#    Returns a long data.frame: id, time, V_true, V_obs, censored
# =============================================================================
simulate_viral_load <- function(
    parm_df,
    sampling_times = c(0, 3, 7, 10, 14, 21, 28, 42, 56, 84, 112),
    sigma_obs      = 0.3,    # SD on log10 scale (~0.3 log10 = typical RT-PCR)
    lloq           = 20,     # copies/mL, typical clinical LLOQ
    ode_dt         = 0.1     # internal ODE step size
) {
  
  # Fine time grid that includes the sampling points
  t_max   <- max(sampling_times)
  t_fine  <- sort(unique(c(seq(0, t_max, by = ode_dt), sampling_times)))
  
  results <- vector("list", nrow(parm_df))
  
  for (i in seq_len(nrow(parm_df))) {
    
    parms_i <- parm_df[i, ]
    id_i    <- parms_i$id
    
    sol <- solve_viral_ode(parms_i, times = t_fine)
    
    # Subsample at requested times
    idx <- match(sampling_times, sol$time)
    sampled <- sol[idx, ]
    
    # True viral load (ensure non-negative)
    V_true <- pmax(sampled$V, 0)
    
    # Add log-normal observation noise on log10 scale
    # log10(V_obs) = log10(V_true) + eps, eps ~ N(0, sigma_obs^2)
    log10_V_true <- ifelse(V_true > 0, log10(V_true), log10(lloq / 2))
    log10_V_obs  <- log10_V_true + rnorm(length(V_true), 0, sigma_obs)
    V_obs        <- 10^log10_V_obs
    
    # LLOQ censoring
    censored <- V_obs < lloq
    V_obs[censored] <- lloq / 2  # standard substitution for BLQ
    
    results[[i]] <- tibble(
      id       = id_i,
      time     = sampling_times,
      V_true   = V_true,
      V_obs    = V_obs,
      log10_V_obs = log10(V_obs),
      censored = censored
    )
  }
  
  bind_rows(results)
}


# =============================================================================
# Example usage
# =============================================================================

# --- Step 1: Generate 50 individual parameter sets ---------------------------
parm_df <- simulate_parms(n = 50, seed = 42)
print(parm_df, n = 5)

# --- Step 2: Solve full ODE for all individuals (optional, for spaghetti) ----
all_trajectories <- parm_df |>
  rowwise() |>
  mutate(sol = list(solve_viral_ode(cur_data(), times = seq(0, 120, 0.5)))) |>
  ungroup() |>
  select(id, sol) |>
  unnest(sol)

# Spaghetti plot of true viral load
p1 <- ggplot(all_trajectories, aes(x = time, y = pmax(V, 1e-6), group = id)) +
  geom_line(alpha = 0.3, linewidth = 0.4, colour = "firebrick") +
  scale_y_log10(labels = scales::label_number()) +
  labs(title = "True viral load trajectories (n = 50)",
       x = "Days post-infection", y = "V (copies/uL)") +
  theme_minimal(base_size = 13)
print(p1)

# --- Step 3: Simulate observed VL with noise and LLOQ -----------------------
sampling_times <- c(0, 3, 7, 10, 14, 21, 28, 42, 56, 84, 112)

obs_df <- simulate_viral_load(
  parm_df,
  sampling_times = sampling_times,
  sigma_obs      = 0.3,   # ~0.3 log10 cp/mL SD, typical for RT-qPCR
  lloq           = 20     # 20 copies/mL
)

print(obs_df, n = 15)

# Observed VL spaghetti with LLOQ
p2 <- ggplot(obs_df, aes(x = time, y = V_obs, group = id)) +
  geom_line(alpha = 0.25, colour = "steelblue") +
  geom_point(aes(shape = censored), size = 1.2, alpha = 0.5, colour = "steelblue") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 1),
                     labels = c("Detected", "BLQ")) +
  geom_hline(yintercept = 20, linetype = "dashed", colour = "grey40") +
  annotate("text", x = 115, y = 25, label = "LLOQ", colour = "grey40",
           size = 3, hjust = 1) +
  scale_y_log10(labels = scales::label_number()) +
  labs(title = "Observed viral load (with assay noise + LLOQ censoring)",
       x = "Days post-infection", y = "V_obs (copies/uL)",
       shape = "Status") +
  theme_minimal(base_size = 13)
print(p2)

# --- Summary -----------------------------------------------------------------
obs_df |>
  group_by(time) |>
  summarise(
    median_log10 = median(log10_V_obs),
    lo90 = quantile(log10_V_obs, 0.05),
    hi90 = quantile(log10_V_obs, 0.95),
    pct_blq = mean(censored) * 100,
    .groups = "drop"
  ) |>
  print(n = Inf)