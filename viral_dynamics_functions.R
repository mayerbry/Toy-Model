# =============================================================================
# viral_dynamics_functions.R
# 
# Modular viral dynamics simulator:
#   1. viral_ode()           — ODE system
#   2. simulate_parms(n)     — individual parameter sets with random effects
#   3. solve_viral_ode()     — solve ODE for a single parameter set
#   4. simulate_viral_load() — observed VL with assay noise + LLOQ
#
# Target cell limited model + effector immune compartment
#   dT/dt = lambda - dT*T - beta*V*T
#   dI/dt = beta*V*T - delta*I - kappa*E*I
#   dV/dt = p*I - c*V
#   dE/dt = aE + theta*E*I/(I+eta) - dE*E
#
# Observation model: V_obs = V * 1000 (scaling to copies/mL)
# =============================================================================

library(deSolve)
library(dplyr)
library(tidyr)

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
# simulate_parms(n)
#   Generates n individual parameter sets using log-normal random effects.
#   Returns a tibble with one row per individual.
# =============================================================================

true_parms = function(){
  # Population parameters
  pop <- list(
    lambda   = 38,
    dT       = 0.01,
    beta     = 10^-3.27,
    delta    = 0.3,
    p        = 40,
    c        = 23,
    aE       = 10^-4.4,
    theta    = 0.005,
    eta      = 100,
    dE_rate  = 0.2,
    kappa    = 1
  )
  
  # Random effect SDs on log scale (omega)
  # 0 = fixed, no inter-individual variability
  # Calibrated to match tight upslope, ~1 log peak spread,
  # ~1.5 log setpoint spread seen in acute HIV data
  omega <- list(
    lambda   = 0.15,
    dT       = 0,
    beta     = 0.2,
    delta    = 0.25,
    p        = 0.15,
    c        = 0,
    aE       = 0.2,
    theta    = 0.4,
    eta      = 0,
    dE_rate  = 0.25,
    kappa    = 0
  )
  list(pop = pop, omega = omega)
}

simulate_parms <- function(n, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # Population parameters
  pop <- list(
    lambda   = 38,
    dT       = 0.01,
    beta     = 10^-3.27,
    delta    = 0.3,
    p        = 40,
    c        = 23,
    aE       = 10^-4.4,
    theta    = 0.005,
    eta      = 100,
    dE_rate  = 0.2,
    kappa    = 1
  )
  
  # Random effect SDs on log scale (omega)
  # 0 = fixed, no inter-individual variability
  # Calibrated to match tight upslope, ~1 log peak spread,
  # ~1.5 log setpoint spread seen in acute HIV data
  omega <- list(
    lambda   = 0.15,
    dT       = 0,
    beta     = 0.2,
    delta    = 0.25,
    p        = 0.15,
    c        = 0,
    aE       = 0.2,
    theta    = 0.4,
    eta      = 0,
    dE_rate  = 0.25,
    kappa    = 0
  )
  
  parm_names <- names(pop)
  parm_df <- tibble(id = seq_len(n))
  
  for (nm in parm_names) {
    mu  <- pop[[nm]]
    om  <- omega[[nm]]
    if (om > 0) {
      parm_df[[nm]] <- mu * exp(rnorm(n, mean = 0, sd = om))
    } else {
      parm_df[[nm]] <- rep(mu, n)
    }
  }
  
  parm_df
}

# =============================================================================
# solve_viral_ode(parms, times)
#   Takes a named vector or single-row data.frame of parameters.
#   Returns a data.frame: time, T, I, V, E
# =============================================================================
solve_viral_ode <- function(parms, times = seq(0, 120, by = 0.1)) {
  
  if (is.data.frame(parms)) {
    parms <- as.list(parms)
    parms[["id"]] <- NULL
    parms <- unlist(parms)
  }
  
  T0 <- unname(parms["lambda"] / parms["dT"])
  V0 <- 1e-3
  I0 <- unname(parms["c"] * V0 / parms["p"])
  state0 <- c(T = T0, I = I0, V = V0, E = 1)
  
  sol <- tryCatch(
    as.data.frame(
      ode(y = state0, times = times, func = viral_ode,
          parms = parms, method = "lsoda")
    ),
    error = function(e) {
      warning("ODE solver failed for parameter set: ", e$message)
      data.frame(time = times, T = NA_real_, I = NA_real_,
                 V = NA_real_, E = NA_real_)
    }
  )
  
  sol
}

# =============================================================================
# simulate_viral_load(parm_df, sampling_times, ...)
#   Solves ODE per individual, samples at specified times, scales V * 1000,
#   adds log-normal assay noise, applies LLOQ censoring.
#   Returns: id, time, V_true, V_obs, log10_V_obs, censored
# =============================================================================
simulate_viral_load <- function(
    parm_df,
    sampling_times = c(0, 3, 7, 10, 14, 21, 28, 42, 56, 84, 112),
    sigma_obs      = 0.3,
    lloq           = 20,
    V_scale        = 1000,
    ode_dt         = 0.1
) {
  
  t_max  <- max(sampling_times)
  t_fine <- sort(unique(c(seq(0, t_max, by = ode_dt), sampling_times)))
  
  results <- vector("list", nrow(parm_df))
  
  for (i in seq_len(nrow(parm_df))) {
    
    parms_i <- parm_df[i, ]
    id_i    <- parms_i$id
    
    sol <- solve_viral_ode(parms_i, times = t_fine)
    
    idx     <- match(sampling_times, sol$time)
    sampled <- sol[idx, ]
    
    # True viral load: scale V to copies/mL
    V_true <- pmax(sampled$V * V_scale, 0)
    
    # Log-normal observation noise on log10 scale
    log10_V_true <- ifelse(V_true > 0, log10(V_true), log10(lloq / 2))
    log10_V_obs  <- log10_V_true + rnorm(length(V_true), 0, sigma_obs)
    V_obs        <- 10^log10_V_obs
    
    # LLOQ censoring
    censored <- V_obs < lloq
    V_obs[censored] <- lloq / 2
    
    results[[i]] <- tibble(
      id          = id_i,
      time        = sampling_times,
      V_true      = V_true,
      V_obs       = V_obs,
      log10_V_obs = log10(V_obs),
      censored    = censored
    )
  }
  
  bind_rows(results)
}