# =============================================================================
# Viral dynamics: target cell limited model + effector immune compartment
# =============================================================================
# 
# Target cell model (Perelson et al. 1996, Nowak & May 2000):
#   dT/dt = lambda - dT*T - beta*V*T
#   dI/dt = beta*V*T - delta*I - kappa*E*I
#   dV/dt = p*I - c*V
#
# Effector compartment (De Boer & Perelson 1995; Wodarz 2007):
#   dE/dt = aE + theta * E * I / (I + eta) - dE * E
#
#   - Logistic-like saturation via I/(I+eta): effector expansion is
#     antigen-driven and saturates at high infected cell density
#   - aE: basal source of effector cells
#   - theta: max proliferation rate of effectors
#   - eta: half-saturation constant (infected cells needed for half-max stim)
#   - dE: effector death rate
#   - kappa: killing efficacy of effectors on infected cells
#
# Parameters loosely based on HIV-1 acute infection literature:
#   Perelson AS et al. (1996) Science 271:1582
#   Stafford MA et al. (2000) J Theor Biol 203:285
#   Wodarz D (2007) "Killer Cell Dynamics", Springer
#   De Boer RJ & Perelson AS (1995) J Theor Biol 175:567
# =============================================================================

library(deSolve)
library(ggplot2)
library(tidyr)

# -- ODE system ---------------------------------------------------------------
viral_ode <- function(t, state, parms) {
  with(as.list(c(state, parms)), {
    
    dT <- lambda - dT * T - beta * V * T
    dI <- beta * V * T - delta * I - kappa * E * I
    dV <- p * I - c * V
    dE <- aE + theta * E * I / (I + eta) - dE_rate * E
    
    list(c(dT, dI, dV, dE))
  })
}

# -- Parameters ---------------------------------------------------------------
parms <- c(
  lambda   = 38,      # target cell production (cells/uL/day)
  dT       = 0.01,     # target cell death rate (1/day)
  beta     = 10^-3.27,   # infection rate (uL/virion/day)
  delta    = 0.3,      # infected cell death rate (1/day)
  p        = 40,     # virion production per infected cell (virions/day)
  c        = 23,       # viral clearance rate (1/day)
  
  # Effector compartment
  aE       = 10^-4.4,      # basal effector source (cells/uL/day)
  theta    = 0.27,      # max effector proliferation rate (1/day)
  eta      = 50,       # half-saturation infected cells (cells/uL)
  dE_rate  = 0.1,      # effector death rate (1/day)
  kappa    = 1     # effector killing rate (uL/cell/day)
)

# -- Initial conditions -------------------------------------------------------
# Steady-state uninfected: T0 = lambda/dT
T0 <- unname(parms["lambda"] / parms["dT"])

state0 <- c(
  T = T0,         # target cells at homeostasis
  I = 0,          # infected cells
  V = 1e-3,       # small initial viral inoculum
  E = 1           # baseline effector cells
)

# -- Solve --------------------------------------------------------------------
times <- seq(0, 120, by = 0.1)  # 120 days
sol   <- ode(y = state0, times = times, func = viral_ode, parms = parms,
             method = "lsoda")
sol_df <- as.data.frame(sol)

# -- Plot viral load ----------------------------------------------------------
p1 <- ggplot(sol_df, aes(x = time, y = V)) +
  geom_line(linewidth = 0.8, colour = "firebrick") +
  scale_y_log10(labels = scales::label_number()) +
  labs(title = "Viral Load", x = "Days post-infection", y = "V (copies/uL)") +
  theme_minimal(base_size = 13)

# -- Plot all compartments ----------------------------------------------------
sol_long <- sol_df |>
  pivot_longer(cols = c(T, I, V, E), names_to = "compartment", values_to = "value")

# Nice facet labels
comp_labels <- c(
  T = "Target cells (T)",
  I = "Infected cells (I)",
  V = "Viral load (V)",
  E = "Effector cells (E)"
)

p2 <- ggplot(sol_long, aes(x = time, y = value, colour = compartment)) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ compartment, scales = "free_y", 
             labeller = labeller(compartment = comp_labels)) +
  scale_y_log10(labels = scales::label_number()) +
  labs(title = "Viral Dynamics with Effector Immune Response",
       x = "Days post-infection", y = "Concentration") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none")

print(p1)
print(p2)

# -- Print summary stats ------------------------------------------------------
peak_V   <- max(sol_df$V)
peak_day <- sol_df$time[which.max(sol_df$V)]
setpoint <- tail(sol_df$V, 1)

cat(sprintf("\n--- Summary ---\n"))
cat(sprintf("Peak viral load : %.2e copies/uL at day %.1f\n", peak_V, peak_day))
cat(sprintf("Setpoint (day %g): %.2e copies/uL\n", max(times), setpoint))
cat(sprintf("Peak effectors  : %.1f cells/uL at day %.1f\n",
            max(sol_df$E), sol_df$time[which.max(sol_df$E)]))

