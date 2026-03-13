# =============================================================================
# run_simulation.R
# =============================================================================

library(ggplot2)

source("viral_dynamics_functions.R")

# --- Step 1: Generate individual parameter sets ------------------------------
parm_df <- simulate_parms(n = 50, seed = 42)
print(parm_df, n = 5)

# --- Step 2: Full ODE trajectories (for spaghetti plot) ---------------------
all_trajectories <- parm_df |>
  rowwise() |>
  mutate(sol = list(solve_viral_ode(cur_data(), times = seq(0, 120, 0.5)))) |>
  ungroup() |>
  select(id, sol) |>
  unnest(sol)

p1 <- ggplot(all_trajectories, aes(x = time, y = pmax(V * 1000, 1e-6), group = id)) +
  geom_line(alpha = 0.3, linewidth = 0.4, colour = "firebrick") +
  scale_y_log10(labels = scales::label_number()) +
  labs(title = "True viral load trajectories (n = 50)",
       x = "Days post-infection", y = "V (copies/mL)") +
  theme_minimal(base_size = 13)
print(p1)

# --- Step 3: Observed VL with noise and LLOQ --------------------------------
sampling_times <- c(0, 3, 7, 10, 14, 21, 28, 42, 56, 84, 112)

obs_df <- simulate_viral_load(
  parm_df,
  sampling_times = sampling_times,
  sigma_obs      = 0.3,
  lloq           = 20
)

print(obs_df, n = 15)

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
       x = "Days post-infection", y = "V_obs (copies/mL)",
       shape = "Status") +
  theme_minimal(base_size = 13)
print(p2)

# --- Summary stats -----------------------------------------------------------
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

readr::write_csv(parm_df, file = "true_indiv.csv")
readr::write_csv(mutate(obs_df, censored = as.numeric(censored)), file = "test.csv")
