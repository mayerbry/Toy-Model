
# =============================================================================
# Mapping from simulation names to Monolix names
# Monolix estimates log10-transformed params for beta, p, eta, aE
# =============================================================================
parm_map <- tribble(
  ~sim_name,  ~mlx_name,  ~transform,
  "lambda",   "aS",       "identity",
  "dT",       "dS",       "identity",
  "beta",     "lBt0",     "log10",
  "p",        "lp",       "log10",
  "delta",    "dI",       "identity",
  "dE_rate",  "dE",       "identity",
  "kappa",    "k",        "identity",
  "theta",    "w",        "identity",
  "eta",      "lEP_50",   "log10",
  "aE",       "laE",      "log10"
)

# =============================================================================
# merge_parms(true_list, fitted_df)
#   true_list:  output of true_parms()
#   fitted_df:  output of get_pop_parms() (data.frame with parameter, estimate)
#   Returns a data.frame with true and fitted values side by side
# =============================================================================
merge_parms <- function(true_list, fitted_df) {
  
  pop   <- true_list$pop
  omega <- true_list$omega
  
  # Normalize column name: lixoft uses 'estimate' interactively, 'value' in saved tables
  if ("value" %in% names(fitted_df) && !"estimate" %in% names(fitted_df)) {
    fitted_df <- rename(fitted_df, estimate = value)
  }
  
  # Build true values on Monolix scale
  rows <- list()
  
  for (i in seq_len(nrow(parm_map))) {
    nm_sim <- parm_map$sim_name[i]
    nm_mlx <- parm_map$mlx_name[i]
    tf     <- parm_map$transform[i]
    
    # Population parameter
    true_val <- pop[[nm_sim]]
    if (!is.null(true_val)) {
      true_pop <- if (tf == "log10") log10(true_val) else true_val
      rows[[length(rows) + 1]] <- tibble(
        parameter = paste0(nm_mlx, "_pop"),
        true_value = true_pop,
        type = "population"
      )
    }
    
    # Omega
    true_om <- omega[[nm_sim]]
    if (!is.null(true_om)) {
      rows[[length(rows) + 1]] <- tibble(
        parameter = paste0("omega_", nm_mlx),
        true_value = true_om,
        type = "omega"
      )
    }
  }
  
  true_df <- bind_rows(rows)
  
  # Which base parameter names exist in the fitted model?
  fitted_base <- gsub("^omega_|_pop$", "", fitted_df$parameter)
  fitted_mlx_names <- unique(fitted_base)
  
  # Keep only true values whose mlx_name appears in fitted output
  true_df <- true_df |>
    mutate(mlx_base = gsub("^omega_|_pop$", "", parameter)) |>
    filter(mlx_base %in% fitted_mlx_names) |>
    select(-mlx_base)
  
  # Merge with fitted
  merged <- true_df |>
    left_join(fitted_df |> select(parameter, estimate), by = "parameter") |>
    rename(fitted_value = estimate)
  
  # Omegas not in fitted model get 0 (RE turned off but param exists)
  merged <- merged |>
    mutate(fitted_value = case_when(
      type == "omega" & is.na(fitted_value) ~ 0,
      TRUE ~ fitted_value
    ))
  
  merged
}
# =============================================================================
# plot_parm_comparison(merged_df)
# =============================================================================
plot_parm_comparison <- function(merged_df) {
  
  df_plot <- merged_df |> filter(!is.na(fitted_value))
  
  # Separate panels for pop vs omega since scales differ
  p <- ggplot(df_plot, aes(x = true_value, y = fitted_value)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(size = 3, colour = "steelblue") +
    geom_text(aes(label = parameter), size = 2.5, nudge_y = 0.02, 
              vjust = -0.8, check_overlap = TRUE) +
    facet_wrap(~ type, scales = "free") +
    labs(title = "True vs Fitted Parameters",
         x = "True value", y = "Fitted value") +
    theme_minimal(base_size = 13)
  
  p
}
