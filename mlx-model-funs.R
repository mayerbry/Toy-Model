# Bryan Mayer
# April 2022

#--------------------- mlx wrappers -----------

mlx_model_here = function(fpath = ""){
  file.path("mlx-models", fpath)
}


flip_all_re = function(on = T){
  setIndividualParameterVariability(
    map_lgl(getIndividualParameterModel()$variability$id, ~(. = on))
  )
}

set_project_settings <- function(initial_estimates = FALSE, model_seed = 815) {

  setProjectSettings(seed = model_seed)
  setGeneralSettings(autochains = TRUE)

  # NOTE: lixoftConnectors uses lowercase 'simulatedannealing'
  setPopulationParameterEstimationSettings(simulatedannealing = initial_estimates)

  scenario <- getScenario()

  scenario$tasks[["populationParameterEstimation"]] <- TRUE
  scenario$tasks[["standardErrorEstimation"]]       <- !initial_estimates
  scenario$tasks[["logLikelihoodEstimation"]]       <- !initial_estimates
  scenario$plotList <- c(scenario$plotList, "predictiondistribution", "vpc")

  setScenario(scenario)

  if(initial_estimates) message("SA on — SE/LL off")
  getContinuousObservationModel()[c("distribution", "errorModel", "formula")]

}

save_project <- function(project_name) {
  project_path <- (project_name)
  saveProject(glue("{project_path}.mlxtran"))
  computeChartsData()
}


# ----------- setup for single outcome models -------------

new_project <- function(structural_model_path, data_file_path, variable_types) {

  newProject(
    data = list(
      dataFile = data_file_path,
      headerTypes = variable_types$type,
      observationTypes = "continuous"
    ),
    modelFile = structural_model_path
  )

  setPopulationParameterEstimationSettings(nbexploratoryiterations = 1000)
}

project_recipe <- function(model_text_file, data_file, variable_types,
                           error_model = "constant", obs_dist = "normal",
                           ...) {

  structural_model_path <- model_text_file
  data_file_path        <-  data_file

  new_project(structural_model_path, data_file_path, variable_types)

  set_project_settings(...)

  obs_var <- variable_types$var_name[variable_types$type == "observation"]
  if(length(obs_var) == 1) {
    do.call(setErrorModel,              setNames(list(error_model), obs_var))
    do.call(setObservationDistribution, setNames(list(obs_dist),   obs_var))
  } else {
    warning("project_recipe: could not identify a single observation column; error model and distribution not set.")
  }
}

# Two-phase run: SA exploration -> lock estimates -> full SAEM + SE + LL
initial_runs = function(){
  runScenario()
  setInitialEstimatesToLastEstimates()
  set_project_settings(initial_estimates = FALSE)
  stopifnot(!getPopulationParameterEstimationSettings()$simulatedannealing)
  runScenario()
  get_pop_parms()
}


# ----------- interactive inspection -----------

read_pop_pred <- function(model_name) {
  tibble::as_tibble(readr::read_csv(file.path(mlx_model_here(model_name), "populationParameters.txt"),
                                    col_types = readr::cols()))
  
}

read_ind_pred <- function(model_name) {
  read_csv(file.path(mlx_model_here(model_name), "IndividualParameters", "estimatedIndividualParameters.txt"),
           col_types = cols()) %>%
    as_tibble()
}


# Returns estimated population parameters + SE as a tidy tibble.
# Call after runScenario() — does not require a saved project.
get_pop_parms <- function(se_method = c("stochasticApproximation", "linearization")) {
  se_method <- match.arg(se_method)

  estimates <- getEstimatedPopulationParameters() %>%
    data.frame() %>%
    rownames_to_column("parameter") %>%
    set_names(c("parameter", "estimate"))

  if(is.null(getEstimatedStandardErrors())) return(estimates)

  standard_errors <- getEstimatedStandardErrors()[[se_method]]
  full_join(estimates, standard_errors, by = "parameter")
}

# Set initial values (and optionally fix) all parameters from a reference tibble.
# input_parms: tibble with columns 'name' and 'value'
# Also sets RE variability structure from which omega_* rows are present.
# Primary use: transferring acute estimates into a rebound project.
set_parms = function(input_parms, ignore_parms = c("c"), fix_all = TRUE) {

  input_re_list <- filter(input_parms, str_detect(name, "omega")) %>%
    pull(name) %>%
    str_remove_all("omega_")

  start_re_structure <- getIndividualParameterModel()$variability$id
  start_re_structure[!names(start_re_structure) %in% input_re_list] <- FALSE
  setIndividualParameterVariability(start_re_structure)

  current_parms <- getPopulationParameterInformation()
  stopifnot(all(current_parms$name %in% c(input_parms$name, ignore_parms)))

  tmp <- left_join(current_parms, input_parms, by = "name") %>%
    mutate(initialValue = if_else(!is.na(value), value, initialValue)) %>%
    select(-value)

  if(fix_all) tmp$method <- "FIXED"
  setPopulationParameterInformation(tmp)
  getPopulationParameterInformation()
}

# Print full snapshot of current in-memory Monolix project state.
# Useful during interactive model building before save_project() is called.
getALL_mlx_info = function(){

  print("getPopulationParameterInformation")
  print(getPopulationParameterInformation())

  print("getIndividualParameterModel")
  print(getIndividualParameterModel())

  print("getContinuousObservationModel")
  print(getContinuousObservationModel())

  print("getEstimatedPopulationParameters")
  print(getEstimatedPopulationParameters())

  print("getEstimatedLogLikelihood")
  getEstimatedLogLikelihood()

}
