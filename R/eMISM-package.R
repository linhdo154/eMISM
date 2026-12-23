#' eMISM: Empirical-Bayes Mechanistic Modeling
#'
#' eMISM estimates individual mechanistic ODE trajectories and their population
#' distribution from sparse, left-censored longitudinal data. The workflow is:
#'
#' 1. **Model**: declare the ODE with [eb_model_spec()], or use the eclipse
#'    model [eb_eclipse_model()].
#' 2. **Bank**: solve a Latin-hypercube bank of complete trajectories once with
#'    [eb_build_bank()] (box design [eb_design_box()], identifiable design
#'    [eb_design_eclipse_identifiable()], or your own [eb_design_custom()]).
#' 3. **Data**: put the observations in a standard form with [eb_data()].
#' 4. **Fit**: estimate the population weights, optionally with the residual SD
#'    and an unknown infection time, with [eb_fit()].
#' 5. **Individuals**: reconstruct each patient's trajectory and band with
#'    [eb_reconstruct()] and summarise parameters with [eb_individual_summary()].
#' 6. **Population**: inspect the fitted population with [eb_population()] and
#'    summarise it into kinetic phenotypes with [eb_phenotypes()] and
#'    [eb_membership()].
#'
#' Start with `vignette("eMISM")`. Example data: [emism_example],
#' [emism_lag_example]; simulate your own with [eb_simulate()].
#'
#' @keywords internal
"_PACKAGE"

utils::globalVariables(".data")
