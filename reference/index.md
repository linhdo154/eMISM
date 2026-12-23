# Package index

## Model

- [`eb_eclipse_model()`](https://linhdo154.github.io/eMISM/reference/eb_eclipse_model.md)
  : The target-cell-limited model with an eclipse phase (manuscript eq.
  12)
- [`eb_model_spec()`](https://linhdo154.github.io/eMISM/reference/eb_model_spec.md)
  : Define an eMISM model
- [`eb_params()`](https://linhdo154.github.io/eMISM/reference/eb_params.md)
  : Declare the free parameters of an eMISM model (box design)
- [`eb_solve()`](https://linhdo154.github.io/eMISM/reference/eb_solve.md)
  : Solve one trajectory on the model grid

## Trajectory bank

- [`eb_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_build_bank.md)
  : Build the trajectory bank (manuscript Section 2.4.1)
- [`eb_load_or_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_load_or_build_bank.md)
  : Build the bank once and cache it
- [`eb_bank_from_curves()`](https://linhdo154.github.io/eMISM/reference/eb_bank_from_curves.md)
  : Wrap existing curves as a bank
- [`eb_design_box()`](https://linhdo154.github.io/eMISM/reference/eb_design_box.md)
  : Box design: Latin hypercube on the parameter box (manuscript Section
  2.4.1)
- [`eb_design_custom()`](https://linhdo154.github.io/eMISM/reference/eb_design_custom.md)
  : User-supplied design
- [`eb_design_eclipse_identifiable()`](https://linhdo154.github.io/eMISM/reference/eb_design_eclipse_identifiable.md)
  : Identifiable design for the eclipse model

## Data

- [`eb_data()`](https://linhdo154.github.io/eMISM/reference/eb_data.md)
  : Prepare observations for eMISM
- [`eb_simulate()`](https://linhdo154.github.io/eMISM/reference/eb_simulate.md)
  : Simulate a viral-load cohort from the eclipse model
- [`emism_example`](https://linhdo154.github.io/eMISM/reference/emism_example.md)
  : Example cohort with a known infection time
- [`emism_lag_example`](https://linhdo154.github.io/eMISM/reference/emism_lag_example.md)
  : Example cohort with an unknown infection time

## Fitting

- [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md) :
  Fit eMISM (Step 1: population and individual posteriors)
- [`eb_fit_weights()`](https://linhdo154.github.io/eMISM/reference/eb_fit_weights.md)
  : Population weights on a fixed support
- [`eb_loglik_matrix()`](https://linhdo154.github.io/eMISM/reference/eb_loglik_matrix.md)
  : Patient-by-atom censored log-likelihood matrix
- [`eb_discrepancy_matrix()`](https://linhdo154.github.io/eMISM/reference/eb_discrepancy_matrix.md)
  : Censor-aware screening discrepancy matrix (Supplementary Section S4)
- [`eb_marginal_loglik()`](https://linhdo154.github.io/eMISM/reference/eb_marginal_loglik.md)
  : Marginal log-likelihood of a fit

## Individuals and population

- [`eb_reconstruct()`](https://linhdo154.github.io/eMISM/reference/eb_reconstruct.md)
  : Individual trajectory reconstruction (manuscript Section 2.3)
- [`eb_individual_summary()`](https://linhdo154.github.io/eMISM/reference/eb_individual_summary.md)
  : Posterior summaries of individual parameters (and the lag)
- [`eb_population()`](https://linhdo154.github.io/eMISM/reference/eb_population.md)
  : The fitted population G-hat as weighted atoms
- [`eb_phenotypes()`](https://linhdo154.github.io/eMISM/reference/eb_phenotypes.md)
  : Functional phenotypes: the trajectory dendrogram (manuscript Section
  2.5)
- [`eb_membership()`](https://linhdo154.github.io/eMISM/reference/eb_membership.md)
  : Soft phenotype membership (manuscript Section 2.5)
- [`eb_phenotype_features()`](https://linhdo154.github.io/eMISM/reference/eb_phenotype_features.md)
  : Medoid features: peak time and height, onset and end above the
  limit, duration, area above the limit

## Plots

- [`eb_plot_individual()`](https://linhdo154.github.io/eMISM/reference/eb_plot_individual.md)
  : Plot individual reconstructions with their data
- [`eb_plot_population()`](https://linhdo154.github.io/eMISM/reference/eb_plot_population.md)
  : Plot the fitted population of trajectories
- [`eb_plot_retention()`](https://linhdo154.github.io/eMISM/reference/eb_plot_retention.md)
  : Plot the retained heterogeneity curve R(K)

## Package

- [`eMISM`](https://linhdo154.github.io/eMISM/reference/eMISM-package.md)
  [`eMISM-package`](https://linhdo154.github.io/eMISM/reference/eMISM-package.md)
  : eMISM: Empirical-Bayes Mechanistic Modeling
