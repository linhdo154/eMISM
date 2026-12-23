# eMISM: Empirical-Bayes Mechanistic Modeling

eMISM estimates individual mechanistic ODE trajectories and their
population distribution from sparse, left-censored longitudinal data.
The workflow is:

## Details

1.  **Model**: declare the ODE with
    [`eb_model_spec()`](https://linhdo154.github.io/eMISM/reference/eb_model_spec.md),
    or use the eclipse model
    [`eb_eclipse_model()`](https://linhdo154.github.io/eMISM/reference/eb_eclipse_model.md).

2.  **Bank**: solve a Latin-hypercube bank of complete trajectories once
    with
    [`eb_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_build_bank.md)
    (box design
    [`eb_design_box()`](https://linhdo154.github.io/eMISM/reference/eb_design_box.md),
    identifiable design
    [`eb_design_eclipse_identifiable()`](https://linhdo154.github.io/eMISM/reference/eb_design_eclipse_identifiable.md),
    or your own
    [`eb_design_custom()`](https://linhdo154.github.io/eMISM/reference/eb_design_custom.md)).

3.  **Data**: put the observations in a standard form with
    [`eb_data()`](https://linhdo154.github.io/eMISM/reference/eb_data.md).

4.  **Fit**: estimate the population weights, optionally with the
    residual SD and an unknown infection time, with
    [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

5.  **Individuals**: reconstruct each patient's trajectory and band with
    [`eb_reconstruct()`](https://linhdo154.github.io/eMISM/reference/eb_reconstruct.md)
    and summarise parameters with
    [`eb_individual_summary()`](https://linhdo154.github.io/eMISM/reference/eb_individual_summary.md).

6.  **Population**: inspect the fitted population with
    [`eb_population()`](https://linhdo154.github.io/eMISM/reference/eb_population.md)
    and summarise it into kinetic phenotypes with
    [`eb_phenotypes()`](https://linhdo154.github.io/eMISM/reference/eb_phenotypes.md)
    and
    [`eb_membership()`](https://linhdo154.github.io/eMISM/reference/eb_membership.md).

Start with
[`vignette("eMISM")`](https://linhdo154.github.io/eMISM/articles/eMISM.md).
Example data:
[emism_example](https://linhdo154.github.io/eMISM/reference/emism_example.md),
[emism_lag_example](https://linhdo154.github.io/eMISM/reference/emism_lag_example.md);
simulate your own with
[`eb_simulate()`](https://linhdo154.github.io/eMISM/reference/eb_simulate.md).

## See also

Useful links:

- <https://github.com/linhdo154/eMISM>

- <https://linhdo154.github.io/eMISM/>

- Report bugs at <https://github.com/linhdo154/eMISM/issues>

## Author

**Maintainer**: Linh Do <dodat.stats@gmail.com>

Authors:

- Linh Do <dodat.stats@gmail.com>

- Dat Do

- Bruce Rogers
