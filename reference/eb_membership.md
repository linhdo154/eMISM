# Soft phenotype membership (manuscript Section 2.5)

a_ih = sum of q_im over retained atoms in phenotype h; r_i = sum_h a_ih;
pi_ih = a_ih / r_i. Reports the dominant phenotype, its probability, the
membership entropy H_i and exp(H_i).

## Usage

``` r
eb_membership(fit, phenotypes)
```

## Arguments

- fit:

  an
  [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

- phenotypes:

  an
  [`eb_phenotypes()`](https://linhdo154.github.io/eMISM/reference/eb_phenotypes.md)
  from `fit`.

## Examples

``` r
model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
                          floor = 1e-5)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.1, 5))
bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
                  censored = "censored", lod = "lod")
fit    <- eb_fit(data, bank, sigma = 0.5)
ph  <- eb_phenotypes(fit, lod = 2.66)
mem <- eb_membership(fit, ph)
# each person's probability of belonging to each phenotype
head(mem$probabilities)
#>        id retained_posterior_mass            P1           P2           P3
#> P001 P001               0.9995909  4.234923e-34 5.075619e-06 7.989118e-09
#> P002 P002               1.0000000 3.491077e-115 6.302324e-23 7.584274e-39
#> P003 P003               0.9984052  3.967716e-16 9.906425e-01 1.744830e-08
#> P004 P004               0.9999999  1.284595e-13 1.000000e+00 2.144991e-10
#> P005 P005               0.9700176  4.366579e-43 3.647804e-17 8.780929e-11
#> P006 P006               0.9995679  2.322155e-02 7.012248e-01 1.795525e-04
#>                P4
#> P001 9.999949e-01
#> P002 1.000000e+00
#> P003 9.357435e-03
#> P004 3.215210e-20
#> P005 1.000000e+00
#> P006 2.753741e-01

# and the phenotype each person is most likely to belong to
head(mem$summary)
#>        id dominant_phenotype dominant_probability membership_entropy
#> P001 P001                  4            0.9999949       6.710975e-05
#> P002 P002                  4            1.0000000       3.221656e-21
#> P003 P003                  2            0.9906425       5.302789e-02
#> P004 P004                  2            1.0000000       4.993774e-09
#> P005 P005                  4            1.0000000       2.121110e-09
#> P006 P006                  2            0.7012248       6.929364e-01
#>      effective_phenotypes retained_posterior_mass
#> P001             1.000067               0.9995909
#> P002             1.000000               1.0000000
#> P003             1.054459               0.9984052
#> P004             1.000000               0.9999999
#> P005             1.000000               0.9700176
#> P006             1.999579               0.9995679
```
