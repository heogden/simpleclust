# simpleclust

`simpleclust` is a small helper package used for the simulation study associated
with the [AdaStruMM paper](https://arxiv.org/abs/2401.11827). It provides a
common interface for fitting several methods to simple clustered data sets with
one covariate and one response.

This package is not intended to be a general-purpose modelling package. The
code is included to make the simulation workflow easier to inspect and reuse,
and some functions are wrappers around other packages used as simulation
comparators.

## Installation

Install the package from GitHub with:

```r
remotes::install_github("heogden/simpleclust", dependencies = TRUE)
```

