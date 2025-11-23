
<!-- README.md is generated from README.Rmd. Please edit that file -->

# denseRpop

<!-- badges: start -->

<!-- badges: end -->

The goal of denseRpop is to provide a generalized framework for applying
density dependence to matrix population models. We use a framework that
we refer to as the “D-factor scaling framework.” In the D-factor scaling
framework, the value of a given vital rate or matrix element $\alpha$ at
a specified population density $N$ is given by
$$\alpha(N)=D*\alpha(N=0)$$. The functions in denseRpop assume that
vital rates are known or observed at low density $N\approx 0$, and that
the user is interested in exploring how density dependence may affect
vital rates and population growth.

The package denseRpop is being developed in parallel with a Shiny App
called ShinyPopRecovery. The package, and the Shiny App, are partially
intended as exploratory tools for data-poor settings. With limited data,
it may not be feasible to fit a statistical model relating population
growth and vital rates to population density. Instead, users can explore
the impact of different density-dependent scenarios on the vital rates
and population growth rate. It is up to the users to determine which
density-dependent scenarios are biologically realistic or meaningful,
based on available data from the focal population, natural history
knowledge of the population or species, or borrowing information from
closely-related taxa.

## Installation

You can install the development version of denseRpop from
[GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("chrissy3815/denseRpop")
```

## Example

This is a basic example using a toy matrix and applying density
dependence using the logistic model:

``` r
library(denseRpop)

# example matrices with 3 stages:
Fmat<- matrix(0, ncol=3, nrow=3)
Umat<- matrix(0, ncol=3, nrow=3)
Fmat[1,]<- c(0,1,3)
diag(Umat[-1,])<- c(0.4, 0.6)
Umat[3,3]<- 0.8

# simple starting vector: 1 individual in each stage:
startvec<- rep(1, ncol(Umat))

# Run a simple projection using logistic density dependence
example_sim<- project_Dfactor(Fmat, Umat, vector=startvec, time=30,
                              DDfunc='logistic', DDparams=list(K=100))

# Line plot:
plot(example_sim$pop, type='l', lwd=2, xlab='Time', ylab='Population size')
```

<img src="man/figures/README-example-1.png" width="100%" />
