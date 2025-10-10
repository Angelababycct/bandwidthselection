# bandwidthSelection

> Optimal Bandwidth Selection for Time Series Analysis

## Overview

The `bandwidthSelection` package provides functions for optimal bandwidth selection in time series analysis. It implements automated and manual bandwidth selection techniques for various time series models.

## Installation

You can install the development version from GitHub:

```r
# Install devtools if not already installed
# install.packages("devtools")

# Install bandwidthSelection
devtools::install_github("Angelababycct/bandwidthSelection")

A useful walkthrough of using the bandwidth selection package with simulated data is provided via a vignette. To install the package with the vignette, and then view the vignette, use:

library(devtools)
devtools::install_github("Angelababycct/bandwidthSelection", build_vignettes = TRUE)
browseVignettes("bandwidthSelection")
vignette("bandwidthSelection-guide", package = "bandwidthSelection")

