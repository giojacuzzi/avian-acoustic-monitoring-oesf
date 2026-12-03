# avian-acoustic-monitoring-oesf

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24768742.svg)](https://zenodo.org/records/24768742)

This repository contains the reproducible methods and results presented in the research article:

> Jacuzzi G., Minkova T.V., Kuehne L.M., Donato D.C., Converse S.J., Olden J.D. (in prep). Avian community responses to forest successional stage in a managed mosaic landscape.

## Prerequisites
- Ensure [Git LFS](https://git-lfs.com/) is installed prior to cloning this repository.
- R (tested with version 4.6.1). Package dependencies are installed automatically when the `src/global.R` script is sourced.

## Contents

- `data` – Data for acoustic monitoring and classifier configuration, avian species detections and traits, environmental covariates and projections, and site metadata.
- `src` – All source code for data processing, covariate calculation, Bayesian MCMC execution, statistical analyses, and figure generation. See documentation within each script for details.

Results can be reproduced in sequence with the manuscript beginning from script `src/5_analyses/1_diversity_composition.R`.
