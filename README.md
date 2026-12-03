# avian-acoustic-monitoring-oesf

[![DOI](TODO)]()

This repository contains the reproducible methods and results presented in the research article:

> Jacuzzi G., Minkova T.V., Kuehne L.M., Donato D.C., Converse S.J., Olden J.D. (in prep). Avian community responses to forest successional stage in a managed mosaic landscape.

## Prerequisites
- Ensure [Git LFS](https://git-lfs.com/) is installed prior to cloning this repository
- Dependencies to execute R scripts are installed automatically when the `src/global.R` script is sourced

## Contents

- `data` – Data for acoustic monitoring and classifier configuration, avian species detections and traits, environmental covariates and projections, and site metadata.
- `src` – All source code for data processing, covariate calculation, statistical analyses, model predictions, and figure generation. See documentation within each script for details.

Results can be reproduced in sequence with the manuscript beginning from script `src/5_analyses/1_diversity_composition.R`.
