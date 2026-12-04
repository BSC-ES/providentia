# Home

## Overview

Providentia is an evaluation software package developed at the [Barcelona Supercomputing Center](https://www.bsc.es/) (BSC-CNS) for the in-depth analysis of in-situ surface observations and colocated model output, tailored specifically for the atmospheric science community.

It covers the whole chain of an evaluation: getting the observations and the model output, colocating the model output with the observational stations, and analysing them together.

![Providentia workflow](uploads/workflow.svg)

Providentia has a variety of use modes:

1. **[Download](Download-mode)**: automatically retrieves and formats observational and model datasets.
2. **[Interpolation](Interpolation)**: spatially colocates model output with the observational stations.
3. **Analysis**: three ways to look at the data:
   * [Dashboard](Dashboard), for interactive quick-look visualisations
   * [Report](Report), for more exhaustive evaluations, generating PDF reports
   * [Library](Library-mode), for use of Providentia's backend functions in personal scripts or [Jupyter notebooks](Notebooks)

![Providentia dashboard: a map of the EBAS ozone stations, with the hourly timeseries, the statistics summary, the distribution and the daily, monthly and weekly cycles of the observations and five CAMS models](uploads/providentia.png)

## Getting started

If you are just starting with Providentia please see our handy starting guide: [Getting started](Getting-started)

We also have a number of tutorial notebooks that outline Providentia's features. Please see the [tutorials](https://github.com/BSC-ES/providentia/tree/master/tutorials) subdirectory to find these.

If you wish to see the previous Providentia training sessions and scientific and technical presentations, please see here: [Presentations](Presentations)

The full contents of the Providentia ReadtheDocs documentation can be found here: [Table of Contents](https://providentia.readthedocs.io/en/latest/)

## Bugs / New features

If you encounter a bug while using Providentia, and would like to report it to the Providentia development team please follow these steps:

1. Go to the Providentia GitHub repo [issues page](https://github.com/BSC-ES/providentia/issues).
2. Click on the 'New Issue' button.
3. Select 'Bug report' and fill in the template for fully detailing the bug. 

If you wish to request a new feature follow the same steps, except for step 3 select 'Blank Issue', and fully detail the new feature you would like. 

## Developers

See here for more information on the developers: [Meet the team](Meet-the-team)
