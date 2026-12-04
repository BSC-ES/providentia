[![CI](https://github.com/BSC-ES/providentia/actions/workflows/pytest.yaml/badge.svg?key_text=CI&key_width=30)](https://github.com/BSC-ES/providentia/actions/workflows/pytest.yaml)
[![Coverage](https://img.shields.io/codecov/c/github/BSC-ES/providentia.svg)](https://github.com/BSC-ES/providentia/actions)

## Overview

Providentia is an evaluation software package developed at the [Barcelona Supercomputing Center](https://www.bsc.es/) (BSC-CNS) for the in-depth analysis of in-situ surface observations and colocated model output, tailored specifically for the atmospheric science community.

It covers the whole chain of an evaluation: getting the observations and the model output, colocating the model output with the observational stations, and analysing them together.

![Providentia workflow: from the command line or a script, a configuration file drives three modes, Download, Interpolation and Analysis](docs/source/uploads/workflow.svg)

Providentia has a variety of use modes:

1. **[Download](https://providentia.readthedocs.io/en/latest/Download-mode.html)**: automatically retrieves and formats observational and model datasets.
2. **[Interpolation](https://providentia.readthedocs.io/en/latest/Interpolation.html)**: spatially colocates model output with the observational stations.
3. **Analysis**: three ways to look at the data:
   * [Dashboard](https://providentia.readthedocs.io/en/latest/Dashboard.html), for interactive quick-look visualisations
   * [Report](https://providentia.readthedocs.io/en/latest/Report.html), for more exhaustive evaluations, generating PDF reports
   * [Library](https://providentia.readthedocs.io/en/latest/Library-mode.html), for use of Providentia's backend functions in personal scripts or [Jupyter notebooks](https://providentia.readthedocs.io/en/latest/Notebooks.html)

![Providentia dashboard: a map of the EBAS ozone stations, with the hourly timeseries, the statistics summary, the distribution and the daily, monthly and weekly cycles of the observations and five CAMS models](docs/source/uploads/providentia.png)

## Getting started

Use the following command to get a copy of the repository:

```
git clone https://github.com/BSC-ES/providentia.git
```

If you are just starting with Providentia please see our handy starting guide: [Getting started](https://providentia.readthedocs.io/en/latest/Getting-started.html)

We also have a number of tutorial notebooks that outline Providentia's features. Please see the [tutorials](https://github.com/BSC-ES/providentia/tree/master/tutorials) subdirectory to find these.

If you wish to see the previous Providentia training sessions and scientific and technical presentations, please see here: [Presentations](https://providentia.readthedocs.io/en/latest/Presentations.html)

The full contents of the Providentia ReadtheDocs documentation can be found here: [Table of Contents](https://providentia.readthedocs.io/en/latest/)

## Bugs / New features

If you encounter a bug while using Providentia, and would like to report it to the Providentia development team please follow these steps:

1. Go to the Providentia GitHub repo [issues page](https://github.com/BSC-ES/providentia/issues).
2. Click on the 'New Issue' button.
3. Select 'Bug report' and fill in the template for fully detailing the bug. 

If you wish to request a new feature follow the same steps, except for step 3 select 'Blank Issue', and fully detail the new feature you would like. 

## Developers

See here for more information on the developers: [Meet the team](https://providentia.readthedocs.io/en/latest/Meet-the-team.html)
