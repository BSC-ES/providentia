[![CI](https://github.com/BSC-ES/providentia/actions/workflows/pytest.yaml/badge.svg?key_text=CI&key_width=30)]([https://github.com/BSC-ES/providentia/actions](https://github.com/BSC-ES/providentia/actions/workflows/pytest.yaml))
[![Coverage](https://img.shields.io/codecov/c/github/BSC-ES/providentia.svg)](https://github.com/BSC-ES/providentia/actions)

## Overview

Providentia is an evaluation software package developed at the Barcelona Supercomputing Center for the in-depth analysis of in-situ surface observations and colocated model output, tailored specifically for the atmospheric science community.

Providentia has a variety of use modes:

* [Interpolation](https://providentia.readthedocs.io/en/latest/Interpolation.html), to spatially colocate model output with observational stations
* [Dashboard](https://providentia.readthedocs.io/en/latest/Dashboard.html), for interactive quick-look visualisations 
* [Report](https://providentia.readthedocs.io/en/latest/Report.html), for more exhaustive evaluations, generating PDF reports
* [Download](https://providentia.readthedocs.io/en/latest/Download-mode.html), to automatically retrieve and format observational and model datasets
* [Library](https://providentia.readthedocs.io/en/latest/Library-mode.html), for use of Providentia's backend functions in personal scripts or [Jupyter notebooks](https://providentia.readthedocs.io/en/latest/Notebooks.html)


## How to clone

Use the following command to get a copy of the repository:

```
git clone https://github.com/BSC-ES/providentia.git
```

## How it works

Every mode reads the same configuration file, and runs through the command line or in a script or notebook.

![Providentia workflow: from the command line or a script, a configuration file drives three modes, Download, Interpolation and Analysis](docs/source/uploads/workflow.svg)

## Getting started

For getting started using Providentia, please see our [Read the Docs](https://providentia.readthedocs.io/en/latest/Home.html).

## Bugs / New features

If you encounter a bug while using Providentia, and would like to report it to the Providentia development team please follow these steps:

1. Go to the Providentia GitHub repo [issues page](https://github.com/BSC-ES/providentia/issues).
2. Click on the 'New Issue' button.
3. Select 'Bug report' and fill in the template for fully detailing the bug. 

If you wish to request a new feature follow the same steps, except for step 3 select 'Blank Issue', and fully detail the new feature you would like. 