# Configuration fields

Configuration fields determine how Providentia behaves during a run using a configuration file. Below is a full list of all available parameters organised by mode.

These fields can also be set via command line arguments, for more details, see the [Command line configuration page](Command-line-configuration).

(shared-parameters)=
## Shared parameters

Some of these fields are required depending on the mode. If a parameter required by a given mode is missing, Providentia will fail.

| Parameter | Required in | Description | Default
| ------ | ------ | ------ | ------ |
| `observations` | Dashboard, Report, Interpolation | Network to load observations from, can be multiple (e.g. `CAPMoN, EBAS`). The networks can be GHOST or non-GHOST. For GHOST see [Available Networks](ghost-networks) for the available options. Satellite observations (`tropomi`, listed in `satellites` of `available_observations` in `settings/available_inputs.yaml`) can only be used in interpolation and download modes, alone or together with networks (e.g. `EBAS, tropomi`): in interpolation their tasks are created, but fail for now (see [Interpolation](Interpolation)), and in download mode they are ignored with a warning and the models are downloaded for the species to compare with them (see [BSC download](BSC-download)). The older names `network`, `observation` and `framework` still work, with a warning, but will be deprecated in the future in favour of `observations`. | — |
| `processing_level` | Satellite observations | Processing level of the satellite observations in `observations`: one of the levels listed in `processing_levels` of the satellite in `settings/satellites.yaml` (for `tropomi`: `L1` or `L2`). | — |
| `processing_type` | Satellite observations | Processing type of the satellite observations in `observations`: one of the types listed in `processing_types` of the satellite in `settings/satellites.yaml` (for `tropomi`: `OFFL` (offline), `NRTI` (near real time) or `RPRO` (reprocessing)). | — |
| `model`, `models`, `experiments`, `experiment` | Dashboard, Report, Interpolation | Model to load data from, can be multiple (e.g. `mod1, mod2`). Model IDs can optionally include domain and/or ensemble information in the following formats: `modelID`, `modelID-ensemble`, `modelID-domain` or `modelID-domain-ensemble`. Also, `model`, `domain` and/or `ensemble` can be specified separately. A forecast option can also be appended at the end (e.g. `modelID-domain-ensemble-day3`), with the same values as the `forecast` field. As forecast options are applied to all models, all models with forecast data must have the same forecast option(s), and it cannot be set in both the model name and the `forecast` field. A gridded model (`::gridded`) loaded with its interpolated version must have the same forecast option as it, as it is read for the same forecast days. A gridded model loaded without its interpolated version can have its own forecast option (e.g. `modelID-domain-ensemble-day3::gridded`). The interpolation mode goes after the forecast option (e.g. `modelID-domain-ensemble-day3::interpolated`). Model IDs can also be mapped to alternative names (aliases) by appending them in parentheses after the ID (e.g. `mod1-dom-ens, mod2-dom-ens (altmod1, altmod2)`). Aliases cannot contain `-daily`, `-combined`, `-day` (e.g. `mod-day3`) or `gridded`, as these mark forecast options and gridded models in the data labels. | — |
| `species` | All modes | Species to load, can be multiple (e.g. `sconco3, sconcno2`). Each species can also be written with its GHOST key, keeping its case (e.g. `O3, NO2` for `sconco3, sconcno2`, `AOD_550nm` for `od550aero`; `CO` is carbon monoxide and `Co` cobalt). With satellite observations (interpolation only), species are written with their GHOST keys, which are kept as the species: a key that is not in GHOST 2.0 (e.g. a species name such as `sconcno2`) is removed with a warning, and a key the satellite does not list in `settings/satellites.yaml` (for `tropomi`, only `NO2`), a wildcard or a species pair stops the run; together with networks, a species that the satellite does not list is only used for the networks. See the [Available Species](Available-species) page for options. Wildcards (`*`) expand to multiple variables (e.g. `vconcaerobin*` → `vconcaerobin1`, `vconcaerobin2`, etc.). A model species can be optionally interpolated to a different observational species via the syntax: `model_species@observational_species` - see [Interpolating between species](interpolation-between-species). | — |
| `resolution` | All modes | Temporal resolution of data to load (e.g. `hourly`), cannot be multiple. For GHOST networks, the available resolutions are: `hourly, daily, monthly`, and an optional `hourly_instantaneous` resolution for variables measured instantaenously, e.g. meteorological. For non-GHOST networks, available options are defined under the `nonghost_available_resolutions` key in `available_inputs.yaml` and can be modified by the user. | — |
| `start_date` | All modes | Data start date in `YYYYMMDD` format (e.g. `20170101`), or `YYYYMM` in the interpolation mode . | — |
| `end_date` | All modes | Data end date in `YYYYMMDD` format (e.g. `20180601`), or `YYYYMM` in the interpolation mode | — |
| `ghost_version` | Optional | GHOST version used when a GHOST network is selected. | `1.5` |
| `ghost_features` | Optional | Level of GHOST features to utilise: `max`, `med` or `min`. `max` means all GHOST filter variables and metadata are read, `min` means no GHOST filter variables and very limited metadata are read , and `med` means GHOST native coverage filter variables are not read, and a curated selction is read. | `med` |
| `domain` | Optional | Domain of the model (e.g. `regional`, `global`). When multiple model IDs and multiple ensembles/domains are provided, all possible combinations of model, domain and ensemble will be used. Options are defined under the `available_domains` key in `available_inputs.yaml` and can be modified by the user. | All available |
| `ensemble` | Optional | Ensemble member number (e.g. `000`, `001`), or ensemble statistic of the model (e.g. `av` for ensemble average, or `av_an` for ensemble analysis average). When multiple model IDs and multiple ensembles/domains are provided, all possible combinations of model, domain and ensemble will be used. | All available, except in interpolation mode where the default is `000`. |
| `forecast` | Optional | Controls how forecast data is handled: `day`, `daily`, `combined`, `dayN`, `dailyN`, `combinedN`. Multiple values of the same type can be provided (e.g. `day`, `day2`, `day3`), but different types cannot be mixed (i.e. `day` options cannot be combined with `daily` or `combined`). To limit to specific forecast days, append the day number to the option (e.g. `day1`, `daily2`, `combined3`). This variable must be set to a valid value when performing interpolation for forecast data. Forecast options can also be set in the model name (see `model`). | — |
| `filter_species` | Optional | Filter read species by other species data within a data range. The first value set is the lower bound to filter by, and the second value the upper bound. Place a sign before each bound value to inform if the filter should be inclusive or exclusive of the bound, (e.g. `>` or `>=`). If no sign is set then the bound is exclusive, i.e. `>` for the lower bound and `<` for the upper bound. If not wishing to set either the lower or upper bounds, a `:` can be used. Optionally, a fill value can also be given as a third value to impose what the filtered data is set to, by default this is `NaN`. Multiple filters can be  set together separated by a comma (e.g. `network1:species1 (>lowerlim, <=upperlim, fillvalue), network2:species2 (:, <upperlim)`). As in `species`, each species can be written with its GHOST key (e.g. `EBAS:NO2 (>=0, <=30)`). | — |
| `ghost_root` | Optional | Root directory for GHOST observations, overwrites `data_paths.yaml` | From `data_paths.yaml` |
| `nonghost_root` | Optional | Root directory for non-GHOST observations, overwrites `data_paths.yaml` | From `data_paths.yaml` |
| `mod_root` | Optional | Root directory for interpolated model data, overwrites `data_paths.yaml` | From `data_paths.yaml` |
| `mod_to_interp_root` | Optional | Root directory for non-interpolated model data, overwrites `data_paths.yaml` | From `data_paths.yaml` |
| `config_dir` | Optional | Path to all configuration files. | `configurations/` |
| `cartopy_data_dir` | Optional | Cartopy data directory. | In HPC: `/gpfs/projects/bsc32/software/rhel/9.2/software/Cartopy/0.23.0-foss-2023b-Python-3.11.5/lib/python3.11/site-packages/cartopy/data`. In local: Downloaded from the internet on the fly. |

If the number of networks and species are **both** multiple but not equal, Providentia will throw the error `Error: The number of "observations" and "species" fields is not the same.` and the user will be required to clearly specify which networks and species they want. For example, this would not be accepted:

```
observations = EBAS, EEA_AQ_eReporting
species = sconco3, sconcno2, sconcso2
```

But this would:
```
observations = EBAS, EBAS, EBAS, EEA_AQ_eReporting, EEA_AQ_eReporting, EEA_AQ_eReporting
species = sconco3, sconcno2, sconcso2, sconco3, sconcno2, sconcso2
```

(visualization-parameters)=
## Parameters for analysis and visualization modes (Dashboard, Report, Library)

Apart from the common parameters, these are the fields used by all analysis and visualisation modes ([Dashboard](Dashboard), [Report](Report), [Library](Library)). All parameters in this section are **optional**.

| Parameter | Description | Default |
| ------ | ------ | ------ |
| `statistic_mode` | Statistic mode: `Temporal\|Spatial`, `Spatial\|Temporal`, `Flattened`. | `Temporal\|Spatial` |
| `statistic_aggregation` | Aggregation statistic: `Median`, `Mean`, `p1`, `p5`, `p10`, `p25`, `p75`, `p90`, `p95`, `p99`. | Depends on `statistic_mode`: `Median` if `Temporal\|Spatial` or `Spatial\|Temporal`; no aggregation if `Flattened` |
| `timeseries_statistic_aggregation` | Timeseries aggregation statistic: `Median`, `Mean`, `p1`, `p5`, `p10`, `p25`, `p75`, `p90`, `p95`, `p99`. | `Median` |
| `periodic_statistic_mode` | Periodic statistic mode: `Independent`, `Cycle`. | `Independent` |
| `periodic_statistic_aggregation` | Periodic aggregation statistic: `Median`, `Mean`, `p1`, `p5`, `p10`, `p25`, `p75`, `p90`, `p95`, `p99`. | `Median` |
| `temporal_colocation` | Boolean variable to set if you want to temporally colocate the observation and model data. | `True` |
| `temporal_colocation_active` | Boolean variable | `False` |
| `spatial_colocation` | Boolean variable to set if you want to spatially colocate the observation and model data across multiple species. Always `True` in the dashboard. | `True` |
| `spatial_colocation_tolerance` | Spatial colocation tolerance to match stations by `longitudes`/`latitudes` and/or `measurement_altitudes` (in metres) | `19.053` |
| `spatial_colocation_validation` | Boolean variable to validate spatial colocation intersections via position using `spatial_colocation_tolerance` | `True` |
| `spatial_colocation_validation_tolerance` | Spatial colocation validation tolerance to validate station reference/station name match of stations by longitude/latitude position (in metres) | `10000.0` |
| `spatial_colocation_station_reference` | Boolean variable to indicate the use of `station_reference` variable for spatial colocation |  `True` |
| `spatial_colocation_station_name` | Boolean variable to indicate usage of `station_name` variable for spatial colocation |  `True` |
| `spatial_colocation_longitude_latitude` | Boolean variable to indicate the use of `longitude` and `latitude` variables for spatial colocation |  `True` |
| `spatial_colocation_measurement_altitude` | Boolean variable to indicate the use of `measurement_altitude` variable for spatial colocation |  `True` |
| `plot_characteristics_filename` | The path to the file containing the plot characteristics. | — |
| `observations_data_label` | Alias for observational data | `observations` |
| `lower_bound` | Filter out data lower than this set limit, in the units of the data read (the units of the files for non-GHOST data). By default, the extreme lower limit of the species, converted to those units. If multiple networks or species are being read then this can either be one value, setting the same limit for all of them, or one value per `observations` / `species` pair, in their order (e.g. `observations = EBAS, eea/eionet`, `species = sconco3` and `3, 4` set 3 for EBAS and 4 for eea/eionet). | — |
| `upper_bound` | Filter out data above this set limit, in the units of the data read (the units of the files for non-GHOST data). By default, the extreme upper limit of the species, converted to those units. If multiple networks or species are being read then this can either be one value, setting the same limit for all of them, or one value per `observations` / `species` pair, in their order (e.g. `observations = EBAS, eea/eionet`, `species = sconco3` and `3, 4` set 3 for EBAS and 4 for eea/eionet). | — |
| `map_extent` | Set the map plot extents with the syntax: minimum longitude, maximum longitude, minimum latitude, maximum latitude (e.g. `-30, 50, 20, 90`). | `[-180, 180, -90, 90]` in Dashboard, adapted to selected stations in Report and Library |
| `map_grid_forecast_lead_days` | Lead days of a gridded forecast model averaged on the grid drawn under the maps, chosen from the loaded ones, as numbers or forecast days (e.g. `2, 4` or `day2, day4`). In Report and Library modes, only used on maps without a lead day of their own. In the Dashboard, sets the lead days checked in **Forecast grid lead days** when the configuration file is loaded (see [Gridded data](choosing-the-grid-lead-days)). | All loaded lead days |
| `remove_extreme_stations` | Type of extreme stations removal, from the options given in `remove_extreme_stations.yaml`. | — |
| `resampling_resolution` | Resolution you want to resample your data to: `hourly`, `3hourly`, `6hourly`, `daily`, `monthly`, `annual`. | — |
| `multispecies_units` | Units of data in multispecies plots. Only accepts strings, if units for each network and species are: {'EBAS|sconco3': 'ug m-3', 'EBAS|sconcno2': 'ug m-3', 'EBAS|sconcco': 'mg m-3', 'EBAS|sconcso2': 'ug m-3'}, choose only one between ug m-3 and mg m-3 (e.g. `ug m-3`) and the data of the species that are not in the chosen units will be converted. | — |
| `station_order` | Order stations by the values of any metadata variable, e.g. `latitude`, or randomly by setting `random`. By default the ordering is done in ascending order, for both text and numeric fields. In order to sort in descending order add the `\|\| descending` argument | — |
| `station_cap` | Cap number of stations to visualise to an integer maximum e.g. `100` | — |
| `plots` | Plots to visualise, this can be in the form of a list (e.g `timeseries, periodic-violin, scatter, distribution`), or the name of a preset group of plots from `settings/report_plots.yaml` (e.g. `standard`). Preset names cannot take the name of a plot type (e.g. `timeseries`). Each plot can be defined with valid plot options via the `_option` suffix (e.g. `taylor_perstation`), and/or a `-stat` suffix to select a statistic where the plot supports one (e.g. `periodic-r`). For the dashboard, up to 4 plots are shown: if the number exceeds this only the first 4 are kept, and if there are fewer the empty positions are left blank. The map is always shown in the dashboard, so `map` entries are ignored there, with a warning (its statistic is chosen in the map settings menu). | — |

(dashboard-parameters)=
## Dashboard parameters

This parameter is used only in the [Dashboard mode](Dashboard). It is **optional**.

| Parameter | Description | Default |
| ------ | ------ | ------ |
| `dashboard_plots` | Plots that will be active in the dashboard once it is launched, this can be in the form of a list (e.g. `timeseries, periodic-violin, scatter, distribution`), or the name of a preset group of plots from `settings/report_plots.yaml` (e.g. `standard`). Preset names cannot take the name of a plot type (e.g. `timeseries`). Each plot can be defined with valid plot options via the `_option` suffix (e.g. `taylor_perstation`), and/or a `-stat` suffix to select a statistic where the plot supports one (e.g. `periodic-r`). Up to 4 plots are shown: if the number exceeds this only the first 4 are kept, and if there are fewer the empty positions are left blank. The map is always shown, so `map` entries are ignored, with a warning (its statistic is chosen in the map settings menu). The available plots are defined under the `available_matplotlib_plots` key in `available_inputs.yaml`. This overrides the `plots` variable if set. | `timeseries, statsummary, distribution, periodic` |

(report-parameters)=
## Report parameters

These parameters are used only in the [Report mode](Report). All of them are **optional**.

| Parameter | Description | Default |
| ------ | ------ | ------ |
| `report_plots` | Plots to make in a report, this can be in the form of a list (e.g. `timeseries, periodic-violin, scatter, distribution`), or the name of a preset group of plots from `settings/report_plots.yaml` (e.g. `standard`). Preset names cannot take the name of a plot type (e.g. `timeseries`). Each plot can be defined with valid plot options via the `_option` suffix (e.g. `taylor_perstation`), and/or a `-stat` suffix to select a statistic where the plot supports one (e.g. `periodic-r`). This overrides the `plots` variable if set. | `standard` |
| `report_summary` | Boolean variable to set if you wish to make specific plots for each station in subsection. | `True` |
| `report_stations` | Boolean variable to set if you wish to make summary plots across station subsection. | `False` |
| `report_title` | The header in the first page of the report (as in the PDF). | `Providentia Report` |
| `report_filename` | The filename of the report or the path to create the report (as in the PDF). | `PROVIDENTIA_Report` |
| `harmonise_stations` | Boolean variable to set if you wish to harmonise axes limits across stations for stations report. | `True` |
| `harmonise_summary` | Boolean variable to set if you wish to harmonise axes limits across subsections for summary report. | `True` |

(interpolation-parameters)=
## Interpolation parameters

These parameters are used only in the [Interpolation mode](Interpolation). All of them are **optional**.

| Parameter | Description | Default |
| ------ | ------ | ------ |
| `interp_n_neighbours` | Number of nearest neighbours used for interpolation | `4` |
| `interp_reverse_vertical_orientation` | Reverse vertical order of model levels | `False` |
| `interp_chunk_size` | Minimum number of jobs per interpolation chunk | `16` |
| `interp_job_array_limit` | Maximum number of chunks in the job array | `100` |
| `interp_cleanup` | Cleanup by removing non-interpolated model files after interpolation is complete | `False` |
| `interp_multiprocessing` | Use multiprocessing instead of Greasy on HPC systems | `False` |
| `interp_spinup_timesteps` | Number of initial timesteps skipped for model spin-up | `0` |
| `interp_model_downsampling` | Statistic for the downsampling of the model resolution to the observational resolution: `mean`, `median`. Any other value stops the run. | `mean` |
| `interp_model_upsampling` | Method for the upsampling of the model resolution to the observational resolution: `fill`, `gaps`. `fill` repeats each model value until the next model time step, and `gaps` sets NaN values for the times the model does not have. Any other value stops the run. | `fill` |
| `interp_method` | Method to compare the models with satellite observations: one of the methods listed in `interp_methods` of the satellite in `settings/satellites.yaml` (for `tropomi`, only `precise`: the model is interpolated to each satellite pixel). Any other value stops the run. It is not used for networks, where it is ignored with a warning. | `precise` with satellite observations |
| `network_type` | Determines whether to use all GHOST or all non-GHOST networks when the `observations` field uses the `*` wildcard.  | — |
| `model_resolution` | Model resolution if different from observations. | Same as `resolution` |

(download-parameters)=
## Download parameters

These parameters are used only in the [Download mode](Download). All of them are **optional**.

| Parameter | Description | Default |
| ------ | ------ | ------ |
| `dl_overwrite` | Indicates whether previously downloaded files should be overwritten: `True`, `False`. | — |
| `dl_ghost_source`  | Determines where GHOST observations are downloaded from: `bsc`, `zenodo`. | — |
| `dl_interpolated`  | Specifies whether the interpolated versions of the model output should be downloaded: `True`, `False`. | — |
| `dl_mode` | Selects what to download when both observations and model output are present in the configuration file: `obs`, `mod`, `both`. | — |
| `dl_thredds_update` | Specifies if the datasets information from Thredds should be updated per species every time we download data. The information is stored [here](https://github.com/BSC-ES/providentia/tree/master/settings/internal/actris/files): `True`, `False`. | — |
| `network_type` | Determines whether to use all GHOST or all non-GHOST networks when the `observations` field uses the `*` wildcard: `ghost`, `non-ghost`.  | — |
| `dl_timeout` | Sets the timeout (in seconds) for downloads from HPC systems, covering interpolated and non-interpolated model data as well as GHOST and non-GHOST observations. | `180` |
| `model_resolution` | Model resolution if different from observations. | Same as `resolution` |

## Models

In Providentia, models can be set in different ways depending on how the **model, domain and ensemble** are defined.

### 1. Define model, domain and ensemble independently

You can specify each field separately:

```ini
model = cams61_monarch_ph3
domain = eu
ensemble = allmembers
```

You can also define only some of them:

```ini
model = cams61_monarch_ph3
domain = eu
```

```ini
model = cams61_monarch_ph3
ensemble = allmembers
```

Or only the model:

```ini
model = cams61_monarch_ph3
```

### 2. Combine model and domain

The domain can be included directly in the model name:

```ini
model = cams61_monarch_ph3-eu
ensemble = allmembers
```

Or:

```ini
model = cams61_monarch_ph3-eu
```


### 3. Combine model and ensemble

```ini
model = cams61_monarch_ph3-allmembers
domain = eu
```

### 4. Combine model, domain and ensemble

```ini
model = cams61_monarch_ph3-eu-allmembers
```

### Aliases

Aliases can simplify long model names.

They work in two cases:

1. **Combined model, domain and ensemble**

```ini
model = cams61_monarch_ph3-eu-allmembers, cams_reanalysis_ensemble_validated-regional-000 (MONARCH, CAMS)
```

2. **Independent fields with only one value each**

```ini
model = cams61_monarch_ph3 (MONARCH)
domain = eu
ensemble = allmembers
```

### Gridded models

By default, models are read interpolated to the station locations. To read a model on its own grid and draw it on the map, add `::gridded` at the end of its name:

```ini
model = cams61_emep_ph2-eu-000::gridded
```

The same model can be loaded both interpolated and gridded by listing it twice:

```ini
model = cams61_emep_ph2-eu-000, cams61_emep_ph2-eu-000::gridded
```

Only one gridded model can be loaded at a time. See [Gridded data](Gridded-data.md) for more details.