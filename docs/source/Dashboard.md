# Dashboard

Providentia's dashboard was designed to allow for interactive quick-look visualisations of observations and colocated model output.

![providentia](uploads/providentia.png)

## Getting started

To start the dashboard, run the following command in the command line. The configuration file is optional:

```
./bin/providentia --config=/path/to/file/example.conf
```

The dashboard mode only fetches content from one section of the configuration file.
If more than one section is defined, a pop-up will appear asking you to select the desired section:

![providentia](uploads/section_pop_up.png)

Alternatively, you can specify it directly using the `--section` parameter.

## Dashboard configuration fields

All parameters that can be used in the dashboard configuration files can be found in the [Shared Parameters](shared-parameters), [Analysis and Visualization Parameters](visualization-parameters) or [Dashboard Parameters](dashboard-parameters) sections of the Configuration Fields page.

## Menu bar

![providentia](uploads/dashboard_menu.png)

After launching the dashboard you will see at the top of the window a menu bar with multiple drop-down menus and buttons that can be selected.

The main options can de separated into 6 distinct sections: 

- **Data Selection**
- **Filters**
- **Statistics**
- **Colocation**
- **Resampling**
- **Site Selection**

### Data Selection

![providentia](uploads/dashboard_dataselection.png)

Under this section, to the furthest left there are four drop-down menus and two rangeboxes. The rangeboxes will contain a default start date and end date (in the format YYYYMMDD). Change these if you wish to analyse a different time period. 

Once the time period had been updated the drop-down menus will update to show the available observations (networks), temporal resolutions, matrix (type of observations), and species. Select the desired fields from each menu.

If the observations that were selected have no data in the new time period, a message is shown, no observations are selected and the **READ** button is disabled until some are chosen from the observations menu. The temporal resolutions menu always lists every resolution that has data in the time period, and the observations menu only lists the networks that have data for the selected resolution, matrix and species. If the start date is not before the end date, or there is no data at all in the time period, the observations and resolution menus are emptied and the **READ** button is disabled until the dates are corrected. The same happens if every option of the observations, matrix or species menu is unticked. Hover over the disabled **READ** button to see the reason.

The GHOST version menu, first in the Observations section, is always enabled: the GHOST networks in the observations menu are those with data for the selected GHOST version.

The matrix and species menus do not depend on the data: they list the matrices and species of the species reference of Providentia (see [Available species](Available-species.md)), whatever the GHOST version, and the species menu only shows the species of the ticked matrices.

When the GHOST version changes in its menu, its GHOST standards are used from then on (species, units and limits, QA and flags). The **QA** and **FLAGS** windows list the items of that version, starting again from its default selection. When **READ** is clicked with GHOST networks, if a selected species is not in that version, a message says so, it is unticked and the other species are read. If none of the selected species is in that version, nothing is read until a different GHOST version (or species) is selected.

Next, there are four pop-up menus:
* **QA** contains the GHOST quality assurance flags to filter observations by, as explained in [QA](QA-filtering.md).
* **FLAGS** contain standardised data reporter provided flags to filter observations by, as explained in [Flags](QA-filtering.md).
* **MODELS** contains a list of models that are available to load for the current data selection.
* **SPECIES** can be used to filter your current network-species by the values of other network-species, as explained in [Multispecies filtering](Multispecies-filtering).

After having set all the fields that the user wants, then the last step is to click the **READ** button. After reading the data, a map plot appears showing the available stations that correspond to the data selection. 

If the user makes changes to any of the fields in this section, it is needed to reclick on **READ** in order to apply the changes.

### Filters

![providentia](uploads/dashboard_filters.png)

The filters section provides a variety of options to filter data or stations. A detailed review of all the filter options available in Providentia can be found here: [Filtering](Filtering).

After having selected or modified any filters in this section, simply click the **FILTER** button to apply the filters or the **RESET** button to undo any filters back to the defaults. 

##### BOUNDS

Often it is desired to remove values which exceed certain extreme bounds, as it is known that data should appear at such extremes. The **BOUNDS** button opens a pop-up menu with one row per network and species read (e.g. `EBAS|sconco3`), labelled with the units of its data, where its lower (Min) and upper (Max) bounds are set. These are in the units of the data read: the units of the files for non-GHOST data. By default they are the extreme limits of each species in the species reference (or the GHOST version when reading GHOST data), converted to those units, or the bounds of the configuration file on the first read. They can be revised up or down as the user sees fit, and `nan` leaves a side without a bound. Each row keeps the bounds set for it from one read to the next, unless the units of its data change, when it goes back to its defaults; **RESET** brings every row back to its defaults.

##### COVERAGE

![coverage](uploads/coverage.png)

One major limitation often associated with observations is the amount of gaps between measurements. If these observations are directly compared with typically complete model data, this would impose a significant bias upon the comparison. Filtering by data coverage provides a way to control the temporal robustness of the observations for evaluation. Providentia has multiple such filters available in the pop-up menu opened via the **COVERAGE** button.

See here for more information about data coverage filters: [Data coverage filtering](coverage)

##### PERIOD

![period](uploads/period.png)

The **PERIOD** button opens a pop-up menu that allows for the selection or removal of specific data periods, for example keep daytime data or remove summertime data.

See here for more detailed information: [Period filtering](periods)

##### METADATA

![meta](uploads/meta.png)

The **METADATA** button opens a pop-up menu allows the user to filter stations on the map by a variety of metadata variables. See here for more detailed information: [Metadata filtering](filtering_metadata)

#### Searching for a field

The pop-up menus opened by **QA**, **FLAGS**, **MODELS**, **BOUNDS**, **COVERAGE**, **PERIOD** and **METADATA** each have a search box beside their buttons. Typing in it leaves only the fields matching what has been typed, and emptying it brings the rest back. Case, spaces, underscores and dashes are ignored, so `station name`, `Station_Name` and `stationname` all find the same field, and a small typo will still find what was meant when nothing matches exactly.

Anything already selected or typed into a field stays as it is while searching, whether or not the field is on screen. The **Select All**, **Clear All** and **Select Default** buttons apply to the fields the search has left showing, so they can be used to select a group of fields at once.

The **METADATA** menu searches the fields inside all of its metadata types rather than the type buttons themselves, listing what it finds in a second column beside them. A numeric field is shown there with its min, max and apply controls, so it can be set without opening the page it belongs to, and a text field is shown as the button onto its own page of values.

### Statistics

![providentia](uploads/dashboard_statistics.png)

The **Statistics** section allows for control of how statistics are calculated across the dashboard.

The **Mode** drop-down menu allows for the statistical mode to be selected, fundamentally altering the calculation of statistics 

The **Aggregation** drop-down menu controls how data is aggregated across stations when more than one station is selected.

You can read more details about how the statistics are calculated in [Statistics](Statistics).

### Colocation

![providentia](uploads/dashboard_colocation.png)

When performing evaluations of model data with observations, it is of high importance to ensure you are comparing apples with apples, rather than apples with oranges.

One way that evaluations can often be biased is due to gapped observations being compared with non-gapped model data. This can be resolved by ensuring both observational and model data is equally temporally gapped, called **temporal colocation**

Temporal colocation is used to temporally pair observations and model data, with any missing measurements in either the observational or model array, imposing missing measurements on the other. 

When temporal colocation is active, you will have access to more plot types (scatter, taylor, fairmode-target, and fairmode-statsummary). See here for more information about [plot types](Plot-types-and-options). Additionally model bias statistics will also be available when temporal colocation is active (e.g. r). See here for more information about [available statistics](available_statistics).

Spatial colocation is always active in the dashboard, as the stations selected on the map are the ones shown in the plots of every network and species: when several networks or species are read, only the stations they share are kept (see [colocation](Colocation)). A configuration file with `spatial_colocation = False` is read with it active, with a message. If the networks and species share no station, they are not read, and they need to be read separately.

### Resampling

![providentia](uploads/dashboard_resampling.png)

The resampling section allows the plotted data to be resampled to a coarser temporal resolution (by the mean), e.g. hourly to daily, by clicking on a resolution from the drop-down menu. When a resolution is selected, it updates the plots and statistics across the dashboard.

### Site Selection

![providentia](uploads/dashboard_siteselection.png)

This section gives three options for selecting multiple stations on the map:

- **All**: Selects all the stations that appear on the map.
- **Intersect**: Selects stations that spatially intersect with all model domains that are currently active.
- **Extent**: Selects stations that are within the boundaries of the map currently plotted on screen. 

## Toolbar

Directly under the menu bar, there is a toolbar that gives several useful options: 

![providentia](uploads/dashboard_toolbar.png)

In order from left to right, these are:

- **Export**: Exports the active state of the dashboard. This can be done to save the loaded data (both observations and model data) directly as a NetCDF or Numpy file or to save the current state as a configuration file. For more information about exported data see [Saved file formats](Saved-file-formats).
- **Load**: This can be used to load a configuration file from a previous evaluation session. For instance, those saved using the export button. If there is more than one section or subsection, users will be asked to choose which one they want to load.
- **World view**: Sets the map to the entire world view.
- **Original state**: Returns all plots to their initial states.
- **Undo**: Undos a plot action, i.e. undos a zoom on a plot
- **Redo**: Redos a plot action, i.e. redos a zoom on a plot
- **Zoom**: To zoom in on area, on any plot. Users can also scroll with the mouse wheel to do this progressively while on the map.
- **Pan**: To pan around on any plot.
- **Lasso**: When this is toggled on, by holding down the left mouse button over the map a lasso will appear allowing multiple stations within a closed lasso to be selected. Remember to un-toggle this to go back to normal station selection.
- **Save**: To save a screenshot of all current plots.

## Plot interactivity

### Selecting stations

![providentia](uploads/dashboard_stationselection.png)

Once data has been loaded on the dashboard, by left clicking on a station the map, multiple plots will appear showing data for that station.

Multiple stations can also be selected at once. This can by doing by using the **site selection** menu options or by using the toolbar **lasso** or a third way is to right click on a station while another is selected. By right clicking on an already selected station, it will be unselected.

When multiple stations are selected, data on the plots will reflect an aggregation across all selected stations (controlled via the information set in the **Statistics** section on the menu bar).

### Changing plots

![providentia](uploads/dashboard_plotselection.png)

When at least one station is selected on the map, four other plots will be visible.

Each plot (except the map) can be switched to a different plot, by clicking the drop-down menu in the top left of each plot. A plot can also be deactivated entirely by clicking **None**.

See here for more information about all available [plot types](Plot-types-and-options), and see here for more information about [plot customisation](Plot-customisation).

### Plot settings

Each plot will be accompanied with two buttons in the top right corner of the plot.

The first icon is a save button which allows individual plots to be saved as a figure. 

![providentia](uploads/dashboard_plotmod.png)

The second is a burger menu icon, which after clicking reveals a plot settings menu, where multiple options to interactively customise the plot are revealed (e.g. point size or smoothing for the timeseries).

![providentia](uploads/dashboard_plotoptions.png)

At the bottom of the settings window is a drop-down menu for plot options, where by selecting one or more of these options you can dramatically alter the plot in some way. 

One major plot option to note is **bias**. By selecting **bias** what is plotted is the result of the model - observations (i.e. bias). On the map, rather than selecting **bias** as a plot option, it can be obtained by selecting a secondary dataset. The bias will be calculated by the two active datasets.

On some plots, the plotted statistic can also be altered though the settings menu, e.g. **periodic**. On the **distribution** and **histogram**, the "Station statistic" control switches from the raw concentration distribution to the distribution of a statistic across the selected stations (e.g. each station's correlation), which needs at least 2 stations selected.

See here for more information about all available [plot options](Plot-types-and-options).

#### Map settings

The map's settings menu has an additional three sub-menus, with the following customisation options:

- **Map**: the projection, the colour preset, the land and ocean colours, the map resolution, and whether country borders and gridlines are drawn
- **Points**: automatic point sizing, and the size and opacity of selected and unselected stations when it is turned off
- **Colourbar**: the colourbar limits, the colourmap, whether it is drawn continuously or in sections, and the number of labels and sections

Each of the three has a reset control beside its title, which returns just that panel to the settings Providentia started with.

The colourmap shown is the one the statistic currently being mapped resolves to, and it changes with the statistic. Choosing one here keeps it until the statistic changes, or until the panel is reset.

If gridded data is loaded, the **Forecast grid lead days** drop-down in the settings menu chooses which of the lead days read for the gridded model are averaged in the grid drawn on the map, and the legend shows the gridded square only next to them. When the gridded model is not read with a forecast option, only `1` is offered. When it is not a forecast experiment (its files are not forecast runs), the drop-down is empty and disabled, and the grid is always drawn. After reading, all lead days are checked if the models have changed, otherwise the previous selection is kept. If no lead day is checked, no grid is drawn. The drop-down is empty and disabled when no gridded data is loaded. See [Gridded data](Gridded-data.md).

Changes made here apply for the session only. To change what the dashboard opens with, edit `settings/plot_characteristics.yaml` (see [Plot customisation](Plot-customisation.md)).

### Legend

![providentia](uploads/dashboard_legend.png)

The legend in the upper right of the dashboard displays which data is currently loaded on the dashboard (observations and model names). The legend is interactive, so by clicking on any data type, the respective data for that type will be hidden or shown, on all plots.
