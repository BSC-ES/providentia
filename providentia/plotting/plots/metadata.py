""" Data of the metadata plot """
import numpy as np
import pandas as pd


class MetadataPlot:
    """Metadata data; the matplotlib metadata class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the MetadataPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

    def get_data(self, networkspeci, plot_characteristics):
        """
        Gets the text of the metadata plot: the selected station (or the number of
        stations), then each metadata variable of plot_characteristics as the median,
        the single value, the number of unique values or the percentage of each,
        with its units. The drawing is done by make_metadata in MetadataMatplotlib.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_characteristics : dict
            Plot characteristics.

        Returns
        -------
        str_to_plot : str
            Text to draw.
        """

        # initialise string to plot on axis
        str_to_plot = ""

        # get number of selected stations
        n_stations = self.plotting.canvas_instance.selected_station_metadata[networkspeci].shape[
            0
        ]

        # set first line of metadata print to be either selected stations or number of stations
        if n_stations == 1:
            var_str_name = "name_one"
            station_references = self.plotting.canvas_instance.selected_station_metadata[
                networkspeci
            ]["station_reference"].flatten()
            station_reference = station_references[
                ~pd.isnull(station_references)
            ].astype(str)[0]
            str_to_plot += "Station: {}".format(station_reference)
        else:
            var_str_name = "name_multiple"
            str_to_plot += "{} Stations".format(n_stations)

        # iterate n vars per line and add spacing
        current_n_vars_per_line = 1

        # set up read for GHOST and non-GHOST data types
        if self.plotting.read_instance.reading_ghost:
            char_var = "ghost_vars"
        else:
            char_var = "non-ghost_vars"

        # iterate through defined variables and add them
        for ghost_var, ghost_var_dict in plot_characteristics[char_var].items():
            # check var str name exists in ghost var dict, if not move to next var
            if var_str_name not in ghost_var_dict:
                continue

            # check if var is in metadata
            if ghost_var not in self.plotting.read_instance.metadata_vars_to_read:
                continue

            # if are on limit of vars allowed per line then break to new line
            if current_n_vars_per_line == plot_characteristics["max_vars_per_row"]:
                str_to_plot += "\n"
                current_n_vars_per_line = 0
            # otherwise, add spacing between variables on line
            else:
                str_to_plot += " " * plot_characteristics["var_spacing"]

            # round decimal places if float
            if "dp" in ghost_var_dict:
                str_to_plot += "{}: {:.{}f}".format(
                    ghost_var_dict[var_str_name],
                    np.nanmedian(
                        self.plotting.canvas_instance.selected_station_metadata[networkspeci][
                            ghost_var
                        ].astype(np.float32)
                    ),
                    ghost_var_dict["dp"],
                )

            # if str then get unique elements or percentage dependent on n uniques
            else:
                # gather all selected station metadata for current meta variable
                all_current_meta = self.plotting.canvas_instance.selected_station_metadata[
                    networkspeci
                ][ghost_var].flatten()
                # remove NaNs
                all_current_meta = all_current_meta[
                    ~pd.isnull(all_current_meta)
                ].astype(str)

                # get counts of all unique metadata elements across selected stations
                unique_meta, meta_counts = np.unique(
                    all_current_meta, return_counts=True
                )
                # get number of unique metadata elements across selected stations
                n_unique_meta = len(unique_meta)

                # 0 unique metadata elements, then must be all NaN, so set as NaN
                if n_unique_meta == 0:
                    str_to_plot += "{}: {}".format(ghost_var_dict[var_str_name], "nan")
                # 1 unique metadata element? then return it
                elif n_unique_meta == 1:
                    str_to_plot += "{}: {}".format(
                        ghost_var_dict[var_str_name], unique_meta[0]
                    )
                # if have > N unique metadata elements, just return count of the elements across the selected stations
                elif n_unique_meta > plot_characteristics["max_uniques"]:
                    str_to_plot += "{}: {} uniques".format(
                        ghost_var_dict[var_str_name], n_unique_meta
                    )
                # otherwise, get percentage of unique metadata elements across selected stations
                else:
                    meta_pc = (100.0 / len(all_current_meta)) * meta_counts
                    meta_pc = ["{:.1f}%".format(meta) for meta in meta_pc]
                    # create string for variable to plot
                    str_to_plot += "{}: {}".format(
                        ghost_var_dict[var_str_name],
                        ", ".join(
                            [
                                ":".join([str(var), pc])
                                for var, pc in zip(unique_meta, meta_pc)
                            ]
                        ),
                    )

            # add units
            if "units" in ghost_var_dict:
                if ghost_var_dict["units"] != "":
                    str_to_plot += " {}".format(ghost_var_dict["units"])

            # iterate current_n_vars_per_line
            current_n_vars_per_line += 1

        return str_to_plot
