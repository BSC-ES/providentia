""" Plot options of the dashboard: applying, undoing and re-applying the options ticked in each plot's settings menu """

import copy

import matplotlib
from PyQt5 import QtCore

from providentia.auxiliar import correct_plot_type_name
from .engines.matplotlib.plot_formatting import harmonise_xy_lims_paradigm
from .engines.matplotlib.plot_options import (
    annotation,
    linear_regression,
    log_axes,
    log_validity,
    smooth,
    threshold,
)
from ..statistics import (
    get_z_statistic_comboboxes,
    get_z_statistic_info,
    get_z_statistic_type,
)
from ..warnings_prv import show_message


def update_plot_option(canvas_instance, event_source):
    """
    Function to handle the update of the plot options

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    event_source : QtWidgets.QWidget
        The plot options combobox that changed
    """

    if not canvas_instance.read_instance.block_MPL_canvas_updates:
        plot_type = event_source.objectName().split("_options")[0]
        plot_type = correct_plot_type_name(plot_type)

        # force Taylor diagram to show bias statistics
        if "taylor" in plot_type:
            z_statistic_sign = "bias"
        # define z_statistic_sign to be absolute (will be overwritten if bias)
        else:
            z_statistic_sign = "absolute"

        # an option is selected or there are options in previous to undo?
        if event_source.currentData() or canvas_instance.previous_plot_options[plot_type]:
            canvas_instance.current_plot_options[plot_type] = copy.deepcopy(
                event_source.currentData()
            )
            orig_plot_options = event_source.currentData(all=True)
            mod_plot_options = copy.deepcopy(orig_plot_options)

            # ensure bias option is handled first (to set z_statistic_sign)
            if "bias" in mod_plot_options:
                mod_plot_options.remove("bias")
                mod_plot_options.insert(0, "bias")

            # disable bias when threshold is active and viceversa
            if (
                ("bias" in canvas_instance.previous_plot_options[plot_type])
                and ("bias" in canvas_instance.current_plot_options[plot_type])
                and ("threshold" in canvas_instance.current_plot_options[plot_type])
            ):
                msg = "Bias will be deactivated to show threshold lines"
                show_message(canvas_instance.read_instance, msg)
                bias_index = orig_plot_options.index("bias")
                update_option_on_combobox(canvas_instance, event_source, bias_index)
                canvas_instance.current_plot_options[plot_type].remove("bias")
            if (
                ("threshold" in canvas_instance.previous_plot_options[plot_type])
                and ("bias" in canvas_instance.current_plot_options[plot_type])
                and ("threshold" in canvas_instance.current_plot_options[plot_type])
                and (len(canvas_instance.read_instance.data_labels) > 1)
            ):
                msg = "Thresholds will be deactivated to show bias plots"
                show_message(canvas_instance.read_instance, msg)
                threshold_index = orig_plot_options.index("threshold")
                update_option_on_combobox(canvas_instance, event_source, threshold_index)
                canvas_instance.current_plot_options[plot_type].remove("threshold")

            # apply smooth/regression if hide data is checked for timeseries
            if "hidedata" in canvas_instance.current_plot_options[plot_type]:
                # get option to check
                if (plot_type == "timeseries") and (
                    "smooth" not in canvas_instance.current_plot_options[plot_type]
                ):
                    canvas_instance.current_plot_options[plot_type].append("smooth")
                    index_to_check = orig_plot_options.index("smooth")
                elif (plot_type == "scatter") and (
                    "regression" not in canvas_instance.current_plot_options[plot_type]
                ):
                    canvas_instance.current_plot_options[plot_type].append("regression")
                    index_to_check = orig_plot_options.index("regression")

                if "index_to_check" in locals():
                    # check option in combobox
                    update_option_on_combobox(
                        canvas_instance,
                        event_source, index_to_check, uncheck=False
                    )

                    # ensure hidedata option is handled second (to show smooth/regression after hiding data)
                    mod_plot_options.remove("hidedata")
                    mod_plot_options.insert(1, "hidedata")

            for option in mod_plot_options:
                # get index to raise errors and uncheck options (in original plot options order)
                index = orig_plot_options.index(option)

                # if any option other than domain is selected
                if (
                    len(
                        [
                            option
                            for option in canvas_instance.current_plot_options[plot_type]
                            if option != "domain"
                        ]
                    )
                    >= 1
                ):
                    # return if do not have selected station_station_data in memory, then no data plotted yet
                    if not hasattr(canvas_instance, "selected_station_data"):
                        msg = "Select at least one station in the plot to apply options."
                        show_message(canvas_instance.read_instance, msg)
                        update_option_on_combobox(canvas_instance, event_source, index)
                        return None

                    # return from function if selected_station_data has not been updated for new species yet
                    if (
                        canvas_instance.read_instance.networkspeci
                        not in canvas_instance.selected_station_data
                    ):
                        return None

                # undo plot options that were selected before but not now
                if (option in canvas_instance.previous_plot_options[plot_type]) and (
                    option not in canvas_instance.current_plot_options[plot_type]
                ):
                    undo = True
                # make plot option if currently selected
                elif option in canvas_instance.current_plot_options[plot_type]:
                    undo = False
                # do nothing if options were never selected
                elif (option not in canvas_instance.previous_plot_options[plot_type]) and (
                    option not in canvas_instance.current_plot_options[plot_type]
                ):
                    continue

                # if plot type not in plot_elements, then return
                if plot_type not in canvas_instance.plot_elements:
                    return None

                # if no selected stations then remove all plot_elements for active plot_options,
                # and then return
                if len(canvas_instance.relative_selected_station_inds) == 0:
                    for active_type in canvas_instance.plot_elements[plot_type]:
                        if active_type != "active":
                            for data_label in canvas_instance.plot_elements[plot_type][
                                active_type
                            ]:
                                for plot_option in canvas_instance.current_plot_options[
                                    plot_type
                                ]:
                                    # do not remove domain even if there are no selected stations
                                    if (
                                        plot_option
                                        in canvas_instance.plot_elements[plot_type][
                                            active_type
                                        ][data_label]
                                    ) and (plot_option != "domain"):
                                        for plot_element in canvas_instance.plot_elements[
                                            plot_type
                                        ][active_type][data_label][plot_option]:
                                            plot_element.remove()
                                        del canvas_instance.plot_elements[plot_type][
                                            active_type
                                        ][data_label][plot_option]
                    # do not skip applying domain to map
                    if (plot_type != "map") and (plot_option != "domain"):
                        return None

                # remove current option elements (both absolute and bias)
                for active_type in canvas_instance.plot_elements[plot_type]:
                    if active_type != "active":
                        for data_label in canvas_instance.plot_elements[plot_type][
                            active_type
                        ]:
                            if (
                                option
                                in canvas_instance.plot_elements[plot_type][active_type][
                                    data_label
                                ]
                            ):
                                for plot_element in canvas_instance.plot_elements[plot_type][
                                    active_type
                                ][data_label][option]:
                                    plot_element.remove()
                                del canvas_instance.plot_elements[plot_type][active_type][
                                    data_label
                                ][option]

                # if option is 'bias', then remove all other current option elements (both absolute and bias)
                if option == "bias":
                    for active_type in canvas_instance.plot_elements[plot_type]:
                        if active_type != "active":
                            for data_label in canvas_instance.plot_elements[plot_type][
                                active_type
                            ]:
                                for plot_option in canvas_instance.current_plot_options[
                                    plot_type
                                ]:
                                    if (
                                        plot_option
                                        in canvas_instance.plot_elements[plot_type][
                                            active_type
                                        ][data_label]
                                    ):
                                        for plot_element in canvas_instance.plot_elements[
                                            plot_type
                                        ][active_type][data_label][plot_option]:
                                            plot_element.remove()
                                        del canvas_instance.plot_elements[plot_type][
                                            active_type
                                        ][data_label][plot_option]

                # options 'logy' and 'logx'
                # only plot if axis has all positive values
                if (option == "logy") or (option == "logx"):
                    if isinstance(canvas_instance.plot_axes[plot_type], dict):
                        for temporal_resolution, sub_ax in canvas_instance.plot_axes[
                            plot_type
                        ].items():
                            log_valid = log_validity(sub_ax, option)
                            if log_valid:
                                log_axes(
                                    sub_ax,
                                    option,
                                    canvas_instance.plot_characteristics[plot_type],
                                    undo=undo,
                                )
                            else:
                                msg = "It is not possible to log the {0}-axis ".format(
                                    option[-1]
                                )
                                msg += "in {0} with negative values.".format(
                                    plot_type
                                )
                                show_message(canvas_instance.read_instance, msg)
                                update_option_on_combobox(canvas_instance, event_source, index)
                                return None
                    else:
                        log_valid = log_validity(canvas_instance.plot_axes[plot_type], option)
                        if log_valid:
                            log_axes(
                                canvas_instance.plot_axes[plot_type],
                                option,
                                canvas_instance.plot_characteristics[plot_type],
                                undo=undo,
                            )
                        else:
                            msg = "It is not possible to log the {0}-axis ".format(
                                option[-1]
                            )
                            msg += "in {0} with negative values.".format(plot_type)
                            show_message(canvas_instance.read_instance, msg)
                            update_option_on_combobox(canvas_instance, event_source, index)
                            return None

                # option 'annotate'
                # only plot if have selected stations (for map annotations)
                elif option == "annotate":
                    if not undo:
                        if isinstance(canvas_instance.plot_axes[plot_type], dict):
                            for (
                                relevant_temporal_resolution,
                                sub_ax,
                            ) in canvas_instance.plot_axes[plot_type].items():
                                if (
                                    relevant_temporal_resolution
                                    in canvas_instance.read_instance.periodic_relevant_temporal_resolutions
                                ):
                                    annotation(
                                        canvas_instance.read_instance,
                                        canvas_instance,
                                        sub_ax,
                                        canvas_instance.get_plot_networkspeci(plot_type),
                                        canvas_instance.read_instance.data_labels,
                                        plot_type,
                                        canvas_instance.plot_characteristics[plot_type],
                                        canvas_instance.current_plot_options[plot_type],
                                        plot_z_statistic_sign=z_statistic_sign,
                                    )
                                    break
                        else:
                            if plot_type == 'heatmap':
                                # clear all previously plotted artists for plot type
                                canvas_instance.plotting.remove_axis_elements(canvas_instance.plot_axes[plot_type], plot_type)
                                
                                # make plot again considering plot option
                                func = getattr(canvas_instance.plotting, "make_heatmap")
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    canvas_instance.read_instance.data_labels,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                    canvas_instance.heatmap_stat.currentText(),
                                )
                            else:
                                # TODO: If we have multiple species, show annotations for all of them
                                annotation(
                                    canvas_instance.read_instance,
                                    canvas_instance,
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    canvas_instance.read_instance.data_labels,
                                    plot_type,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                    plot_z_statistic_sign=z_statistic_sign,
                                )
                    else:
                        if plot_type == 'heatmap':
                            # clear all previously plotted artists for plot type
                            canvas_instance.plotting.remove_axis_elements(canvas_instance.plot_axes[plot_type], plot_type)

                            # make plot again considering plot option
                            func = getattr(canvas_instance.plotting, "make_heatmap")
                            func(
                                canvas_instance.plot_axes[plot_type],
                                canvas_instance.get_plot_networkspeci(plot_type),
                                canvas_instance.read_instance.data_labels,
                                canvas_instance.plot_characteristics[plot_type],
                                canvas_instance.current_plot_options[plot_type],
                                canvas_instance.heatmap_stat.currentText(),
                            )

                # option 'smooth'
                elif option == "smooth":
                    if not undo:
                        # uncheck option in combobox if window is 0
                        if (
                            canvas_instance.plot_characteristics[plot_type]["smooth"]["window"]
                            == 0
                        ):
                            msg = "It is not possible to show the smooth line "
                            msg += "if window is 0, increase it in advance."
                            show_message(canvas_instance.read_instance, msg)
                            update_option_on_combobox(canvas_instance, event_source, index)
                            return None
                        smooth(
                            canvas_instance.read_instance,
                            canvas_instance,
                            canvas_instance.plot_axes[plot_type],
                            canvas_instance.get_plot_networkspeci(plot_type),
                            canvas_instance.read_instance.data_labels,
                            plot_type,
                            canvas_instance.plot_characteristics[plot_type],
                            canvas_instance.current_plot_options[plot_type],
                        )

                # option 'hidedata'
                elif option == "hidedata":
                    # uncheck option in combobox if smooth window is 0
                    if plot_type == "timeseries":
                        if (
                            canvas_instance.plot_characteristics[plot_type]["smooth"]["window"]
                            == 0
                        ):
                            msg = "It is not possible to show the smooth line "
                            msg += "if window is 0, increase it in advance."
                            show_message(canvas_instance.read_instance, msg)
                            update_option_on_combobox(canvas_instance, event_source, index)
                            # Deactivate also smooth
                            smooth_index = orig_plot_options.index("smooth")
                            update_option_on_combobox(
                                canvas_instance,
                                event_source, smooth_index
                            )
                            return None
                    active_type = (
                        "bias"
                        if "bias" in canvas_instance.current_plot_options[plot_type]
                        else "absolute"
                    )
                    for data_label in canvas_instance.plot_elements[plot_type][active_type]:
                        if (
                            "plot"
                            in canvas_instance.plot_elements[plot_type][active_type][
                                data_label
                            ]
                        ):
                            for element in canvas_instance.plot_elements[plot_type][
                                active_type
                            ][data_label]["plot"]:
                                if not undo:
                                    element.set_visible(False)
                                else:
                                    element.set_visible(True)

                # option 'domain'
                elif option == "domain":
                    if not undo:
                        # plot model grid domain edges on map
                        canvas_instance.update_model_domain_edges()
                    else:
                        # remove grid domain polygon if previously plotted
                        canvas_instance.plotting.remove_axis_objects(
                            canvas_instance.plot_axes["map"].patches,
                            types_to_remove=[matplotlib.patches.Polygon],
                        )

                # option 'regression'
                elif option == "regression":
                    if not undo:
                        # uncheck option in combobox if line width is 0
                        if (
                            canvas_instance.plot_characteristics[plot_type]["regression"][
                                "linewidth"
                            ]
                            == 0
                        ):
                            msg = "It is not possible to show the regression line "
                            msg += "if line width is 0, increase it in advance."
                            show_message(canvas_instance.read_instance, msg)
                            update_option_on_combobox(canvas_instance, event_source, index)
                            return None
                        linear_regression(
                            canvas_instance.read_instance,
                            canvas_instance,
                            canvas_instance.plot_axes[plot_type],
                            canvas_instance.get_plot_networkspeci(plot_type),
                            canvas_instance.read_instance.data_labels,
                            plot_type,
                            canvas_instance.plot_characteristics[plot_type],
                            canvas_instance.current_plot_options[plot_type],
                        )

                # option 'gerrity'
                elif option == "gerrity":
                    # clear all previously plotted artists for plot type
                    canvas_instance.plotting.remove_axis_elements(canvas_instance.plot_axes[plot_type], plot_type)

                    # make plot again considering plot option
                    func = getattr(canvas_instance.plotting, "make_contingencytable")
                    func(
                        canvas_instance.plot_axes[plot_type],
                        canvas_instance.get_plot_networkspeci(plot_type),
                        canvas_instance.read_instance.data_labels,
                        canvas_instance.plot_characteristics[plot_type],
                        canvas_instance.current_plot_options[plot_type],
                    )

                # option 'perstation' (Taylor diagram)
                # switches between one aggregated point per model and a
                # per-station cloud, so the whole diagram needs remaking
                elif option == "perstation":
                    # clear all previously plotted artists for plot type
                    canvas_instance.plotting.remove_axis_elements(canvas_instance.plot_axes[plot_type], plot_type)

                    # make plot again considering plot option
                    func = getattr(canvas_instance.plotting, "make_taylor")
                    func(
                        canvas_instance.plot_axes[plot_type],
                        canvas_instance.get_plot_networkspeci(plot_type),
                        canvas_instance.read_instance.data_labels,
                        canvas_instance.plot_characteristics[plot_type],
                        canvas_instance.current_plot_options[plot_type],
                        canvas_instance.plot_characteristics[plot_type]["corr_stat"],
                    )

                # option 'perstation' (Taylor diagram)
                # switches between one aggregated point per model and a
                # per-station cloud, so the whole diagram needs remaking
                elif option == "perstation":
                    # clear all previously plotted artists for plot type
                    canvas_instance.plotting.remove_axis_elements(canvas_instance.plot_axes[plot_type], plot_type)

                    # make plot again considering plot option
                    func = getattr(canvas_instance.plotting, "make_taylor")
                    func(
                        canvas_instance.plot_axes[plot_type],
                        canvas_instance.read_instance.networkspeci,
                        canvas_instance.read_instance.data_labels,
                        canvas_instance.plot_characteristics[plot_type],
                        canvas_instance.current_plot_options[plot_type],
                        canvas_instance.plot_characteristics[plot_type]["corr_stat"],
                    )

                # option 'threshold'
                elif option == "threshold":
                    # meaningless once "Station statistic" is active - refused silently
                    if (
                        (not undo)
                        and (plot_type in ["distribution", "histogram"])
                        and (
                            canvas_instance.plot_characteristics[plot_type].get(
                                "station_statistic"
                            )
                            not in (None, "", "None")
                        )
                    ):
                        update_option_on_combobox(canvas_instance, event_source, index)
                        canvas_instance.current_plot_options[plot_type].remove("threshold")
                        return None

                    if not undo:
                        if isinstance(canvas_instance.plot_axes[plot_type], dict):
                            for (
                                relevant_temporal_resolution,
                                sub_ax,
                            ) in canvas_instance.plot_axes[plot_type].items():
                                if (
                                    relevant_temporal_resolution
                                    in canvas_instance.read_instance.periodic_relevant_temporal_resolutions
                                ):
                                    threshold(
                                        canvas_instance.read_instance,
                                        canvas_instance,
                                        sub_ax,
                                        canvas_instance.get_plot_networkspeci(plot_type),
                                        plot_type,
                                        canvas_instance.plot_characteristics[plot_type],
                                    )
                        else:
                            threshold(
                                canvas_instance.read_instance,
                                canvas_instance,
                                canvas_instance.plot_axes[plot_type],
                                canvas_instance.get_plot_networkspeci(plot_type),
                                plot_type,
                                canvas_instance.plot_characteristics[plot_type],
                            )

                # option 'bias'
                elif option == "bias":
                    # a modbias "Station statistic" has no "bias" of its own - refused silently
                    if (
                        (plot_type in ["distribution", "histogram"])
                        and (
                            canvas_instance.plot_characteristics[plot_type].get(
                                "station_statistic"
                            )
                            in canvas_instance.read_instance.modbias_stats
                        )
                    ):
                        update_option_on_combobox(canvas_instance, event_source, index)
                        canvas_instance.current_plot_options[plot_type].remove("bias")
                        return None

                    # firstly if just 1 data label then cannot make bias plot
                    if len(canvas_instance.read_instance.data_labels) == 1:
                        msg = "It is not possible to make a bias plot with just observations loaded."
                        show_message(canvas_instance.read_instance, msg)
                        update_option_on_combobox(canvas_instance, event_source, index)
                        canvas_instance.plot_elements[plot_type]["active"] = "absolute"
                        canvas_instance.current_plot_options[plot_type].remove("bias")

                        # create other active plot option elements for now absolute plot (if do not already exist)
                        redraw_active_options(
                            canvas_instance,
                            canvas_instance.read_instance.data_labels,
                            plot_type,
                            "absolute",
                            canvas_instance.current_plot_options[plot_type],
                            z_statistic_sign=z_statistic_sign,
                        )
                        return None

                    # if bias option is enabled then first check if bias elements stored
                    elif not undo:
                        # update active (bias)
                        canvas_instance.plot_elements[plot_type]["active"] = "bias"

                        # handle some special case for periodic plot
                        if plot_type == "periodic":
                            # get currently selected periodic statistic name
                            base_zstat = canvas_instance.periodic_stat.currentText()
                            zstat = get_z_statistic_comboboxes(
                                base_zstat, bias=True
                            )

                            # get zstat information
                            (
                                zstat,
                                base_zstat,
                                z_statistic_type,
                                z_statistic_sign,
                                z_statistic_period,
                            ) = get_z_statistic_info(zstat=zstat)

                            # if get_z_statistic_type == 'modbias' then return as bias already plotted
                            if z_statistic_type == "modbias":
                                update_option_on_combobox(canvas_instance, event_source, index)
                                canvas_instance.plot_elements[plot_type]["active"] = "absolute"
                                canvas_instance.current_plot_options[
                                    plot_type
                                ] = copy.deepcopy(
                                    canvas_instance.previous_plot_options[plot_type]
                                )
                                return None

                        if plot_type == "timeseries":
                            # get currently selected chunk statistic and resolution name
                            chunk_stat = canvas_instance.timeseries_chunk_stat.currentText()
                            chunk_resolution = (
                                canvas_instance.timeseries_chunk_resolution.currentText()
                            )

                            # if get_z_statistic_type == 'modbias' then return as bias already plotted
                            z_statistic_type = get_z_statistic_type(chunk_stat)
                            if z_statistic_type == "modbias":
                                # chunk timeseries is active?
                                if (chunk_stat != "None") and (
                                    chunk_resolution != "None"
                                ):
                                    update_option_on_combobox(
                                        canvas_instance,
                                        event_source, index
                                    )
                                    canvas_instance.plot_elements[plot_type][
                                        "active"
                                    ] = "absolute"
                                    canvas_instance.current_plot_options[
                                        plot_type
                                    ] = copy.deepcopy(
                                        canvas_instance.previous_plot_options[plot_type]
                                    )
                                    return None

                        # iterate through valid data labels
                        bias_labels_to_plot = []
                        for data_label in canvas_instance.read_instance.data_labels + ["ALL"]:
                            # hide absolute plot elements
                            if (
                                data_label
                                in canvas_instance.plot_elements[plot_type]["absolute"]
                            ):
                                for element_type in canvas_instance.plot_elements[plot_type][
                                    "absolute"
                                ][data_label]:
                                    for element in canvas_instance.plot_elements[plot_type][
                                        "absolute"
                                    ][data_label][element_type]:
                                        element.set_visible(False)

                            # if have bias elements pre-stored then simply show bias elements (if data label on legend is active)
                            if "bias" in canvas_instance.plot_elements[plot_type]:
                                if (
                                    data_label
                                    in canvas_instance.plot_elements[plot_type]["bias"]
                                ):
                                    if (
                                        data_label
                                        in canvas_instance.plot_elements["data_labels_active"]
                                    ) or (data_label == "ALL"):
                                        for element_type in canvas_instance.plot_elements[
                                            plot_type
                                        ]["bias"][data_label]:
                                            for element in canvas_instance.plot_elements[
                                                plot_type
                                            ]["bias"][data_label][element_type]:
                                                element.set_visible(True)
                                else:
                                    if plot_type == "statsummary":
                                        if (
                                            data_label
                                            == canvas_instance.read_instance.observations_data_label
                                        ):
                                            bias_labels_to_plot.append(data_label)
                                    else:
                                        if data_label not in [
                                            canvas_instance.read_instance.observations_data_label,
                                            "ALL",
                                        ]:
                                            bias_labels_to_plot.append(data_label)
                            else:
                                if plot_type == "statsummary":
                                    if (
                                        data_label
                                        == canvas_instance.read_instance.observations_data_label
                                    ):
                                        bias_labels_to_plot.append(data_label)
                                else:
                                    if data_label not in [
                                        canvas_instance.read_instance.observations_data_label,
                                        "ALL",
                                    ]:
                                        bias_labels_to_plot.append(data_label)

                        # if do not already have bias elements, then make them (tracking plot elements also)
                        if bias_labels_to_plot:
                            # get plotting function for specific plot
                            if plot_type == "statsummary":
                                func = getattr(canvas_instance.plotting, "make_table")
                            elif plot_type in [
                                "fairmode-target",
                                "fairmode-statsummary",
                            ]:
                                func = getattr(
                                    canvas_instance.plotting,
                                    "make_{}".format(plot_type.replace("-", "_")),
                                )
                            else:
                                func = getattr(
                                    canvas_instance.plotting,
                                    "make_{}".format(plot_type.split("-")[0]),
                                )

                            # call function to update plot
                            # periodic plot
                            if plot_type == "periodic":
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    bias_labels_to_plot,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                    zstat=zstat,
                                )
                            # make table / statsummary plot
                            elif plot_type in ['statsummary', 'table']:
                                if plot_type == 'statsummary':
                                    statsummary = True
                                    relevant_zstats = canvas_instance.active_statsummary_stats["modbias"]
                                else:
                                    statsummary = False
                                    # TODO: Get bias stat if bias in plot options
                                    relevant_zstats = [canvas_instance.table_stat.currentText()]
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    canvas_instance.read_instance.data_labels,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                    zstats=relevant_zstats,
                                    statsummary=statsummary,
                                )
                            # make heatmap plot
                            elif plot_type == "heatmap":
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    bias_labels_to_plot,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                    canvas_instance.heatmap_stat.currentText(),
                                )
                            # other plots
                            else:
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    bias_labels_to_plot,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                )

                        # create other active plot option elements for bias plot (if do not already exist)
                        redraw_active_options(
                            canvas_instance,
                            canvas_instance.read_instance.data_labels,
                            plot_type,
                            "bias",
                            canvas_instance.current_plot_options[plot_type],
                            z_statistic_sign=z_statistic_sign,
                        )

                    # if bias option is not enabled then hide bias plot elements and show absolute plots again
                    else:
                        # update active (absolute)
                        canvas_instance.plot_elements[plot_type]["active"] = "absolute"

                        # handle some special case for periodic plot
                        if plot_type == "periodic":
                            # get currently selected periodic statistic name
                            base_zstat = canvas_instance.periodic_stat.currentText()
                            zstat = get_z_statistic_comboboxes(
                                base_zstat, bias=False
                            )

                            # get zstat information
                            (
                                zstat,
                                base_zstat,
                                z_statistic_type,
                                z_statistic_sign,
                                z_statistic_period,
                            ) = get_z_statistic_info(zstat=zstat)

                        # iterate through valid data labels
                        absolute_labels_to_plot = []
                        for data_label in list(canvas_instance.read_instance.data_labels) + [
                            "ALL"
                        ]:
                            # hide bias plot elements
                            if "bias" in canvas_instance.plot_elements[plot_type]:
                                if (
                                    data_label
                                    in canvas_instance.plot_elements[plot_type]["bias"]
                                ):
                                    for element_type in canvas_instance.plot_elements[
                                        plot_type
                                    ]["bias"][data_label]:
                                        for element in canvas_instance.plot_elements[
                                            plot_type
                                        ]["bias"][data_label][element_type]:
                                            element.set_visible(False)

                            # show absolute plot elements (if data label on legend is active)
                            if (
                                data_label
                                in canvas_instance.plot_elements[plot_type]["absolute"]
                            ):
                                if (
                                    data_label
                                    in canvas_instance.plot_elements["data_labels_active"]
                                ) or (data_label == "ALL"):
                                    for element_type in canvas_instance.plot_elements[
                                        plot_type
                                    ]["absolute"][data_label]:
                                        for element in canvas_instance.plot_elements[
                                            plot_type
                                        ]["absolute"][data_label][element_type]:
                                            element.set_visible(True)
                            else:
                                if plot_type == "statsummary":
                                    if (
                                        data_label
                                        == canvas_instance.read_instance.observations_data_label
                                    ):
                                        absolute_labels_to_plot.append(data_label)
                                else:
                                    if data_label != "ALL":
                                        absolute_labels_to_plot.append(data_label)

                        # if do not already have absolute elements, then make them (tracking plot elements also)
                        if absolute_labels_to_plot:
                            # get plotting function for specific plot
                            if plot_type == "statsummary":
                                func = getattr(canvas_instance.plotting, "make_table")
                            elif plot_type in [
                                "fairmode-target",
                                "fairmode-statsummary",
                            ]:
                                func = getattr(
                                    canvas_instance.plotting,
                                    "make_{}".format(plot_type.replace("-", "_")),
                                )
                            else:
                                func = getattr(
                                    canvas_instance.plotting,
                                    "make_{}".format(plot_type.split("-")[0]),
                                )

                            # call function to update plot
                            # periodic plot
                            if plot_type == "periodic":
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    absolute_labels_to_plot,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                    zstat=zstat,
                                )
                            # make table / statsummary plot
                            elif plot_type in ['statsummary', 'table']:
                                if plot_type == 'statsummary':
                                    statsummary = True
                                    relevant_zstats = canvas_instance.active_statsummary_stats["basic"]
                                else:
                                    statsummary = False
                                    # TODO: Get bias stat if bias in plot options
                                    relevant_zstats = [canvas_instance.table_stat.currentText()]
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    canvas_instance.read_instance.data_labels,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                    zstats=relevant_zstats,
                                    statsummary=statsummary,
                                )
                            # make heatmap plot
                            elif plot_type == "heatmap":
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    absolute_labels_to_plot,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                    canvas_instance.heatmap_stat.currentText(),
                                )
                            # other plots
                            else:
                                func(
                                    canvas_instance.plot_axes[plot_type],
                                    canvas_instance.get_plot_networkspeci(plot_type),
                                    absolute_labels_to_plot,
                                    canvas_instance.plot_characteristics[plot_type],
                                    canvas_instance.current_plot_options[plot_type],
                                )

                        # create other active plot option elements for absolute plot (if do not already exist)
                        redraw_active_options(
                            canvas_instance,
                            canvas_instance.read_instance.data_labels,
                            plot_type,
                            "absolute",
                            canvas_instance.current_plot_options[plot_type],
                            z_statistic_sign=z_statistic_sign,
                        )

                # check stats for the selected periodic cycle
                if plot_type in ["statsummary"]:
                    canvas_instance.read_instance.block_config_bar_handling_updates = True
                    canvas_instance.check_statsummary_stats()
                    canvas_instance.read_instance.block_config_bar_handling_updates = False

                # reset axes limits (harmonising across subplots for periodic plots)
                if plot_type not in ["map", "taylor", "fairmode-statsummary", "heatmap"]:
                    if plot_type == "scatter":
                        harmonise_xy_lims_paradigm(
                            canvas_instance.read_instance,
                            canvas_instance,
                            canvas_instance.plot_axes[plot_type],
                            plot_type,
                            canvas_instance.plot_characteristics[plot_type],
                            canvas_instance.current_plot_options[plot_type],
                            relim=True,
                        )
                    else:
                        harmonise_xy_lims_paradigm(
                            canvas_instance.read_instance,
                            canvas_instance,
                            canvas_instance.plot_axes[plot_type],
                            plot_type,
                            canvas_instance.plot_characteristics[plot_type],
                            canvas_instance.current_plot_options[plot_type],
                            relim=True,
                            autoscale=True,
                        )

            # save current plot options as previous
            canvas_instance.previous_plot_options[plot_type] = canvas_instance.current_plot_options[
                plot_type
            ]

            # draw changes
            canvas_instance.figure.canvas.draw_idle()

    return None


def update_plot_options(canvas_instance, plot_types):
    """
    Uncheck checked boxes in plot configuration options under menus and
    reapply check with new data. This can be done for all currently active plot types,
    or just one specific type

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    plot_type : str
        Plot type
    """

    if not isinstance(plot_types, list):
        plot_types = [plot_types]

    for plot_type in plot_types:
        all_plot_options = canvas_instance.plot_characteristics[plot_type]["plot_options"]
        checked_options = canvas_instance.current_plot_options[plot_type]
        # There are certain plots ('heatmap', 'statsummary', 'boxplot', 'table') 
        # that have multispecies in current_plot_options because the plot option has been forced 
        # in the functions to create each plot inside the Plotting object (e.g. make_heatmap)
        # so that when we have multiple species read into memory we always show multispecies plots.
        # However, these plots do not have multispecies as an option in the burger menus
        # and we do not need to check or uncheck them in the dropdown menus
        if plot_type in ['heatmap', 'statsummary', 'boxplot', 'table']:
            if 'multispecies' in checked_options:
                checked_options.remove('multispecies')
        plot_type = correct_plot_type_name(plot_type)
        cb_options = getattr(canvas_instance, plot_type + "_options")

        if plot_type == "contingencytable":
            # if more than one station is selected, select gerrity as it is already showing
            n_stations = canvas_instance.selected_station_data[
                canvas_instance.read_instance.networkspeci
            ]["per_station"].shape[1]

        # uncheck all options
        for option in all_plot_options:
            index = all_plot_options.index(option)
            if plot_type == "contingencytable" and n_stations > 1:
                state = QtCore.Qt.Checked
            else:
                state = QtCore.Qt.Unchecked
            canvas_instance.read_instance.block_MPL_canvas_updates = True
            cb_options.model().item(index).setCheckState(state)
            canvas_instance.read_instance.block_MPL_canvas_updates = False

        # check selected options
        for checked_option_ii, checked_option in enumerate(checked_options):
            index = all_plot_options.index(checked_option)
            if checked_option_ii < (len(checked_options) - 1):
                canvas_instance.read_instance.block_MPL_canvas_updates = True
                cb_options.model().item(index).setCheckState(QtCore.Qt.Checked)
                canvas_instance.read_instance.block_MPL_canvas_updates = False
            else:
                cb_options.model().item(index).setCheckState(QtCore.Qt.Checked)

    return None


def redraw_active_options(canvas_instance, data_labels, plot_type, active, plot_options, z_statistic_sign="absolute"
):
    """
    Redraw active plot option elements when moving between absolute and bias plots,
    if do not already exist

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    data_labels : list
        Data labels
    plot_type : str
        Plot type
    active : str
        'bias' if bias is active, else 'absolute'
    plot_options : list
        Plot options
    z_statistic_sign : str
        Statistic sign
    """

    # if 'bias' is active, remove observations data label from data labels
    data_labels_alt = copy.deepcopy(data_labels)
    if active == "bias":
        data_labels_alt.remove(canvas_instance.read_instance.observations_data_label)

    # iterate through plot_options
    for plot_option in plot_options:
        if plot_option == "annotate":
            if isinstance(canvas_instance.plot_axes[plot_type], dict):
                for relevant_temporal_resolution, sub_ax in canvas_instance.plot_axes[
                    plot_type
                ].items():
                    if (
                        relevant_temporal_resolution
                        in canvas_instance.read_instance.periodic_relevant_temporal_resolutions
                    ):
                        annotation(
                            canvas_instance.read_instance,
                            canvas_instance,
                            sub_ax,
                            canvas_instance.get_plot_networkspeci(plot_type),
                            data_labels,
                            plot_type,
                            canvas_instance.plot_characteristics[plot_type],
                            plot_options,
                            plot_z_statistic_sign=z_statistic_sign,
                        )
                        break
            else:
                if plot_type == 'heatmap':
                    # clear all previously plotted artists for plot type
                    canvas_instance.plotting.remove_axis_elements(canvas_instance.plot_axes[plot_type], plot_type)
                    
                    # make plot again considering plot option
                    func = getattr(canvas_instance.plotting, "make_heatmap")
                    func(
                        canvas_instance.plot_axes[plot_type],
                        canvas_instance.get_plot_networkspeci(plot_type),
                        canvas_instance.read_instance.data_labels,
                        canvas_instance.plot_characteristics[plot_type],
                        canvas_instance.current_plot_options[plot_type],
                        canvas_instance.heatmap_stat.currentText(),
                    )
                else:
                    annotation(
                        canvas_instance.read_instance,
                        canvas_instance,
                        canvas_instance.plot_axes[plot_type],
                        canvas_instance.get_plot_networkspeci(plot_type),
                        data_labels,
                        plot_type,
                        canvas_instance.plot_characteristics[plot_type],
                        plot_options,
                        plot_z_statistic_sign=z_statistic_sign,
                    )

        elif plot_option == "smooth":
            smooth(
                canvas_instance.read_instance,
                canvas_instance,
                canvas_instance.plot_axes[plot_type],
                canvas_instance.get_plot_networkspeci(plot_type),
                data_labels_alt,
                plot_type,
                canvas_instance.plot_characteristics[plot_type],
                plot_options,
            )

        elif plot_option == "threshold":
            if isinstance(canvas_instance.plot_axes[plot_type], dict):
                for relevant_temporal_resolution, sub_ax in canvas_instance.plot_axes[
                    plot_type
                ].items():
                    if (
                        relevant_temporal_resolution
                        in canvas_instance.read_instance.periodic_relevant_temporal_resolutions
                    ):
                        threshold(
                            canvas_instance.read_instance,
                            canvas_instance,
                            sub_ax,
                            canvas_instance.get_plot_networkspeci(plot_type),
                            plot_type,
                            canvas_instance.plot_characteristics[plot_type],
                        )
            else:
                threshold(
                    canvas_instance.read_instance,
                    canvas_instance,
                    canvas_instance.plot_axes[plot_type],
                    canvas_instance.get_plot_networkspeci(plot_type),
                    plot_type,
                    canvas_instance.plot_characteristics[plot_type],
                )

        elif plot_option == "regression":
            linear_regression(
                canvas_instance.read_instance,
                canvas_instance,
                canvas_instance.plot_axes[plot_type],
                canvas_instance.get_plot_networkspeci(plot_type),
                data_labels_alt,
                plot_type,
                canvas_instance.plot_characteristics[plot_type],
                plot_options,
            )


def update_option_on_combobox(canvas_instance, event_source, index, uncheck=True):
    """
    Check or uncheck option in combobox dropdown

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    event_source : object
        Event source
    index : int
        Index
    uncheck : bool
        Check or uncheck combobox
    """

    canvas_instance.read_instance.block_MPL_canvas_updates = True
    if uncheck:
        event_source.model().item(index).setCheckState(QtCore.Qt.Unchecked)
    else:
        event_source.model().item(index).setCheckState(QtCore.Qt.Checked)
    canvas_instance.read_instance.block_MPL_canvas_updates = False

    return None


def _sync_station_statistic_incompatible_options(canvas_instance, plot_type, station_statistic):
    """
    "bias" and "threshold" don't make sense with every "Station
    statistic" choice, the same way periodic already refuses to combine
    "bias" with a stat that is already model-bias: "bias" has nothing
    left to diff a model-vs-observations statistic (e.g. MB, r) against,
    and "threshold" (concentration limit lines) has no meaning once the
    axis is a statistic's own values rather than a concentration at all.

    Rather than only rejecting a click made while incompatible (see the
    "bias"/"threshold" handling in update_plot_option()), an option
    already checked is suspended - unchecked, but remembered - the
    moment "Station statistic" switches to something incompatible with
    it, and restored automatically the moment it switches back to
    something compatible again, so a preference set before switching is
    not simply lost.

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    plot_type : str
        "distribution" or "histogram".
    station_statistic : str
        The statistic now actually active (already resolved by any
        feasibility fallback - see _resolve_station_statistic()).
    """

    combo = getattr(canvas_instance, "{}_options".format(plot_type))
    all_options = canvas_instance.plot_characteristics[plot_type]["plot_options"]

    if not hasattr(canvas_instance, "_station_statistic_suspended_options"):
        canvas_instance._station_statistic_suspended_options = {}
    suspended = canvas_instance._station_statistic_suspended_options.setdefault(
        plot_type, set()
    )

    station_stat_active = station_statistic not in (None, "", "None")
    is_modbias = station_statistic in canvas_instance.read_instance.modbias_stats

    incompatible_now = set()
    if is_modbias:
        incompatible_now.add("bias")
    if station_stat_active:
        incompatible_now.add("threshold")

    for option in ("bias", "threshold"):
        if option not in all_options:
            continue
        index = all_options.index(option)
        currently_checked = option in canvas_instance.current_plot_options[plot_type]

        if (option in incompatible_now) and currently_checked:
            # suspend: uncheck it, but remember it was on
            update_option_on_combobox(canvas_instance, combo, index, uncheck=True)
            canvas_instance.current_plot_options[plot_type].remove(option)
            suspended.add(option)
        elif (option not in incompatible_now) and (option in suspended):
            # restore: check it again, now that it is compatible
            update_option_on_combobox(canvas_instance, combo, index, uncheck=False)
            canvas_instance.current_plot_options[plot_type].append(option)
            suspended.discard(option)

    # set "active" explicitly - the suspend/restore above bypassed the
    # "bias" checkbox's own handler, which normally keeps it in step
    if plot_type in canvas_instance.plot_elements:
        canvas_instance.plot_elements[plot_type]["active"] = (
            "bias" if "bias" in canvas_instance.current_plot_options[plot_type] else "absolute"
        )

    return None
