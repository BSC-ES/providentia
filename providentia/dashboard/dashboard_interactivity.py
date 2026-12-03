""" Functions that allow interactivity of dashboard plots """

from ..plot_aux import get_map_extent


def zoom_map_func(canvas_instance, event):
    """
    Handle scroll-wheel zooming on the map axis

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    event : matplotlib.backend_bases.MouseEvent
        Scroll event providing mouse position, scroll direction, and axis info
    """

    if event.inaxes == canvas_instance.plot_axes["map"]:
        # lock canvas drawing if can, else return
        if canvas_instance.figure.canvas.widgetlock.locked():
            if not canvas_instance.figure.canvas.widgetlock.isowner(
                canvas_instance.zoom_map_event
            ):
                return None
        else:
            canvas_instance.figure.canvas.widgetlock(canvas_instance.zoom_map_event)

        # get the current x and y limits
        current_xlim = canvas_instance.plot_axes["map"].get_xlim()
        current_ylim = canvas_instance.plot_axes["map"].get_ylim()

        # get position of cursor
        xdata = event.xdata
        ydata = event.ydata
        base_scale = canvas_instance.plot_characteristics["map"]["base_scale"]

        if event.button == "up":
            # deal with zoom in
            scale_factor = base_scale
        elif event.button == "down":
            # deal with zoom out
            scale_factor = 1 / base_scale
        else:
            # exceptions
            scale_factor = 1

        if event.button == "up" or event.button == "down":
            # set new limits
            canvas_instance.plot_axes["map"].set_xlim(
                [
                    xdata - (xdata - current_xlim[0]) / scale_factor,
                    xdata + (current_xlim[1] - xdata) / scale_factor,
                ]
            )
            canvas_instance.plot_axes["map"].set_ylim(
                [
                    ydata - (ydata - current_ylim[0]) / scale_factor,
                    ydata + (current_ylim[1] - ydata) / scale_factor,
                ]
            )

            # save map extent (in data coords)
            canvas_instance.read_instance.map_extent = get_map_extent(canvas_instance)

            # re-derive automatic marker size/opacity for the new zoom
            # level (a no-op if automatic sizing is off)
            canvas_instance.apply_automatic_marker_style()

            # draw changes
            canvas_instance.figure.canvas.draw_idle()

            # update buttons (previous-forward) history
            canvas_instance.read_instance.navi_toolbar.push_current()
            canvas_instance.read_instance.navi_toolbar.set_history_buttons()

        # unlock canvas drawing
        if canvas_instance.figure.canvas.widgetlock.isowner(
            canvas_instance.zoom_map_event
        ):
            canvas_instance.figure.canvas.widgetlock.release(
                canvas_instance.zoom_map_event
            )

    return None
