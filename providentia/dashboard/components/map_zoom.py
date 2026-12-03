""" MapZoom: zoom of the map with the mouse wheel """

from ...plotting.engines.matplotlib.plots.map import MapMatplotlib


class MapZoom:
    """
    Zoom of the map with the mouse wheel, centred on the pointer. The canvas
    connects zoom() to its scroll_event, and the connection id it keeps
    (canvas.zoom_map_event) owns matplotlib's widget lock while a zoom draws.
    """

    def __init__(self, canvas_instance):
        """
        Initialise the zoom of the canvas's map

        Parameters
        ----------
        canvas_instance : object
            Canvas instance
        """

        self.canvas_instance = canvas_instance

    def zoom(self, event):
        """
        Handle scroll-wheel zooming on the map axis

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Scroll event providing mouse position, scroll direction, and axis info
        """

        if event.inaxes == self.canvas_instance.plot_axes["map"]:
            # lock canvas drawing if can, else return
            if self.canvas_instance.figure.canvas.widgetlock.locked():
                if not self.canvas_instance.figure.canvas.widgetlock.isowner(
                    self.canvas_instance.zoom_map_event
                ):
                    return None
            else:
                self.canvas_instance.figure.canvas.widgetlock(self.canvas_instance.zoom_map_event)

            # get the current x and y limits
            current_xlim = self.canvas_instance.plot_axes["map"].get_xlim()
            current_ylim = self.canvas_instance.plot_axes["map"].get_ylim()

            # get position of cursor
            xdata = event.xdata
            ydata = event.ydata
            base_scale = self.canvas_instance.plot_characteristics["map"]["base_scale"]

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
                self.canvas_instance.plot_axes["map"].set_xlim(
                    [
                        xdata - (xdata - current_xlim[0]) / scale_factor,
                        xdata + (current_xlim[1] - xdata) / scale_factor,
                    ]
                )
                self.canvas_instance.plot_axes["map"].set_ylim(
                    [
                        ydata - (ydata - current_ylim[0]) / scale_factor,
                        ydata + (current_ylim[1] - ydata) / scale_factor,
                    ]
                )

                # save map extent (in data coords)
                self.canvas_instance.read_instance.map_extent = MapMatplotlib.get_map_extent(self.canvas_instance)

                # re-derive automatic marker size/opacity for the new zoom
                # level (a no-op if automatic sizing is off)
                self.canvas_instance.apply_automatic_marker_style()

                # draw changes
                self.canvas_instance.figure.canvas.draw_idle()

                # update buttons (previous-forward) history
                self.canvas_instance.read_instance.navi_toolbar.push_current()
                self.canvas_instance.read_instance.navi_toolbar.set_history_buttons()

            # unlock canvas drawing
            if self.canvas_instance.figure.canvas.widgetlock.isowner(
                self.canvas_instance.zoom_map_event
            ):
                self.canvas_instance.figure.canvas.widgetlock.release(
                    self.canvas_instance.zoom_map_event
                )

        return None
