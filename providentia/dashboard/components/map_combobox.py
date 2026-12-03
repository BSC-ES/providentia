""" MapCombobox: comboboxes of the map's settings whose items are shown with an icon - colourmaps, projections, and land and ocean colours """

import matplotlib
from PyQt5 import QtCore, QtGui

from providentia.auxiliar import CURRENT_PATH, join
from ...plot_aux import maps
from .combobox import ComboBox


class MapCombobox(ComboBox):
    """
    Combobox of the map's settings whose items are shown with an icon. Each
    subclass makes the icons of its items; filling the combobox is shared.
    """

    def fill(self, labels, icons, icon_size, current):
        """
        Fill the combobox (cleared first) with the labels and their icons, and
        select one.

        Parameters
        ----------
        labels : list of str
            Items, in order
        icons : list of QtGui.QIcon
            Icon of each item
        icon_size : tuple of int
            Width and height of the icons, in pixels
        current : str
            Item to select. Falls back to the first item if it is not one of
            the labels.
        """

        self.clear()
        self.setIconSize(QtCore.QSize(*icon_size))
        for label, icon in zip(labels, icons):
            self.addItem(icon, label)

        # ComboBox is editable, and setCurrentText() sets its internal line edit
        # without syncing the closed-box icon, leaving a stale swatch -
        # setCurrentIndex() goes through the real selection path instead
        target_text = current if current in labels else labels[0]
        self.setCurrentIndex(labels.index(target_text))

        return None


class MapColourmapCombobox(MapCombobox):
    """
    Combobox of the map's colourmap, each colourmap shown with a gradient
    swatch of its actual colours
    """

    def populate(self, current=None):
        """
        Fill the combobox with every valid matplotlib colourmap, each shown with a
        gradient swatch icon of its actual colours.

        Parameters
        ----------
        current : str, optional
            Colourmap name to select initially. Falls back to the first (alpha-
            betically) colourmap if this isn't a valid colourmap name.
        """

        valid_colourmaps = self.get_valid_colourmaps()
        self.fill(
            valid_colourmaps,
            [self.make_icon(name) for name in valid_colourmaps],
            (64, 13),
            current,
        )

        return None

    def select(self, name):
        """
        Select a colourmap in the combobox, already populated by populate(),
        leaving its items alone.

        Rebuilding the list to change the selection means regenerating every
        swatch icon, which is wasted work when only the selection is changing.

        Parameters
        ----------
        name : str
            Colourmap name to select. Ignored if it is not in the combobox.
        """

        index = self.findText(name)
        if index != -1:
            self.setCurrentIndex(index)

        return None

    @staticmethod
    def get_valid_colourmaps():
        """
        Get the names of every colourmap registered with matplotlib.

        The "_r" (reversed) variants are included: reversing carries meaning here,
        as a statistic whose best value is its maximum is drawn with the reverse
        of the colourmap used for one whose best value is its minimum (see
        settings/colourmaps.yaml), so they have to be selectable.

        Qualitative colourmaps are left out - see qualitative_colourmaps in
        settings/internal/maps.yaml.

        Returns
        -------
        list of str
            Sorted colourmap names, valid to pass to matplotlib.colormaps[name]
            or matplotlib.pyplot.get_cmap().
        """

        return sorted(
            name
            for name in matplotlib.colormaps
            if name not in maps["qualitative_colourmaps"]
            and name.removesuffix("_r") not in maps["qualitative_colourmaps"]
        )

    @staticmethod
    def make_icon(name, width=64, height=13):
        """
        Render a small horizontal gradient swatch showing a matplotlib
        colourmap's actual colours, for use as a QComboBox item icon.

        Parameters
        ----------
        name : str
            A valid matplotlib colourmap name (see get_valid_colourmaps()).
        width : int, optional
            Icon width in pixels (default is 64).
        height : int, optional
            Icon height in pixels (default is 13).

        Returns
        -------
        QtGui.QIcon
            Icon showing the colourmap as a rounded gradient swatch.
        """

        cmap = matplotlib.colormaps[name]
        pixmap = QtGui.QPixmap(width, height)
        pixmap.fill(QtCore.Qt.transparent)

        painter = QtGui.QPainter(pixmap)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        gradient = QtGui.QLinearGradient(0, 0, width, 0)
        n_stops = 16
        for stop_ii in range(n_stops):
            fraction = stop_ii / (n_stops - 1)
            r, g, b, a = cmap(fraction)
            gradient.setColorAt(fraction, QtGui.QColor.fromRgbF(r, g, b, a))
        painter.setPen(QtGui.QPen(QtGui.QColor("#C0CBD1"), 1))
        painter.setBrush(QtGui.QBrush(gradient))
        painter.drawRoundedRect(0, 0, width - 1, height - 1, 3, 3)
        painter.end()

        return QtGui.QIcon(pixmap)


class MapProjectionCombobox(MapCombobox):
    """
    Combobox of the map's projection, each projection shown with an icon of
    its world outline
    """

    def populate(self, current, valid_projections):
        """
        Fill the combobox with every valid map projection, each shown with an icon
        of its actual world outline.

        Parameters
        ----------
        current : str
            Projection name to select initially. Falls back to the first
            (alphabetically) projection if this isn't a valid projection name.
        valid_projections : list of str
            Projections of the menu, available_projections in available_inputs.yaml.
        """

        self.fill(
            valid_projections,
            [self.make_icon(name) for name in valid_projections],
            (34, 18),
            current,
        )

        return None

    @staticmethod
    def make_icon(name, width=34, height=18):
        """
        Build a small icon showing a projection's actual world outline (land +
        the projection's own boundary shape - an ellipse for Mollweide, a circle
        for Orthographic, a hexagon for EckertI, etc - pre-rendered with cartopy;
        see providentia/resources/projections/), for use as a QComboBox item
        icon. Unlike MapColourmapCombobox.make_icon()/MapStyleCombobox.make_icon(), there's no
        separate card frame drawn here - the projection's boundary *is* the
        icon's shape, which is the whole point of showing it.

        Parameters
        ----------
        name : str
            A valid projection name (see available_projections in
            available_inputs.yaml).
        width : int, optional
            Icon width in pixels (default is 34).
        height : int, optional
            Icon height in pixels (default is 18).

        Returns
        -------
        QtGui.QIcon
            Icon showing the projection's true outline shape.
        """

        pixmap = QtGui.QPixmap(width, height)
        pixmap.fill(QtCore.Qt.transparent)

        painter = QtGui.QPainter(pixmap)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setRenderHint(QtGui.QPainter.SmoothPixmapTransform)

        PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])
        projection_path = join(
            PROVIDENTIA_ROOT, f"providentia/resources/projections/{name}.png"
        )
        projection_pixmap = QtGui.QPixmap(projection_path)
        if not projection_pixmap.isNull():
            projection_pixmap = projection_pixmap.scaled(
                width,
                height,
                QtCore.Qt.KeepAspectRatio,
                QtCore.Qt.SmoothTransformation,
            )
            x = (width - projection_pixmap.width()) // 2
            y = (height - projection_pixmap.height()) // 2
            painter.drawPixmap(x, y, projection_pixmap)
        painter.end()

        return QtGui.QIcon(pixmap)


class MapStyleCombobox(MapCombobox):
    """
    Combobox of a colour of the map's basemap (land or ocean), each colour
    shown with a flat swatch
    """

    # the colours offered, label and hex code, in the order shown - see
    # land_colours and ocean_colours in settings/internal/maps.yaml
    LAND_COLOUR_OPTIONS = maps["land_colours"]
    OCEAN_COLOUR_OPTIONS = maps["ocean_colours"]

    # ready-made land/ocean/colourmap combinations, chosen so the basemap stays
    # quiet enough for the station colours to carry the information. "Custom" is
    # not a preset - it is what the selector shows once land, ocean or colourmap

    def populate(self, options, current):
        """
        Fill the combobox with a curated set of named colours, each shown with a
        flat swatch icon.

        Parameters
        ----------
        options : dict
            {label: "#RRGGBB"} - e.g. LAND_COLOUR_OPTIONS or OCEAN_COLOUR_OPTIONS.
        current : str
            Hex colour to select initially (matched against options' values, not
            the labels). Falls back to the first option if not a match.
        """

        labels = list(options.keys())
        matches = [label for label, hex_colour in options.items() if hex_colour == current]
        self.fill(
            labels,
            [self.make_icon(hex_colour) for hex_colour in options.values()],
            (34, 13),
            matches[0] if matches else labels[0],
        )

        return None

    @staticmethod
    def make_icon(hex_colour, width=34, height=13):
        """
        Render a small flat colour swatch icon, for use as a QComboBox item icon
        (see MapColourmapCombobox.make_icon()/MapProjectionCombobox.make_icon() for the same idea
        applied to colourmaps and projections).

        Parameters
        ----------
        hex_colour : str
            Colour as a "#RRGGBB" string.
        width : int, optional
            Icon width in pixels (default is 34).
        height : int, optional
            Icon height in pixels (default is 13).

        Returns
        -------
        QtGui.QIcon
            Icon showing the colour as a rounded swatch.
        """

        pixmap = QtGui.QPixmap(width, height)
        pixmap.fill(QtCore.Qt.transparent)

        painter = QtGui.QPainter(pixmap)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setPen(QtGui.QPen(QtGui.QColor("#C0CBD1"), 1))
        painter.setBrush(QtGui.QBrush(QtGui.QColor(hex_colour)))
        painter.drawRoundedRect(0, 0, width - 1, height - 1, 3, 3)
        painter.end()

        return QtGui.QIcon(pixmap)
