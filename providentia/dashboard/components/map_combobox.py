""" MapCombobox: comboboxes of the map's settings whose items are shown with an icon - colourmaps, projections, and land and ocean colours """

import matplotlib
from PyQt5 import QtCore, QtGui

from providentia.auxiliar import (
    COLOUR_PRESET_CUSTOM,
    CURRENT_PATH,
    get_colour_presets,
    get_map_colours,
    join,
)
from ...plotting.plot_aux import maps
from ...statistics import (
    get_colourmap_role,
    get_z_statistic_comboboxes,
    resolve_colourmap,
)
from .combobox import ComboBox


class MapCombobox(ComboBox):
    """
    Combobox of the map's settings whose items are shown with an icon. Each
    subclass makes the icons of its items; filling the combobox is shared.
    Each also handles its own changes, called from the canvas's handler named
    in canvas_menus.yaml.
    """

    def __init__(self, canvas_instance):
        """
        Initialise the combobox, a child of the canvas

        Parameters
        ----------
        canvas_instance : object
            Canvas instance
        """

        super().__init__(canvas_instance)
        self.canvas_instance = canvas_instance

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

    def handle_update(self):
        """
        Function which handles update of the map colourbar's colourmap upon
        interaction with this combobox
        """

        if not self.canvas_instance.read_instance.block_config_bar_handling_updates:
            self.canvas_instance.read_instance.busy_cursor.set("handle_map_colourmap_update")
            QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            self.canvas_instance.read_instance.block_config_bar_handling_updates = True

            self.canvas_instance.read_instance.map_colourmap_override = self.currentText()
            self.canvas_instance.map_colour_preset.sync()

            # update plotted map z statistic (re-generates the colourbar too)
            if not self.canvas_instance.read_instance.block_MPL_canvas_updates:
                self.canvas_instance.update_map()

            # allow handling updates to the configuration bar again
            self.canvas_instance.read_instance.block_config_bar_handling_updates = False

            # restore mouse cursor to normal
            self.canvas_instance.read_instance.busy_cursor.unset("handle_map_colourmap_update")

        return None

    def sync(self):
        """
        Function which points the colourmap selector at the colourmap the
        current statistic actually resolves to, so the box always reports what
        is on screen.

        The colourmap a statistic gets depends on what it measures - an error
        that is never negative reads differently to a signed bias - so it is
        resolved per statistic rather than held fixed. Only an explicit choice
        in the selector overrides it, and that is cleared whenever the
        statistic changes, same as the colourbar limits.
        """

        resolved = getattr(self.canvas_instance.read_instance, "map_colourmap_override", None)
        if not resolved and not self.canvas_instance.map_z_stat.currentText():
            # nothing plotted yet, so there is no statistic to resolve against
            return None

        if not resolved:
            # compose the statistic exactly as update_map() does:
            # with a second dataset selected the map shows the bias form, which
            # needs a different colourmap to the absolute one of the same name
            zstat = get_z_statistic_comboboxes(
                self.canvas_instance.map_z_stat.currentText(),
                bias=self.canvas_instance.map_z2.currentText() != "",
            )
            resolved = resolve_colourmap(
                self.canvas_instance.read_instance,
                zstat,
                self.canvas_instance.plot_characteristics_templates["map"],
                self.canvas_instance.read_instance.networkspeci.split("|")[-1],
            )

        if resolved:
            # showing the resolved colourmap must not read as choosing it, so
            # the settings guard is held while it is set - not blockSignals(),
            # which on this editable combobox also stops Qt updating the line
            # edit the closed box actually displays, leaving the old name on
            # screen (see dashboard/components/combobox.py). Restored to what
            # it was rather than cleared, as callers already hold it
            previous = self.canvas_instance.read_instance.block_config_bar_handling_updates
            self.canvas_instance.read_instance.block_config_bar_handling_updates = True
            self.select(resolved)
            self.canvas_instance.read_instance.block_config_bar_handling_updates = previous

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

    def handle_update(self):
        """
        Function which handles update of the map's projection upon
        interaction with this combobox
        """

        if not self.canvas_instance.read_instance.block_config_bar_handling_updates:
            self.canvas_instance.read_instance.busy_cursor.set("handle_map_projection_update")
            QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            self.canvas_instance.read_instance.block_config_bar_handling_updates = True

            if not self.canvas_instance.read_instance.block_MPL_canvas_updates:
                self.canvas_instance.rebuild_map_axes(self.currentText())

            self.canvas_instance.read_instance.block_config_bar_handling_updates = False

            self.canvas_instance.read_instance.busy_cursor.unset("handle_map_projection_update")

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

    def populate(self, options, current, polygon):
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
        polygon : str
            The polygon of the map's plot characteristics this combobox sets,
            "land_polygon" or "ocean_polygon"
        """

        # kept for handle_update()
        self.options = options
        self.polygon = polygon

        labels = list(options.keys())
        matches = [label for label, hex_colour in options.items() if hex_colour == current]
        self.fill(
            labels,
            [self.make_icon(hex_colour) for hex_colour in options.values()],
            (34, 13),
            matches[0] if matches else labels[0],
        )

        return None

    def handle_update(self):
        """
        Function which handles update of the map's land or ocean colour (the
        polygon this combobox sets) upon interaction with this combobox
        """

        if not self.canvas_instance.read_instance.block_config_bar_handling_updates:
            self.canvas_instance.read_instance.busy_cursor.set("handle_map_style_update")
            QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            self.canvas_instance.read_instance.block_config_bar_handling_updates = True

            selected_label = self.currentText()
            self.canvas_instance.plot_characteristics_templates["map"][self.polygon][
                "facecolor"
            ] = self.options[selected_label]
            self.canvas_instance.map_colour_preset.sync()
            if not self.canvas_instance.read_instance.block_MPL_canvas_updates:
                self.canvas_instance.refresh_map_features()
                # borders and gridlines both take their colour from the
                # basemap's brightness (see map_feature_ink()), so a
                # land/ocean/resolution change has to redraw the
                # gridlines as well or they keep the old contrast
                self.canvas_instance.refresh_map_gridlines()

            self.canvas_instance.read_instance.block_config_bar_handling_updates = False

            self.canvas_instance.read_instance.busy_cursor.unset("handle_map_style_update")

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


class MapColourPresetCombobox(MapCombobox):
    """
    Combobox of the map's colour preset: a ready-made land/ocean/colourmap
    combination, or "Custom" when what is on screen matches none. Its items
    have no icon, so it does not use fill().
    """

    def populate(self):
        """
        Fill the combobox with the colour presets (see settings/colourmaps.yaml)
        and "Custom"
        """

        self.addItems(list(get_colour_presets()) + [COLOUR_PRESET_CUSTOM])

        return None

    def handle_update(self):
        """
        Function which applies a ready-made land/ocean/colourmap
        combination (see settings/colourmaps.yaml) upon interaction with the map
        colour preset combobox - one selection instead of setting the
        three individually.

        Selecting "Custom" does nothing: it isn't a preset, it's what the
        box falls back to showing once any of the three has been changed
        on its own, so the selector never claims a preset that no longer
        matches what's on screen (see sync()).
        """

        if not self.canvas_instance.read_instance.block_config_bar_handling_updates:
            preset_name = self.currentText()
            preset = get_colour_presets().get(preset_name)
            if preset is None:
                return None

            self.canvas_instance.read_instance.busy_cursor.set("handle_map_colour_preset_update")
            # see MapColourmapScaleCombobox.handle_update() for why this is here
            QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            # held across all three controls, so their own handlers no-op
            # and the map is redrawn once at the end rather than per control
            self.canvas_instance.read_instance.block_config_bar_handling_updates = True

            map_template = self.canvas_instance.plot_characteristics_templates["map"]
            self.set_preset(preset_name)
            map_template["land_polygon"]["facecolor"] = preset["land"]
            map_template["ocean_polygon"]["facecolor"] = preset["ocean"]
            self.canvas_instance.map_land_colour.populate(
                MapStyleCombobox.LAND_COLOUR_OPTIONS,
                current=preset["land"],
                polygon="land_polygon",
            )
            self.canvas_instance.map_ocean_colour.populate(
                MapStyleCombobox.OCEAN_COLOUR_OPTIONS,
                current=preset["ocean"],
                polygon="ocean_polygon",
            )
            # a preset gives a colourmap per statistic type rather than one
            # colourmap, so clear any explicit choice and let the statistic's
            # own role pick from the preset
            self.canvas_instance.read_instance.map_colourmap_override = None
            self.canvas_instance.map_colourmap.sync()

            if not self.canvas_instance.read_instance.block_MPL_canvas_updates:
                # the colourmap change goes through the z statistic
                # redraw, which rebuilds the colourbar; the land/ocean
                # colours are cartopy features and need their own refresh
                self.canvas_instance.refresh_map_features()
                self.canvas_instance.refresh_map_gridlines()
                self.canvas_instance.update_map()

            self.canvas_instance.read_instance.block_config_bar_handling_updates = False

            self.canvas_instance.read_instance.busy_cursor.unset("handle_map_colour_preset_update")

        return None

    def set_preset(self, preset_name):
        """
        Function which records the active map colour preset.

        Written to the map's plot characteristics as well as the template it
        was copied from: the two are separate dicts (see Plotting.make_plot(),
        which deep copies the template once), and the colourbar resolves its
        colourmap from the copy while the basemap features are drawn from the
        template.

        Parameters
        ----------
        preset_name : str
            Name of the preset, or an empty string for a custom combination
        """

        self.canvas_instance.plot_characteristics_templates["map"]["colour_preset"] = preset_name
        if "map" in self.canvas_instance.plot_characteristics:
            self.canvas_instance.plot_characteristics["map"]["colour_preset"] = preset_name

        return None

    def sync(self):
        """
        Function which points the colour preset selector at whichever preset
        the current land and ocean colours match, or at "Custom" when they
        match none of them.

        Called after either colour changes individually, so the box stops
        naming a preset the moment the basemap stops being that preset. The
        colourmap takes no part in the match: a preset now carries one
        colourmap per statistic type rather than a single one, and a choice
        made in the colourmap selector only lasts until the statistic changes.
        """

        # compare colours as resolved RGB, not as the strings they happen to
        # be written as - the config stores the default land colour as "0.85"
        # where the preset spells it "#D9D9D9", so a string comparison never
        # matched and the selector opened on "Custom"
        def same_colour(first, second):
            try:
                return matplotlib.colors.to_hex(
                    first
                ).lower() == matplotlib.colors.to_hex(second).lower()
            except ValueError:
                return first == second

        # the resolved colours, not the raw ones - land/ocean are left empty in
        # the config when they come from the preset, and comparing those empty
        # values against every preset would always fall through to "Custom"
        map_template = self.canvas_instance.plot_characteristics_templates["map"]
        current_land, current_ocean = get_map_colours(map_template)
        # a preset is its basemap and its colourmaps together, so a colourmap
        # chosen by hand takes the selector off the preset just as a changed
        # land or ocean colour does. A preset carries one colourmap per
        # statistic type, so the comparison is against the one for the
        # statistic on screen. With no choice made there is nothing to compare
        # and the basemap alone decides
        presets = get_colour_presets()
        chosen_colourmap = getattr(self.canvas_instance.read_instance, "map_colourmap_override", None)
        role = None
        if chosen_colourmap:
            role = get_colourmap_role(
                get_z_statistic_comboboxes(
                    self.canvas_instance.map_z_stat.currentText(),
                    bias=self.canvas_instance.map_z2.currentText() != "",
                )
            )
        matched = next(
            (
                name
                for name, preset in presets.items()
                if same_colour(preset["land"], current_land)
                and same_colour(preset["ocean"], current_ocean)
                and (role is None or preset.get(role) == chosen_colourmap)
            ),
            COLOUR_PRESET_CUSTOM,
        )
        if matched == COLOUR_PRESET_CUSTOM:
            # the basemap no longer matches a preset exactly, so write the
            # resolved colours back - nothing is left to be filled in later.
            # colour_preset is deliberately left naming the preset it came
            # from: it still says where the colourmaps come from, and a
            # basemap tweaked from a dark preset needs to keep that preset's
            # colourmaps rather than fall back to the light ones in defaults
            map_template["land_polygon"]["facecolor"] = current_land
            map_template["ocean_polygon"]["facecolor"] = current_ocean
        else:
            self.set_preset(matched)
        # setCurrentIndex(), not setCurrentText() - see
        # MapColourmapScaleCombobox.populate()
        names = list(presets) + [COLOUR_PRESET_CUSTOM]
        self.setCurrentIndex(names.index(matched))

        return None


class MapResolutionCombobox(MapCombobox):
    """
    Combobox of the resolution of the map's coastlines and land polygons. Its
    items have no icon, so it does not use fill().
    """

    def populate(self, current):
        """
        Fill the combobox with the resolutions and select one

        Parameters
        ----------
        current : str
            Resolution to select, "low", "medium" or "high"
        """

        resolution_options = ["low", "medium", "high"]
        self.addItems(resolution_options)
        # setCurrentIndex(), not setCurrentText() - see
        # MapColourmapScaleCombobox.populate()
        self.setCurrentIndex(resolution_options.index(current))

        return None

    def handle_update(self):
        """
        Function which handles update of the map (coastline/land polygon) resolution
        upon interaction with this combobox
        """

        if not self.canvas_instance.read_instance.block_config_bar_handling_updates:
            self.canvas_instance.read_instance.busy_cursor.set("handle_map_resolution_update")
            QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            self.canvas_instance.read_instance.block_config_bar_handling_updates = True

            self.canvas_instance.plot_characteristics_templates["map"][
                "map_resolution"
            ] = self.currentText()
            if not self.canvas_instance.read_instance.block_MPL_canvas_updates:
                self.canvas_instance.refresh_map_features()
                # borders and gridlines both take their colour from the
                # basemap's brightness (see map_feature_ink()), so a
                # land/ocean/resolution change has to redraw the
                # gridlines as well or they keep the old contrast
                self.canvas_instance.refresh_map_gridlines()

            self.canvas_instance.read_instance.block_config_bar_handling_updates = False

            self.canvas_instance.read_instance.busy_cursor.unset("handle_map_resolution_update")

        return None


class MapColourmapScaleCombobox(MapCombobox):
    """
    Combobox of the map colourbar's scale, continuous or discrete. Its items
    have no icon, so it does not use fill().
    """

    def populate(self, is_discrete):
        """
        Fill the combobox with the two scales and select one

        Parameters
        ----------
        is_discrete : bool
            Whether to select the discrete scale
        """

        self.addItems(["Continuous", "Discrete"])
        # setCurrentIndex(), not setCurrentText() - on this editable ComboBox
        # the latter updates the line edit's text without moving
        # currentIndex, so the selection silently reverts to index 0 the next
        # time something reads it
        self.setCurrentIndex(1 if is_discrete else 0)

        return None

    def handle_update(self):
        """
        Function which handles update of the map colourbar's discrete/
        continuous scale upon interaction with this combobox
        """

        if not self.canvas_instance.read_instance.block_config_bar_handling_updates:
            self.canvas_instance.read_instance.busy_cursor.set("handle_map_colourmap_scale_update")
            # force the cursor change to paint before the work below restores
            # it, as the set+unset can otherwise happen within one event loop
            # pass and never show. ExcludeUserInputEvents so this pump cannot
            # process a fresh click mid-handler
            QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            self.canvas_instance.read_instance.block_config_bar_handling_updates = True

            is_discrete = self.currentText() == "Discrete"
            self.canvas_instance.read_instance.map_discrete_override = is_discrete
            self.canvas_instance.sync_map_n_sections_visibility()

            # update plotted map z statistic (re-generates the colourbar too)
            if not self.canvas_instance.read_instance.block_MPL_canvas_updates:
                self.canvas_instance.update_map()

            # allow handling updates to the configuration bar again
            self.canvas_instance.read_instance.block_config_bar_handling_updates = False

            # restore mouse cursor to normal
            self.canvas_instance.read_instance.busy_cursor.unset("handle_map_colourmap_scale_update")

        return None
