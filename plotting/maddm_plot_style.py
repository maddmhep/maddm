"""Common style for MadDM run and scan PDFs."""

import logging

BLUE, ORANGE, WINE, SKY, VERMILION = '#0077BB', '#D48600', '#882255', '#56B4E9', '#C45A00'
GREEN = '#007F69'
FIGSIZE = (8, 6)
LINEWIDTH = 2.5
MARKERSIZE = 2.5
CURVE_COLORS = (BLUE, ORANGE, WINE, GREEN, VERMILION, '#6F54A3', '#3B3B3B')
CURVE_LINESTYLES = ('-', '--', '-.', ':')

PUBLICATION_STYLE = {
    'font.family': ['cmr10', 'DejaVu Serif'], 'mathtext.fontset': 'cm',
    'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False,
    'font.size': 12, 'axes.labelsize': 15, 'axes.titlesize': 18, 'figure.titlesize': 18,
    'xtick.labelsize': 18, 'ytick.labelsize': 18,
    'legend.fontsize': 18, 'legend.title_fontsize': 18, 'legend.frameon': False,
    'legend.handlelength': 1.55, 'legend.columnspacing': .8, 'legend.labelspacing': .25,
    'axes.linewidth': .6, 'lines.linewidth': LINEWIDTH, 'lines.markersize': MARKERSIZE,
    'axes.grid': True, 'axes.grid.which': 'major', 'axes.axisbelow': True,
    'grid.color': '.92', 'grid.linewidth': .4,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.major.size': 3.5, 'ytick.major.size': 3.5, 'xtick.minor.size': 2, 'ytick.minor.size': 2,
    'figure.constrained_layout.w_pad': .18, 'figure.constrained_layout.h_pad': .09,
    'pdf.fonttype': 42, 'savefig.dpi': 600,
}


def plot_style(show=False):
    quiet_plot_logging()
    import matplotlib
    if not show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update(PUBLICATION_STYLE)
    return plt


def curve_style(index):
    return CURVE_COLORS[index % len(CURVE_COLORS)], None


def style_axes(ax, xlabel, ylabel):
    ax.set_xscale('log', base=10)
    ax.set_yscale('log', base=10)
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.tick_params(which='both', direction='in', top=True, right=True)
    low, high = ax.get_xlim()
    if low > 0 and high/low < 2.:
        from matplotlib.ticker import MaxNLocator, NullFormatter
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 5, 10]))
        ax.xaxis.set_major_formatter('{x:g}')
        ax.xaxis.set_minor_formatter(NullFormatter())


def scan_legend(fig, ax, title=None, fontsize=18):
    return inside_legend(ax, title=title, fontsize=fontsize)


def compact_legend(ax, title=None, *, fontsize=10, max_columns=5):
    """Fit a compact, multi-column legend above a crowded plot."""
    handles, labels = ax.get_legend_handles_labels()
    if not handles:
        return None
    ax.figure.draw_without_rendering()
    for columns in range(min(max_columns, len(handles)), 0, -1):
        legend = ax.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, 1.02),
                           title=title, fontsize=fontsize, title_fontsize=fontsize,
                           ncol=columns, borderaxespad=0.)
        if legend.get_window_extent().width <= ax.bbox.width or columns == 1:
            return legend
        legend.remove()


def inside_legend(ax, ncol=3, title=None, fontsize=18, title_fontsize=None,
                  *, min_fontsize=16, inside_only=False):
    """Find a clear rectangle inside the axes, or use the space above them."""
    from matplotlib.collections import PathCollection, PolyCollection
    from matplotlib.transforms import Bbox

    handles, labels = ax.get_legend_handles_labels()
    if not handles:
        return None
    ax.figure.draw_without_rendering()
    bounds = ax.bbox
    paths = [(line.get_transform().transform_path(line.get_path()), False)
             for line in ax.lines if line.get_visible()]
    points = []
    for collection in ax.collections:
        if not collection.get_visible():
            continue
        if isinstance(collection, PathCollection):
            points.extend(collection.get_offset_transform().transform(collection.get_offsets()))
        else:
            paths.extend((collection.get_transform().transform_path(path), isinstance(collection, PolyCollection))
                         for path in collection.get_paths())
    text_boxes = [text.get_window_extent() for text in ax.texts if text.get_visible()]
    pad = ax.figure.dpi / 72 * 6
    # Prefer the corners. The remaining candidates include gaps between curves.
    positions = [(1., 1.), (1., 0.), (0., 1.), (0., 0.)]
    positions.extend((x, y) for y in (1., .75, .5, .25, 0.) for x in (1., .75, .5, .25, 0.)
                     if (x, y) not in positions)
    minimum = min(fontsize, min_fontsize)
    sizes = dict.fromkeys((*range(fontsize, minimum, -2), minimum))
    for size in sizes:
        for columns in range(min(ncol, len(handles)), 0, -1):
            legend = ax.legend(handles, labels, loc='lower left', ncol=columns, title=title, fontsize=size,
                               title_fontsize=min(title_fontsize or size, size), borderaxespad=0.)
            box = legend.get_window_extent()
            room_x = bounds.width - box.width - 2*pad
            room_y = bounds.height - box.height - 2*pad
            if min(room_x, room_y) >= 0:
                for left, bottom in positions:
                    x = bounds.x0 + pad + left*room_x
                    y = bounds.y0 + pad + bottom*room_y
                    candidate = Bbox.from_bounds(x, y, box.width, box.height).padded(pad/2)
                    if (not any(path.intersects_bbox(candidate, filled=filled) for path, filled in paths)
                            and not any(candidate.contains(*point) for point in points)
                            and not any(candidate.overlaps(text_box) for text_box in text_boxes)):
                        legend.set_bbox_to_anchor(ax.transAxes.inverted().transform((x, y)))
                        return legend
            legend.remove()

    if inside_only:
        return ax.legend(handles, labels, loc='best', ncol=1, title=title, fontsize=minimum,
                         title_fontsize=min(title_fontsize or minimum, minimum), frameon=True,
                         facecolor='white', edgecolor='none', framealpha=.85)

    size = minimum
    for columns in range(min(ncol, len(handles)), 0, -1):
        legend = ax.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, 1.02),
                           ncol=columns, title=title, fontsize=size, title_fontsize=title_fontsize or size,
                           borderaxespad=0.)
        if legend.get_window_extent().width <= bounds.width or columns == 1:
            return legend
        legend.remove()


class _FontTimestampFilter(logging.Filter):
    def filter(self, record):
        return not any(record.getMessage().startswith(repr(field) + ' timestamp seems very low;')
                       for field in ('created', 'modified'))


_FONT_TIMESTAMP_FILTER = _FontTimestampFilter()


def quiet_plot_logging():
    """Keep third-party warnings/errors; omit rendering DEBUG/INFO chatter.

    MG5's coloring formatter can mutate %-format DEBUG records, causing
    logging tracebacks while fontTools subsets PDF fonts.
    """
    logging.getLogger('fontTools.ttLib.tables._h_e_a_d').addFilter(_FONT_TIMESTAMP_FILTER)
    for root in ('matplotlib', 'fontTools'):
        logging.getLogger(root).setLevel(logging.WARNING)
        for name, logger in list(logging.Logger.manager.loggerDict.items()):
            if name.startswith(root+'.') and isinstance(logger,logging.Logger):
                logger.setLevel(logging.WARNING)
