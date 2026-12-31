"""
Tick marks of the figures. Import this only for a figure, as it needs Matplotlib
"""
import numpy as np
from matplotlib.ticker import AutoMinorLocator, Locator, LogLocator, NullFormatter, NullLocator


def frequency_ticks(axis):
    axis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    axis.set_major_formatter('{x:g}')
    axis.set_minor_locator(LogLocator(base=10, subs=range(2, 10), numticks=99))
    axis.set_minor_formatter(NullFormatter())


def minor_ticks(figure):
    """
    Minor ticks on all axes that do not have them yet
    """
    for ax in figure.get_axes():
        for axis in (ax.xaxis, ax.yaxis):
            if axis.get_scale() == 'linear' and isinstance(axis.get_minor_locator(), NullLocator):
                axis.set_minor_locator(AutoMinorLocator())


def align_ylabels(figure):
    """
    Put the labels of the y axes of a figure (or a part of it) in line, and those of the colorbars
    """
    axes = figure.get_axes()
    figure.align_ylabels([ax for ax in axes if ax.get_subplotspec() is not None])
    # Matplotlib does not have a function for colorbars
    colorbars = [ax for ax in axes if ax.get_subplotspec() is None]
    groups = getattr(figure, '_align_label_groups', None)
    if colorbars and groups is not None:
        groups['y'].join(*colorbars)


def decade_ticks(axis):
    """
    A minor tick for each decade, for a logarithmic axis with many of them
    """
    axis.set_minor_locator(LogLocator(base=10, subs=(1,), numticks=99))
    axis.set_minor_formatter(NullFormatter())


class DateMinorLocator(Locator):
    """
    Minor ticks between dates: at round numbers of seconds, minutes or hours
    """
    STEPS = np.array([1, 2, 5, 10, 15, 30, 60, 120, 300, 600, 900, 1800, 3600, 7200, 10800, 21600,
                      43200, 86400])/86400

    def __call__(self):
        major = np.unique(self.axis.get_majorticklocs())
        if len(major) < 2:
            return []
        step = np.diff(major).min()
        divisions = step/self.STEPS
        good = (divisions > 1.5) & (divisions < 6.01) & (np.abs(divisions - np.rint(divisions)) < 1e-3)
        minor = step/np.rint(divisions[good].max()) if good.any() else step/5
        low, high = sorted(self.axis.get_view_interval())
        first = np.ceil((low - major[0])/minor)
        ticks = major[0] + minor*np.arange(first, np.floor((high - major[0])/minor) + 1)
        return self.raise_if_exceeds(ticks)
