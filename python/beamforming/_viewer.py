"""
Interactive viewer for the results of timefisher and freqfisher, for use in a notebook
"""
import numpy as np
import xarray as xr

from ._event import get_source
from ._input import get_record
from ._mesh import INTERPOLATIONS, Mesh, check_interpolation
from ._scatter import custom_scatter
from ._significance import significance_level
from ._spectra import SpectraPlot, spectra_of_record
from ._style import CMAP, CMAP_AZIMUTH, DARK, NOISE, SELECTED, SHADE, TITLE_SIZE, style, update_layout

EDGE = 1e-12
CIRCLES = (300, 340, 450)           # trace velocities to draw, in m/s
MARKER_SIZE = 20
CMAPS = ('magma_r', 'inferno_r', 'plasma_r', 'viridis_r', 'cividis_r', 'YlOrRd', 'Blues', 'Greys',
         'magma', 'inferno', 'plasma', 'viridis', 'cividis', 'turbo')


def explore(results, data=None, coordinates=None, *, fk=None, beam_spectra=False, event=None, time=None, frequency=None,
            minimum=3.0, below=True, significance=None, velocity=None, azimuth=None, units=None,
            cmap=CMAP, interpolation='nearest', size=None, sampling_rate=None, starttime=None):
    """
    Scroll through beamforming results: click in the plots on the left, or use the sliders

    For timefisher, the figure has the spectrogram and waveform of the best beam, and the
    apparent velocity, back azimuth and Fisher ratio of the detections. The colour of the
    detections is the signal-to-noise ratio in amplitude, sqrt((F - 1)/N).

    With fk=True, it also has the Fisher ratio as a function of slowness for the selected
    time (and frequency), and the theoretical array response to a plane wave from the best
    beam. Maxima that are in both are side lobes.

    With beam_spectra=True, it also has the spectra of the sensors, the best beam and the
    noise for the selected time window, as the function beam_spectra. This needs the data.

    With the mouse on the figure, the left and right arrow keys select another time, and
    up and down another frequency.

    Needs a notebook with ``%matplotlib widget``, from the package ipympl.

    Parameters
    ----------
    results : xarray.Dataset or path
        Result of timefisher or freqfisher, or a NetCDF file of timefisherCDF or freqfisher.
        Files are read as needed, so they can be larger than the memory.
    data, coordinates, sampling_rate, starttime
        The data that were used for the results, as for timefisher. Only for beam_spectra=True.
    fk : bool
        Show the Fisher ratio against slowness. This needs results with all_beams=True, or
        a file with all beams. The default is True for freqfisher and False for timefisher.
    beam_spectra : bool
        Show the spectra for the selected time window. This needs data and coordinates.
    event : dict or obspy Event
        Source, for the time since the origin, the celerity (distance / travel time) and the
        true back azimuth. A dictionary has the time, and either latitude and longitude, or
        distance (km) and optionally back_azimuth.
    minimum : float
        Show detections with at least this Fisher ratio (timefisher).
    below : bool
        Show the windows with a lower Fisher ratio too, in white with a grey outline (default).
    significance : float or True
        Show the Fisher ratio that incoherent noise stays below with this probability, for
        example 0.99 (also for True). See significance_level. For timefisher, this needs
        results with band=(minimum, maximum).
    velocity, azimuth : (minimum, maximum)
        Range of the axes with the apparent velocity and back azimuth (timefisher).
    units : str
        Units of the data for the labels. With 'Pa', the spectrogram is in dB re 20 uPa.
    time, frequency
        First selection. The default is the highest Fisher ratio.
    cmap : str
        Colormap for the Fisher ratio and the array response, any of Matplotlib.
    interpolation : str
        Between the cells of the colour plots: 'nearest' (none, default), 'bilinear', 'bicubic',
        'hanning', 'gaussian' or 'lanczos'. The back azimuth is never interpolated.
    size : (width, height)
        Size of the figure in inches. It can also be changed afterwards, by dragging the
        lower right corner or with figure.set_size_inches(width, height).

    Returns
    -------
    Explorer
        With the method select(time, frequency), the attribute figure, and the selected
        part of the results in current.
    """
    if not isinstance(results, xr.Dataset):
        results = xr.open_dataset(results)
    record = None
    if beam_spectra:
        if data is None or coordinates is None:
            raise ValueError('beam_spectra=True needs the data and the coordinates: '
                             'explore(results, data, coordinates, beam_spectra=True)')
        record = get_record(data, coordinates, sampling_rate, starttime)
    explorer = Explorer(results, time, frequency, record, cmap, size, fk, event, minimum,
                        velocity, azimuth, units, below, significance, interpolation)
    explorer.show()
    return explorer


class Explorer:
    def __init__(self, ds, time=None, frequency=None, record=None, cmap=CMAP, size=None, fk=None,
                 event=None, minimum=3.0, velocity=None, azimuth=None, units=None, below=True,
                 significance=None, interpolation='nearest'):
        self.ds = ds
        self.has_frequency = 'frequency' in ds.dims
        self.fk_shown = self.has_frequency if fk is None else bool(fk)
        if self.fk_shown and 'Fisher_ratio' not in ds:
            raise ValueError('the plot against slowness needs the Fisher ratio of all beams: use '
                             'all_beams=True, or "all" for the programs. Or leave it out with fk=False')
        self.record = record
        self.spectra_plot = None
        self.spectrum_axis = None
        check_interpolation(interpolation)
        self.interpolation = interpolation
        self.cmap = cmap
        self.meshes = []
        self.colour_meshes = []
        self.minimum = minimum
        self.below = below
        self.probability = 0.99 if significance is None or significance is True else significance
        self.significance = significance
        self.level_lines = []
        self.ranges = {'velocity': velocity, 'azimuth': azimuth}
        self.units = units
        self.square = 'px' in ds.dims
        self.is_date = np.issubdtype(ds.time.dtype, np.datetime64)
        self.source = None
        if event is not None:
            if not self.is_date:
                raise ValueError('event information needs results with a start time')
            self.source = get_source(event, ds.attrs.get('array_latitude_deg'),
                                     ds.attrs.get('array_longitude_deg'))
        self.times = self._numbers(ds.time.values)

        marginal = ds['Fisher_ratio_px' if self.square else 'Fisher_ratio_back_azimuth']
        self.maximum = marginal.max(marginal.dims[-1]).values       # (time[, frequency])
        self._setup_best()
        if self.fk_shown:
            self._setup_beams()

        best = np.unravel_index(np.nanargmax(self.maximum), self.maximum.shape)
        self.i_time = int(best[0]) if time is None else self._nearest_time(time)
        self.i_frequency = int(best[1]) if self.has_frequency else 0
        if frequency is not None and self.has_frequency:
            self.i_frequency = self._nearest_frequency(frequency)

        self.log_scale = False
        self.fixed_scale = False
        with style():
            self._make_figure(size)
            self._make_widgets()
            self.update()
            if significance:
                self.show_significance()
            update_layout(self.figure)
        self.figure.canvas.mpl_connect('resize_event', lambda event: update_layout(self.figure))

    # Data

    def _numbers(self, times):
        """
        Positions on the time axis: seconds since the origin of the event, or dates
        """
        if not self.is_date:
            return np.asarray(times, dtype=float)
        if self.source is not None:
            return (np.asarray(times).astype('datetime64[ns]') - self.source.time)/np.timedelta64(1, 's')
        from matplotlib.dates import date2num
        return date2num(times)

    def _nearest_time(self, time):
        if self.is_date:
            time = self._numbers(np.datetime64(getattr(time, 'datetime', time)))
        return int(np.argmin(np.abs(self.times - time)))

    def _nearest_frequency(self, frequency):
        return int(np.argmin(np.abs(np.log(self.ds.frequency.values/frequency))))

    def _setup_beams(self):
        """
        Slowness of the beams, and the corners of their cells in the plot, in s/km
        """
        ds = self.ds
        if self.square:
            self.px, self.py = np.meshgrid(ds.px.values, ds.py.values)
            self.edges, self.position = (1e3*_edges(ds.px.values), 1e3*_edges(ds.py.values)), None
        else:
            azimuth, velocity = ds.back_azimuth.values, ds.trace_velocity.values
            b, c = np.meshgrid(np.radians(azimuth), velocity)
            self.px, self.py = np.sin(b)/c, np.cos(b)/c
            self.edges = np.radians(_edges(azimuth)), _edges(velocity)
            self.position = lambda b, c: (1e3*np.sin(b)/c, 1e3*np.cos(b)/c)
            self.full_circle = abs(np.ptp(self.edges[0]) - 2*np.pi) < 1e-6
        self.offsets = np.stack([_numbers(ds.attrs[name]) for name in ('x_m', 'y_m')])

    def _setup_best(self):
        """
        Slowness, back azimuth and trace velocity of the best beams
        """
        ds = self.ds
        if 'best_px' in ds:
            self.best_px, self.best_py = ds.best_px.values, ds.best_py.values
        else:
            # not in the files of timefisherCDF. The best beam has the maximum along both axes.
            names = ('px', 'py') if self.square else ('back_azimuth', 'trace_velocity')
            best = [ds[name].values[ds[f'Fisher_ratio_{name}'].fillna(0).argmax(name).values]
                    for name in names]
            if self.square:
                self.best_px, self.best_py = best
            else:
                self.best_px = np.sin(np.radians(best[0]))/best[1]
                self.best_py = np.cos(np.radians(best[0]))/best[1]
        size = np.hypot(self.best_px, self.best_py)
        self.best_azimuth = np.degrees(np.arctan2(self.best_px, self.best_py)) % 360
        self.best_velocity = np.where(size > EDGE, 1/np.maximum(size, EDGE), np.inf)

    def _band(self):
        """
        Frequency band of the selected results, or None if it is not known
        """
        if self.has_frequency and 'frequency_bounds' in self.ds:
            return self.ds.frequency_bounds.values[self.i_frequency]
        attributes = self.ds.get('array_response', self.ds.time).attrs
        if 'frequency_minimum_Hz' not in attributes:
            return None
        return attributes['frequency_minimum_Hz'], attributes['frequency_maximum_Hz']

    def _response(self, k):
        """
        Array response to a plane wave with the slowness of beam k, averaged over the band
        """
        band = self._band()
        if band is None:
            return None

        n = int(np.clip(np.ceil((band[1] - band[0])/0.05), 5, 60))
        frequencies = band[0] + (np.arange(n) + 0.5)*(band[1] - band[0])/n
        if self.square:
            # exp(-i omega p.r) is a product of a part with px and a part with py
            px = self.px[0] - self.px.flat[k]
            py = self.py[:, 0] - self.py.flat[k]
            power = np.zeros(self.px.shape)
            for f in frequencies:
                east = np.exp(-2j*np.pi*f*np.outer(self.offsets[0], px))
                north = np.exp(-2j*np.pi*f*np.outer(py, self.offsets[1]))
                power += np.abs(north @ east)**2
            return power/n/self.offsets.shape[1]**2

        delays = np.stack([self.px - self.px.flat[k], self.py - self.py.flat[k]], axis=-1) @ self.offsets
        rotation = np.exp(-2j*np.pi*frequencies[0]*delays)
        step = np.exp(-2j*np.pi*(frequencies[1] - frequencies[0])*delays)
        power = np.zeros(self.px.shape)
        for _ in range(n):
            power += np.abs(rotation.mean(axis=-1))**2
            rotation *= step
        return power/n

    @property
    def current(self):
        """
        Results for the selected time and frequency
        """
        selection = {'time': self.i_time}
        if self.has_frequency:
            selection['frequency'] = self.i_frequency
        return self.ds.isel(selection)

    # Figure

    def _make_figure(self, size):
        import matplotlib.pyplot as plt

        from ._ticks import align_ylabels, minor_ticks

        # the first column is room for the toolbar
        widths = [0.07, 1.35 if self.has_frequency else 1.5]
        if self.fk_shown:
            widths.append(1.0)
        if self.record is not None:
            widths.append(1.25)
        if len(widths) == 4 and not self.has_frequency:
            widths = [0.07, 1.35, 1.25, 1.1]            # a higher figure, with larger slowness plots
        if size is None:
            size = (min(16.0, 5.2*sum(widths) + (1.5 if len(widths) == 2 else 0)),
                    7.2 if self.has_frequency else 8.4)
        self.figure = plt.figure(figsize=size, dpi=100, layout='constrained')
        parts = list(self.figure.subfigures(1, len(widths), width_ratios=widths))[1:]

        self.lines_time, self.lines_frequency, self.rings = [], [], []
        left = parts.pop(0)
        if self.has_frequency:
            self._plot_frequency(left)
        else:
            self._plot_time(left)
        if self.fk_shown:
            self._plot_slowness(parts.pop(0))
        if self.record is not None:
            self.spectra_part = parts.pop(0)

        minor_ticks(self.figure)
        for part in self.figure.subfigs:
            align_ylabels(part)
        self.figure.canvas.mpl_connect('button_press_event', self._on_click)
        self.figure.canvas.mpl_connect('key_press_event', self._on_key)
        if hasattr(self.figure.canvas, 'header_visible'):       # ipympl
            self.figure.canvas.header_visible = False
            self.figure.canvas.toolbar_visible = True

    def _plot_slowness(self, figure):
        self.fk, self.ax_response = figure.subplots(2, 1, sharex=True, sharey=True)
        self.slowness_meshes, self.markers = [], []
        for ax, label in ((self.fk, 'Fisher ratio'), (self.ax_response, 'Array response')):
            mesh = self._add_mesh(figure, ax, *self.edges, np.zeros(self.px.shape), label,
                                  position=self.position, periodic=not self.square and self.full_circle)
            self.slowness_meshes.append(mesh)
            self.markers.append(ax.plot([], [], 'o', mfc='none', mec=SELECTED, ms=11, mew=1.8)[0])
            self._decorate_slowness(ax)
        self.ax_response.set_xlabel('px (s/km), towards the source')

    def _add_mesh(self, figure, ax, x, y, values, label, extend='neither', **options):
        mesh = Mesh(ax, x, y, values, self.cmap, interpolation=self.interpolation, **options)
        self.meshes.append(mesh)
        self.colour_meshes.append(mesh)
        figure.colorbar(mesh.colours, ax=ax, label=label, extend=extend)
        return mesh

    def _decorate_slowness(self, ax):
        ax.set(aspect='equal', ylabel='py (s/km)')
        limit = max(np.abs(e).max() for e in self.edges) if self.square else 1e3/self.edges[1].min()
        ax.set(xlim=(-limit, limit), ylim=(-limit, limit))
        angle = np.linspace(0, 2*np.pi, 181)
        for velocity in CIRCLES:
            radius = 1e3/velocity
            if radius < limit*1.001:
                ax.plot(radius*np.sin(angle), radius*np.cos(angle), color='0.35', lw=0.8, ls=':')
        ax.format_coord = self._describe_position

    def _describe_position(self, x, y):
        size = np.hypot(x, y)
        if size < EDGE:
            return 'vertical'
        azimuth = np.degrees(np.arctan2(x, y)) % 360
        return f'{azimuth:.0f} deg, {1e3/size:.0f} m/s'

    def _plot_time(self, figure):
        from matplotlib.cm import ScalarMappable

        has_beam = 'best_beam' in self.ds
        axes = list(figure.subplots(5 if has_beam else 3, 1, sharex=True))
        self.left_axes = axes
        if has_beam:
            self._plot_spectrogram(figure, axes[0])
            time, beam = _envelope(self.ds.best_beam.values)
            time = self._numbers(self.ds.beam_time.values[time])
            axes[1].plot(time, beam, lw=0.5, color='black')
            axes[1].set_ylabel('Pressure (Pa)' if self.units == 'Pa' else
                               f'Best beam ({self.units})' if self.units else 'Best beam')

        n = self.ds.attrs['array_number_of_elements']
        self.snr = np.sqrt(np.maximum(self.maximum - 1, 0)/n)
        self.panels = [(axes[-3], self.best_velocity), (axes[-2], self.best_azimuth), (axes[-1], self.maximum)]
        self.points, self.layers = [], []
        self.snr_colours = ScalarMappable(cmap=self.cmap)
        self.colour_meshes.append(self.snr_colours)
        for ax, values in self.panels:
            for colour, width in (('white', 4), (SELECTED, 2)):
                self.rings.append((ax.plot([], [], 'o', mfc='none', mec=colour, ms=15, mew=width, zorder=4)[0], values))
        axes[-3].set_ylabel('Apparent velocity (m/s)')
        axes[-2].set_ylabel('Back azimuth (deg)')
        axes[-1].set_ylabel('Fisher ratio')
        figure.colorbar(self.snr_colours, ax=axes[-1], label='SNR (amplitude)', extend='max')
        if self.source is not None and self.source.back_azimuth is not None:
            axes[-2].axhline(self.source.back_azimuth, color=NOISE, ls='--', lw=1, label='Source')
            axes[-2].legend(loc='upper right')
        for ax in axes:
            ax.grid(axis='x', color='0.9', lw=0.6)
            ax.set_axisbelow(True)
        self.update_detections()
        self._finish_time_axes()

    def _plot_spectrogram(self, figure, ax):
        from matplotlib.colors import Normalize

        from ._ticks import frequency_ticks

        ds = self.ds
        time, frequency, power = _spectrogram(ds.best_beam.values, float(ds.attrs['sampling_rate_Hz']),
                                              float(ds.attrs['binsize_s']))
        band = self._band() or (frequency[0], frequency[-1])
        band = max(band[0], frequency[0]), min(band[1], frequency[-1])
        reference = 20e-6 if self.units == 'Pa' else 1.0
        decibel = 10*np.log10(np.maximum(power, 1e-300)/reference**2)
        high = np.nanmax(decibel[(frequency >= band[0]) & (frequency <= band[1])])
        # centres of the windows as positions on the time axis
        start = ds.beam_time.values[0]
        time = start + np.rint(1e9*time).astype('timedelta64[ns]') if self.is_date else start + time
        # only the frequencies in the plot, with one more on either side
        shown = np.flatnonzero((frequency >= band[0]) & (frequency <= band[1]))
        shown = slice(max(shown[0] - 1, 0), shown[-1] + 2)
        label = 'Power (dB re 20 μPa)' if self.units == 'Pa' else 'Power (dB)'
        self._add_mesh(figure, ax, _edges(self._numbers(time)), _edges(frequency)[shown.start:shown.stop + 1],
                       decibel[shown], label, extend='min', norm=Normalize(high - 35, high), under='white')
        ax.set(yscale='log', ylabel='Frequency (Hz)', ylim=band)
        frequency_ticks(ax.yaxis)

    def update_detections(self, minimum=None, below=None):
        """
        Show the detections with at least this Fisher ratio
        """
        from matplotlib.colors import Normalize

        self.minimum = self.minimum if minimum is None else minimum
        self.below = self.below if below is None else below
        valid = np.isfinite(self.maximum)
        if 'best_is_valid' in self.ds:
            valid &= self.ds.best_is_valid.values == 1
        shown = valid & (self.maximum >= self.minimum)
        snr = self.snr[shown]
        low = np.sqrt(max(self.minimum - 1, 0)/self.ds.attrs['array_number_of_elements'])
        high = np.percentile(snr, 98) if snr.size else low + 1
        norm = Normalize(low, max(high, low + 0.1))
        drawn = valid if self.below else shown
        # the threshold itself is not below it, also after rounding
        values_snr = np.where(shown, np.maximum(self.snr, low), self.snr)
        for layer in self.layers:
            layer.remove()
        self.points, self.layers = [], []
        for ax, values in self.panels:
            others = set(ax.collections)
            self.points.append(custom_scatter(self.times[drawn], values[drawn], ax, c=values_snr[drawn],
                                              s=MARKER_SIZE, cmap=self.cmap, norm=norm, zorder=3))
            self.layers += [layer for layer in ax.collections if layer not in others]
        self.snr_colours.set_norm(norm)

        velocity, azimuth = self.panels[0][0], self.panels[1][0]
        velocity.set_ylim(*(self.ranges['velocity'] or self._velocity_range(shown)))
        limits = _range(self.best_azimuth[shown], 10, 5)
        azimuth.set_ylim(*(self.ranges['azimuth'] or
                           (limits if limits[1] - limits[0] < 200 else (0, 360))))
        self.panels[2][0].set_ylim(0, 1.08*np.nanmax(self.maximum))

    def show_significance(self, visible=True):
        """
        Show the Fisher ratio above which a detection is statistically significant, or hide it
        """
        if visible and not self.level_lines:
            level = significance_level(self.ds, self.probability)
            label = f'{100*self.probability:g}% significance'
            options = dict(color=DARK, ls='--', lw=1.1, zorder=3.5)
            if not self.has_frequency:
                ax = self.panels[2][0]
                self.level_lines = [ax.axhline(level, label=f'{label}: F = {level:.2f}', **options)]
            else:
                frequency = self.ds.frequency.values
                if len(self.times) > 1 and len(frequency) > 1:
                    self.level_lines.append(self.left_axes[0].contour(
                        self.times, frequency, (self.maximum/level).T, levels=[1], colors='black', linewidths=0.8))
                ax = self.spectrum_axis if self.spectra_plot is None else self.spectra_plot.axes[3]
                self.level_lines += ax.plot(frequency, level, label=label, **options)
            if self.spectra_plot is None or not self.has_frequency:
                # not over the highest value
                row = self.maximum if not self.has_frequency else np.nanmax(self.maximum, axis=0)
                side = 'left' if np.nanargmax(row) > len(row)/2 else 'right'
                self.level_lines.append(ax.legend(handles=self.level_lines[-1:], loc=f'upper {side}'))
            else:
                plot = self.spectra_plot
                ax.legend(handles=[plot.lines['Fisher_ratio'], plot.results, plot.level, self.level_lines[-1]],
                          loc='upper right')
        for line in self.level_lines:
            line.set_visible(visible)
        self.figure.canvas.draw_idle()

    def _velocity_range(self, shown):
        if not self.square:
            axis = self.ds.trace_velocity.values
            return axis.min() - 5, axis.max() + 5
        values = self.best_velocity[shown]
        return _range(values[values < 1000], 50, 10)

    def _plot_frequency(self, figure):
        ds = self.ds
        from matplotlib.ticker import MultipleLocator

        from ._ticks import frequency_ticks

        # the beam spectra have the same information as the third plot
        has_spectrum = self.record is None
        axes = figure.subplots(3 if has_spectrum else 2, 1,
                               height_ratios=(1.5, 1.5, 1) if has_spectrum else (1, 1))
        self.left_axes = list(axes[:2])
        axes[1].sharex(axes[0])
        axes[1].sharey(axes[0])
        bounds = ds.frequency_bounds.values if 'frequency_bounds' in ds else None
        if bounds is not None and np.allclose(bounds[1:, 0], bounds[:-1, 1], rtol=1e-3, atol=1e-5):
            edges = np.append(bounds[:, 0], bounds[-1, 1])
        else:
            edges = _edges(ds.frequency.values)

        self._map(figure, axes[0], edges, self.maximum.T)
        if 'best_back_azimuth' in ds:
            # only where the signal stands out: twice the typical value of that frequency
            typical = np.nanmedian(self.maximum, axis=0)
            azimuth = np.where(self.maximum > 2*typical, ds.best_back_azimuth.values, np.nan)
            mesh = axes[1].pcolormesh(_edges(self.times), edges, azimuth.T, cmap=CMAP_AZIMUTH,
                                      vmin=0, vmax=360, rasterized=True)
            axes[1].set_facecolor(SHADE)
            figure.colorbar(mesh, ax=axes[1], label='Back azimuth (deg)', ticks=range(0, 361, 90)).ax.yaxis.set_minor_locator(
                                MultipleLocator(30))
        for ax in axes[:2]:
            ax.set(yscale='log', ylabel='Frequency (Hz)', ylim=(edges[0], edges[-1]))
            frequency_ticks(ax.yaxis)
        self._finish_time_axes()

        self.lines_frequency = [ax.axhline(1, color=SELECTED, lw=1.2) for ax in axes[:2]]
        if not has_spectrum:
            return
        self.spectrum_axis = axes[2]
        self.spectrum, = axes[2].plot(ds.frequency.values, self.maximum[self.i_time], '.-', color=DARK)
        axes[2].set(xscale='log', xlabel='Frequency (Hz)', ylabel='Fisher ratio',
                    xlim=(edges[0], edges[-1]))
        frequency_ticks(axes[2].xaxis)
        self.line_spectrum = axes[2].axvline(1, color=SELECTED, lw=1.2)

    def _map(self, figure, ax, edges, values):
        from matplotlib.colors import LogNorm

        positive = values[np.isfinite(values) & (values > 0)]
        low, high = np.percentile(positive, (5, 100))
        self._add_mesh(figure, ax, _edges(self.times), edges, values, 'Fisher ratio',
                       norm=LogNorm(low, max(high, low*1.01)), log_y=edges[0] > 0)

    def _finish_time_axes(self):
        import matplotlib.dates as mdates

        from ._ticks import DateMinorLocator

        half = 0.5*float(self.ds.attrs['binsize_s'])/(86400 if self.is_date and self.source is None else 1)
        for ax in self.left_axes:
            if self.has_frequency:
                self.lines_time.append(ax.axvline(self.times[0], color=SELECTED, lw=1.2))
            else:                                       # the length of the window
                on_top = 'best_beam' in self.ds and ax is self.left_axes[0]
                self.lines_time.append(ax.axvspan(-half, half, color=SELECTED, alpha=0.3, lw=0,
                                                  zorder=2 if on_top else 0.5))
            ax.tick_params(labelbottom=ax is self.left_axes[-1])
        self.half_window = half
        ax = self.left_axes[-1]
        edges = _edges(self.times)
        if not self.has_frequency:
            edges = self.times[[0, -1]] + np.array([-half, half])
        ax.set_xlim(edges[0], edges[-1])
        if self.source is not None:
            origin = np.datetime_as_string(self.source.time, unit='s').replace('T', ' ')
            ax.set_xlabel(f'Time since {origin} (s)')
            self._add_celerity(self.left_axes[0])
        elif self.is_date:
            locator = mdates.AutoDateLocator()
            ax.xaxis.set_major_locator(locator)
            ax.xaxis.set_minor_locator(DateMinorLocator())
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator))
        else:
            ax.set_xlabel('Time (s)')

    def _add_celerity(self, ax):
        """
        Second axis with the distance divided by the time since the origin
        """
        from matplotlib.ticker import FuncFormatter, Locator, MaxNLocator

        distance = self.source.distance

        class CelerityLocator(Locator):
            divisions = 1

            def __call__(self):
                low, high = sorted(self.axis.get_view_interval())
                return self.tick_values(low, high)

            def tick_values(self, low, high):
                low = max(low, distance/1.0)            # up to 1 km/s
                if high <= low:
                    return np.array([])
                celerity = MaxNLocator(8, steps=[1, 2, 5, 10]).tick_values(distance/high, distance/low)
                if self.divisions > 1:
                    n = (len(celerity) - 1)*self.divisions + 1
                    celerity = np.linspace(celerity[0], celerity[-1], n)
                return np.sort(distance/celerity[celerity > 0])

        minor = CelerityLocator()
        minor.divisions = 5

        self.celerity_axis = ax.secondary_xaxis('top')
        self.celerity_axis.xaxis.set_major_locator(CelerityLocator())
        self.celerity_axis.xaxis.set_minor_locator(minor)
        self.celerity_axis.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{distance/x:.3g}'))
        self.celerity_axis.set_xlabel(f'Celerity (km/s), for a distance of {distance:.0f} km')

    # Controls

    def _make_widgets(self):
        import ipywidgets as widgets

        wide = widgets.Layout(width='600px')
        n = len(self.times)
        self.time_slider = widgets.IntSlider(self.i_time, 0, n - 1, description='Time', readout=False,
                                             layout=wide)
        play = widgets.Play(value=self.i_time, min=0, max=n - 1, interval=300)
        widgets.jslink((play, 'value'), (self.time_slider, 'value'))
        self.time_label = widgets.Label()
        rows = [widgets.HBox([play, self.time_slider, self.time_label])]

        self.time_slider.observe(lambda change: self.select_index(change['new'], None), 'value')
        if self.has_frequency:
            self.frequency_slider = widgets.IntSlider(
                self.i_frequency, 0, self.ds.sizes['frequency'] - 1, description='Frequency',
                readout=False, layout=wide)
            self.frequency_slider.observe(lambda change: self.select_index(None, change['new']), 'value')
            self.frequency_label = widgets.Label()
            rows.append(widgets.HBox([self.frequency_slider, self.frequency_label]))

        log_box = widgets.Checkbox(False, description='Logarithmic colours', indent=False)
        fixed_box = widgets.Checkbox(False, description='Same colour scale for all', indent=False)
        log_box.observe(lambda change: self._set_scale(log=change['new']), 'value')
        fixed_box.observe(lambda change: self._set_scale(fixed=change['new']), 'value')
        names = CMAPS if self.cmap in CMAPS else (self.cmap, *CMAPS)
        self.cmap_menu = widgets.Dropdown(options=names, value=self.cmap, description='Colormap')
        self.cmap_menu.observe(lambda change: self.set_cmap(change['new']), 'value')
        self.interpolation_menu = widgets.Dropdown(options=INTERPOLATIONS, value=self.interpolation,
                                                   description='Interpolation')
        self.interpolation_menu.observe(lambda change: self.set_interpolation(change['new']), 'value')
        row = [self.cmap_menu]
        if self.meshes:
            row.append(self.interpolation_menu)
        if not self.has_frequency:
            top = max(self.minimum + 1, min(50.0, float(np.nanmax(self.maximum))))
            self.minimum_slider = widgets.FloatSlider(
                self.minimum, min=1, max=top, step=0.5, description='Fisher ratio above',
                continuous_update=False, style={'description_width': 'initial'})
            self.minimum_slider.observe(self._on_minimum, 'value')
            self.below_box = widgets.Checkbox(self.below, description='Show lower values', indent=False)
            self.below_box.observe(self._on_below, 'value')
            row += [self.minimum_slider, self.below_box]
        self.level_box = widgets.Checkbox(
            bool(self.significance), indent=False, disabled='array_response' not in self.ds,
            description=f'{100*self.probability:g}% significance level')
        self.level_box.observe(lambda change: self.show_significance(change['new']), 'value')
        row.append(self.level_box)
        if self.fk_shown:
            row += [log_box, fixed_box]
        rows.append(widgets.HBox(row))
        self.controls = widgets.VBox(rows)

    def show(self):
        from IPython.display import display

        display(self.controls)
        if hasattr(self.figure.canvas, 'header_visible'):
            display(self.figure.canvas)
        else:
            print('Use "%matplotlib widget" at the start of the notebook (package ipympl) '
                  'for an interactive figure')
            display(self.figure)

    def set_cmap(self, cmap):
        """
        Use another colormap for the Fisher ratio and the array response
        """
        for mesh in self.colour_meshes + getattr(self, 'points', []):
            mesh.set_cmap(cmap)
        self.cmap = cmap
        self.figure.canvas.draw_idle()

    def set_interpolation(self, interpolation):
        """
        Use another interpolation between the cells of the colour plots
        """
        for mesh in self.meshes:
            mesh.set_interpolation(interpolation)
        self.interpolation = interpolation
        self.figure.canvas.draw_idle()

    def _on_minimum(self, change):
        self.update_detections(change['new'])
        self.figure.canvas.draw_idle()

    def _on_below(self, change):
        self.update_detections(below=change['new'])
        self.figure.canvas.draw_idle()

    def _set_scale(self, log=None, fixed=None):
        self.log_scale = self.log_scale if log is None else log
        self.fixed_scale = self.fixed_scale if fixed is None else fixed
        self.update()

    def select(self, time=None, frequency=None):
        """
        Select the nearest time and frequency (Hz)
        """
        self.select_index(None if time is None else self._nearest_time(time),
                          None if frequency is None or not self.has_frequency
                          else self._nearest_frequency(frequency))

    def select_index(self, i_time=None, i_frequency=None):
        """
        Select by index. Indices outside the results are moved to the first or last one
        """
        new = [self.i_time, self.i_frequency]
        if i_time is not None:
            new[0] = int(np.clip(i_time, 0, len(self.times) - 1))
        if i_frequency is not None and self.has_frequency:
            new[1] = int(np.clip(i_frequency, 0, self.ds.sizes['frequency'] - 1))
        if new == [self.i_time, self.i_frequency]:
            return
        self.i_time, self.i_frequency = new
        self.update()

    def _on_click(self, event):
        # not while zooming or panning
        if event.button != 1 or event.xdata is None or getattr(event.canvas.toolbar, 'mode', ''):
            return
        if event.inaxes in self.left_axes:
            i_time = int(np.argmin(np.abs(self.times - event.xdata)))
            i_frequency = self._nearest_frequency(event.ydata) if self.has_frequency else None
            self.select_index(i_time, i_frequency)
        elif self.has_frequency and event.inaxes is not None and (
                event.inaxes is self.spectrum_axis or
                self.spectra_plot is not None and event.inaxes in self.spectra_plot.axes):
            self.select_index(None, self._nearest_frequency(event.xdata))

    def _on_key(self, event):
        steps = {'right': (1, 0), 'left': (-1, 0), 'up': (0, 1), 'down': (0, -1)}
        if event.key in steps:
            step = steps[event.key]
            self.select_index(self.i_time + step[0], self.i_frequency + step[1])

    # Update of the figure

    def update(self):
        index = (self.i_time, self.i_frequency) if self.has_frequency else self.i_time
        if self.is_date:
            time = np.datetime_as_string(self.ds.time.values[self.i_time], unit='ms').replace('T', ' ')
        else:
            time = f'{self.times[self.i_time]:.2f} s'
        px, py = self.best_px[index], self.best_py[index]
        text = f'F = {self.maximum[index]:.1f}, {self._describe_position(1e3*px, 1e3*py)}'
        if 'best_is_valid' in self.ds and not int(self.current.best_is_valid):
            text += '  (edge of the grid)'
        self.time_label.value = f'{time}   {text}'
        self.time_slider.value = self.i_time

        x = self.times[self.i_time]
        for line in self.lines_time:
            if self.has_frequency:
                line.set_xdata([x, x])
            else:
                line.set_x(x - self.half_window)
        for ring, values in self.rings:
            ring.set_data([x], [values[self.i_time]])
        title = time
        if self.has_frequency:
            frequency = float(self.ds.frequency.values[self.i_frequency])
            title = f'{time}, {frequency:.3g} Hz'
            for line in self.lines_frequency:
                line.set_ydata([frequency]*2)
            if self.spectrum_axis is not None:
                self.line_spectrum.set_xdata([frequency]*2)
                spectrum = self.maximum[self.i_time]
                self.spectrum.set_ydata(spectrum)
                self.spectrum_axis.set_ylim(0, 1.05*max(np.nanmax(spectrum), EDGE))
            self.frequency_label.value = f'{frequency:.3g} Hz'
            self.frequency_slider.value = self.i_frequency
        if self.fk_shown:
            self._update_slowness(f'{title}\n{text}')
        if self.record is not None:
            self._update_spectra(px, py)
        self.figure.canvas.draw_idle()

    def _update_slowness(self, title):
        from matplotlib.colors import LogNorm, Normalize

        values = self.current.Fisher_ratio.values
        finite = np.isfinite(values)
        k = int(np.nanargmax(values)) if finite.any() else 0

        high = np.nanmax(self.maximum) if self.fixed_scale else (values[finite].max() if finite.any() else 1)
        high = max(float(high), EDGE)
        if self.log_scale:
            positive = values[finite & (values > 0)]
            low = 1.0 if self.fixed_scale else (np.percentile(positive, 5) if positive.size else high/10)
            norm = LogNorm(min(float(low), high/1.01), high)
        else:
            norm = Normalize(0, high)
        self.slowness_meshes[0].update(values, norm)
        self.fk.set_title(title, fontsize=TITLE_SIZE)

        response = self._response(k)
        self.ax_response.set_title('Array response for the best beam' if response is not None else
                                   'Array response: use band=(minimum, maximum)', fontsize=TITLE_SIZE)
        self.slowness_meshes[1].update(np.full(self.px.shape, np.nan) if response is None else response,
                                       Normalize(0, 1))
        for marker in self.markers:
            marker.set_data([1e3*self.px.flat[k]], [1e3*self.py.flat[k]])

    def _update_spectra(self, px, py):
        spectra = spectra_of_record(self.record, self.ds.time.values[self.i_time],
                                    float(self.ds.attrs['binsize_s']), px, py)
        results = (self.ds.frequency.values, self.maximum[self.i_time]) if self.has_frequency else None
        if self.spectra_plot is None:
            self.spectra_plot = SpectraPlot(self.spectra_part, spectra, self._band())
            legend = self.spectra_plot.axes[3].get_legend()
            if results is not None:
                legend.remove()
        self.spectra_plot.update(spectra, self._band(), 'Spectra of the best beam', results)


def _numbers(value):
    """
    Attribute with numbers, that is a text in the files of the programs
    """
    if isinstance(value, str):
        value = value.replace(',', ' ').split()
    return np.atleast_1d(np.asarray(value, dtype=float))


def _edges(centres):
    """
    Edges of the cells around the centres
    """
    centres = np.asarray(centres, dtype=float)
    if len(centres) == 1:
        return np.array([centres[0] - 0.5, centres[0] + 0.5])
    middle = 0.5*(centres[1:] + centres[:-1])
    return np.concatenate([[2*centres[0] - middle[0]], middle, [2*centres[-1] - middle[-1]]])


def _range(values, minimum_width, margin):
    """
    Range of an axis for these values
    """
    values = values[np.isfinite(values)]
    if values.size == 0:
        return 0, 360
    middle = 0.5*(values.min() + values.max())
    half = max(0.5*(values.max() - values.min()) + margin, 0.5*minimum_width)
    return middle - half, middle + half


def _envelope(x, n_max=20000):
    """
    Indices and values to plot of a long record: the minimum and maximum of short pieces
    """
    if len(x) <= 2*n_max:
        return np.arange(len(x)), x
    step = int(np.ceil(len(x)/n_max))
    n = len(x)//step
    pieces = x[:n*step].reshape(n, step)
    index = np.sort(np.stack([pieces.argmin(axis=1), pieces.argmax(axis=1)], axis=1), axis=1)
    index = (index + step*np.arange(n)[:, None]).ravel()
    return index, x[index]


def _spectrogram(x, sampling_rate, window, n_max=1500):
    """
    Centres of the windows (s), frequencies (Hz) and power spectral density (frequency, time)

    There are at most n_max windows, with an overlap of 90% if possible.
    """
    n = min(max(int(round(window*sampling_rate)), 16), len(x))
    hop = max(n//10, int(np.ceil((len(x) - n + 1)/n_max)), 1)
    starts = np.arange(0, len(x) - n + 1, hop)
    taper = np.hanning(n)
    scale = 2/(sampling_rate*(taper**2).sum())
    power = np.array([np.abs(np.fft.rfft((x[i:i + n] - x[i:i + n].mean())*taper, 2*n))**2 for i in starts])
    frequency = np.fft.rfftfreq(2*n, 1/sampling_rate)
    return (starts + 0.5*n)/sampling_rate, frequency[1:], scale*power.T[1:]
