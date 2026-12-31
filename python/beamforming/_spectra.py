"""
Spectra of the sensors and of a beam, for one time window
"""
import numpy as np
import xarray as xr

from ._input import get_record
from ._style import DARK, NOISE, SELECTED, SENSORS, SHADE, SIGNAL, TITLE_SIZE, style, update_layout

VARIABLES = {
    'sensor_power': 'power of each sensor',
    'total_power': 'average power of the sensors, P_T',
    'signal_power': 'power of the beam, P_S',
    'noise_power': 'estimated noise power, P_N = P_T - P_S',
    'snr': 'signal-to-noise ratio, P_S / P_N',
    'Fisher_ratio': 'Fisher ratio, (N - 1) P_S / P_N',
}


def beam_spectra(data, coordinates, *, time, window, back_azimuth=None, trace_velocity=None,
                 px=None, py=None, sampling_rate=None, starttime=None):
    """
    Power of the signal and the noise against frequency, for one time window and slowness

    The signal is the beam, and the noise is what is left of the average power of the
    sensors. The windows, taper and scaling are those of freqfisher, but nothing is
    averaged over frequency: the step is 1/window.

    Parameters
    ----------
    data, coordinates, sampling_rate, starttime
        As for timefisher.
    time
        Centre of the time window, as in the results of the other functions.
    window : float
        Length of the time window in s.
    back_azimuth, trace_velocity : float
        Direction of the beam, in degrees and m/s. Or give its slowness px and py in s/m.

    Returns
    -------
    xarray.Dataset
        sensor_power, total_power, signal_power, noise_power, snr and Fisher_ratio.
        plot_beam_spectra makes a figure of it.
    """
    if (px is None) != (py is None) or (back_azimuth is None) != (trace_velocity is None) or \
       (px is None) == (back_azimuth is None):
        raise ValueError('give either back_azimuth and trace_velocity, or px and py')
    if px is None:
        angle = np.radians(back_azimuth)
        px, py = np.sin(angle)/trace_velocity, np.cos(angle)/trace_velocity
    record = get_record(data, coordinates, sampling_rate, starttime)
    return spectra_of_record(record, time, window, px, py)


def spectra_of_record(record, time, window, px, py):
    if record.starttime is not None:
        if hasattr(time, 'ns'):                 # UTCDateTime
            time = np.datetime64(time.ns, 'ns')
        time = np.datetime64(time).astype('datetime64[ns]')
        seconds = (time - record.starttime)/np.timedelta64(1, 's')
    else:
        seconds = float(time)

    n = int(round(window*record.sampling_rate))
    first = int(round(seconds*record.sampling_rate - n/2))
    if n < 4 or first < 0 or first + n > record.n_samples:
        raise ValueError('the time window is not completely within the data')

    taper = 2*np.hanning(n)                     # 2 corrects for the loss of amplitude
    spectra = 2/n*np.fft.rfft(record.data[:, first:first + n]*taper)[:, 1:]
    frequency = np.fft.rfftfreq(n, 1/record.sampling_rate)[1:]
    delays = np.array([px, py]) @ (record.offsets - record.offsets[:, :1])
    beam = (spectra*np.exp(-2j*np.pi*np.outer(delays, frequency))).mean(axis=0)

    sensors = np.abs(spectra)**2
    total, signal = sensors.mean(axis=0), np.abs(beam)**2
    noise = np.maximum(total - signal, 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        snr = signal/noise
    values = {'sensor_power': sensors, 'total_power': total, 'signal_power': signal,
              'noise_power': noise, 'snr': snr, 'Fisher_ratio': (record.n_sensors - 1)*snr}

    ds = xr.Dataset(coords={'frequency': ('frequency', frequency, {'units': 'Hz'})},
                    attrs={'time': str(time), 'binsize_s': float(window),
                           'array_number_of_elements': record.n_sensors, 'px_s_per_m': float(px),
                           'py_s_per_m': float(py)})
    if record.sensors is not None:
        ds.coords['sensor'] = ('sensor', record.sensors)
    for name, value in values.items():
        dims = ('sensor', 'frequency') if value.ndim == 2 else ('frequency',)
        ds[name] = (dims, value, {'long_name': VARIABLES[name]})
    return ds


def noise_level(n_sensors, probability=0.99):
    """
    Fisher ratio that incoherent noise stays below with this probability, for one beam
    and one frequency: the F-distribution with 2 and 2(N-1) degrees of freedom
    """
    m = n_sensors - 1
    return m*((1 - probability)**(-1/m) - 1)


def plot_beam_spectra(spectra, *, band=None, frequency=None, title=None, size=(8, 8)):
    """
    Figure of the result of beam_spectra

    Parameters
    ----------
    spectra : xarray.Dataset
        Result of beam_spectra.
    band : (minimum, maximum)
        Frequency band in Hz to highlight.
    frequency : (minimum, maximum)
        Range of the frequency axis in Hz.
    title : str
    size : (width, height)
        In inches.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt

    with style():
        figure = plt.figure(figsize=size, dpi=100, layout='constrained')
        SpectraPlot(figure, spectra, band, frequency, title or _describe(spectra))
        update_layout(figure)
    figure.canvas.mpl_connect('resize_event', lambda event: update_layout(figure))
    return figure


class SpectraPlot:
    """
    The plots of plot_beam_spectra, in a figure or a part of it. update shows another window
    """
    def __init__(self, figure, ds, band=None, frequency=None, title=None):
        from matplotlib.collections import LineCollection

        from ._ticks import align_ylabels, decade_ticks, minor_ticks

        self.axes = figure.subplots(4, 1, sharex=True)
        power, noise, snr, fisher = self.axes
        f = ds.frequency.values
        self.sensors = LineCollection([], colors=SENSORS, linewidths=0.6, label='Sensors')
        power.add_collection(self.sensors, autolim=False)

        def line(ax, colour, label=None):
            return ax.plot(f, np.ones(len(f)), color=colour, lw=1.1, label=label)[0]

        self.lines = {
            'total_dB': line(power, DARK, 'Total power, $P_T$'),
            'signal_dB': line(power, SIGNAL, 'Signal power, $P_S$'),
            'noise_power': line(noise, NOISE, 'Noise power, $P_N = P_T - P_S$'),
            'signal_power': line(noise, SIGNAL, 'Signal power, $P_S$'),
            'snr': line(snr, DARK), 'Fisher_ratio': line(fisher, DARK, 'This beam')}
        self.results = fisher.plot([], [], '.', color=SIGNAL, ms=6, label='Best beam of each band')[0]
        level = noise_level(ds.attrs['array_number_of_elements'])
        self.level = fisher.axhspan(0, level, color=SHADE, lw=0, label='99% of noise')
        snr.axhline(1, color=NOISE, ls=':', lw=1)

        power.set(xscale='log', ylabel='Power (dB)')
        noise.set(yscale='log', ylabel='Power')
        snr.set(yscale='log', ylabel='SNR, $P_S$ / $P_N$')
        fisher.set(ylabel='Fisher ratio', xlabel='Frequency (Hz)')
        fisher.set_xlim(frequency or (f[0], f[-1]))
        minor_ticks(figure)
        align_ylabels(figure)
        decade_ticks(noise.yaxis)
        for ax in (power, noise):
            ax.legend(loc='lower left')
        self.bands = [ax.axvspan(1, 2, color=SELECTED, alpha=0.2, lw=0) for ax in self.axes]
        self.update(ds, band, title)

    def update(self, ds, band=None, title=None, results=None):
        """
        results are the frequencies and Fisher ratios of freqfisher, to compare with
        """
        f = ds.frequency.values
        limits = self.axes[0].get_xlim()
        shown = (f >= limits[0]) & (f <= limits[1])
        with np.errstate(divide='ignore'):
            sensors = 10*np.log10(ds.sensor_power.values)
            values = {name: ds[name].values for name in ('noise_power', 'signal_power', 'snr', 'Fisher_ratio')}
            values['total_dB'] = 10*np.log10(ds.total_power.values)
            values['signal_dB'] = 10*np.log10(ds.signal_power.values)
        for name, line in self.lines.items():
            line.set_data(f, values[name])
        self.sensors.set_segments([np.column_stack([f, s]) for s in np.where(np.isfinite(sensors), sensors, -999)])

        def span(*names):
            v = np.concatenate([values[name][shown] for name in names])
            return v[np.isfinite(v) & ((v > 0) | ('dB' in names[0]))]

        v = span('total_dB')
        if v.size:
            low, high = v.min(), max(v.max(), sensors[:, shown].max())
            self.axes[0].set_ylim(low - 0.15*(high - low) - 5, high + 5)
        v = span('noise_power', 'signal_power')
        if v.size:
            self.axes[1].set_ylim(max(0.1*span('noise_power').min(initial=v.max()), 1e-12*v.max()), 5*v.max())
        v = span('snr')
        if v.size:
            self.axes[2].set_ylim(1e-2, max(10, 3*v.max()))
        v = span('Fisher_ratio')
        level = noise_level(ds.attrs['array_number_of_elements'])
        top = max(v.max(initial=0), 2*level)
        if results is not None:
            self.results.set_data(*results)
            top = max(top, np.nanmax(results[1]))
        self.axes[3].set_ylim(0, 1.05*top)
        handles = [self.lines['Fisher_ratio'], self.level]
        if results is not None:
            handles.insert(1, self.results)
        if self.axes[3].get_legend() is None:
            self.axes[3].legend(handles=handles, loc='upper right')

        for patch in self.bands:
            patch.set_visible(band is not None)
            if band is not None:
                patch.set_x(band[0])
                patch.set_width(band[1] - band[0])
        if title is not None:
            self.axes[0].set_title(title, fontsize=TITLE_SIZE)


def _describe(ds):
    px, py = ds.attrs['px_s_per_m'], ds.attrs['py_s_per_m']
    size = np.hypot(px, py)
    direction = 'vertical' if size < 1e-12 else \
        f'{np.degrees(np.arctan2(px, py)) % 360:.0f} deg, {1/size:.0f} m/s'
    time = ds.attrs['time'].replace('T', ' ')
    time = time[:23] if '-' in time else f'{float(time):.2f} s'
    return f'{ds.attrs["binsize_s"]:g} s around {time}, beam at {direction}'
