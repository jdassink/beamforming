"""
The beamforming methods
"""
import warnings
from datetime import datetime, timezone

import numpy as np
import xarray as xr

from ._input import get_count, get_grid, get_record, get_sponge, get_windows
from ._library import call, doubles, floats, ints
from ._tools import pxpy_beams

TOWARDS = 'component of horizontal slowness, pointing towards the source'
AT_BEST = 'of the beam with the highest Fisher ratio'

# units and description of the variables
VARIABLES = {
    'back_azimuth': ('degree', 'back azimuth, clockwise from north'),
    'trace_velocity': ('m s-1', 'trace velocity'),
    'px': ('s m-1', f'east {TOWARDS}'),
    'py': ('s m-1', f'north {TOWARDS}'),
    'px_grid': ('s m-1', f'east {TOWARDS}'),
    'py_grid': ('s m-1', f'north {TOWARDS}'),
    'best_back_azimuth': ('degree', f'back azimuth {AT_BEST}'),
    'best_trace_velocity': ('m s-1', f'trace velocity {AT_BEST}'),
    'best_px': ('s m-1', f'east component of slowness {AT_BEST}'),
    'best_py': ('s m-1', f'north component of slowness {AT_BEST}'),
    'best_Fisher_ratio': ('1', 'highest Fisher ratio of all beams'),
    'best_is_valid': (None, 'whether the highest Fisher ratio is a maximum within the slowness grid'),
    'best_power': (None, f'power {AT_BEST}, in squared units of the data'),
    'sensor_power': (None, 'average power of the sensors, in squared units of the data'),
    'best_rms': (None, 'RMS amplitude of the best beam, in units of the data'),
    'best_peak_to_peak': (None, 'peak-to-peak amplitude of the best beam, in units of the data'),
    'best_centre_frequency': ('Hz', 'centre frequency of the best beam'),
    'best_bandwidth': ('Hz', 'frequency bandwidth of the best beam'),
    'best_rms_frequency': ('Hz', 'RMS frequency of the best beam'),
    'best_beam': (None, 'best beam, in units of the data'),
    'Fisher_ratio': ('1', 'Fisher ratio'),
    'Fisher_ratio_back_azimuth': ('1', 'maximum Fisher ratio over trace velocity'),
    'Fisher_ratio_trace_velocity': ('1', 'maximum Fisher ratio over back azimuth'),
    'Fisher_ratio_px': ('1', 'maximum Fisher ratio over py'),
    'Fisher_ratio_py': ('1', 'maximum Fisher ratio over px'),
    'Fisher_ratio_pxpy': ('1', 'Fisher ratio of the nearest beam'),
    'Fisher_ratio_sponge': ('1', 'maximum Fisher ratio of the sponge beams, outside the slowness grid'),
    'array_response': ('1', 'theoretical array response: beam power for a plane wave, relative to its maximum'),
    'frequency': ('Hz', 'centre of the frequency band'),
    'number_of_frequencies': ('1', 'number of frequencies that are averaged'),
    'mccm': ('1', 'mean of the maxima of the cross-correlation functions'),
    'misfit': ('s2', 'sum of the squared time lag residuals'),
    'sigma': ('s', 'standard deviation of the time lags'),
    'Q': ('1', 'standard deviation of the time lags, in samples'),
    'back_azimuth_uncertainty': ('degree', '95% uncertainty of back azimuth'),
    'trace_velocity_uncertainty': ('m s-1', '95% uncertainty of trace velocity'),
    'number_of_pairs': ('1', 'number of sensor pairs that are used'),
}
MEASURES = ('best_rms', 'best_peak_to_peak', 'best_centre_frequency', 'best_bandwidth',
            'best_rms_frequency')


def timefisher(data, coordinates, *, window, overlap=50,
               back_azimuth=(0, 359, 1), trace_velocity=(300, 450, 5), grid=None, px=None, py=None,
               sponge=None, sponge_n=101, band=None, all_beams=False, pxpy=False,
               sampling_rate=None, starttime=None, n_threads=0):
    """
    Time-domain Fisher detector (Melton & Bailey, 1957)

    The data are not filtered: do this before calling the function.

    Parameters
    ----------
    data : obspy.Stream or array of shape (sensors, samples)
        One trace per sensor, that all start at the same time. If their lengths differ,
        that of the shortest is used.
    coordinates : obspy.Inventory or array of shape (sensors, 2)
        The array has the east and north offsets of the sensors in m.
    window, overlap : float, int
        Length of the time windows in s, and their overlap in %.
    back_azimuth, trace_velocity : (minimum, maximum, step)
        Slowness grid, in degrees and m/s.
    grid : 'tele', 'local' or 'square'
        tele has linear trace velocities (default). local is logarithmic above 550 m/s.
    px, py : (minimum, maximum, step)
        Square slowness grid in s/m, instead of back_azimuth and trace_velocity.
    sponge, sponge_n : float, int
        Add sponge_n x sponge_n beams around the grid, up to sponge times its largest slowness.
        They tell if the maximum of the grid is a real one, see best_is_valid.
    band : (minimum, maximum)
        Frequency band of the data in Hz, to add the theoretical array_response.
    all_beams : bool
        Add the Fisher ratio of all beams. This can take a lot of memory.
    pxpy : bool
        Add the Fisher ratio on a regular (px,py) grid.
    sampling_rate, starttime
        For arrays only. Without starttime, time is in seconds after the first sample.
    n_threads : int
        Number of threads. The default is that of OpenMP (OMP_NUM_THREADS).

    Returns
    -------
    xarray.Dataset
        With best_* for the beam with the highest Fisher ratio in each time window, the
        maximum Fisher ratio along each axis of the grid, and the best beam itself.
    """
    record, windows, beams, sponge, sponge_n = _setup(
        data, coordinates, window, overlap, grid, back_azimuth, trace_velocity, px, py,
        sponge, sponge_n, sampling_rate, starttime)
    n = windows.n
    n_c, n_b = beams.shape
    best, valid = ints(n), ints(n)
    fisher, sponge_max, measures = doubles(n), doubles(n), doubles(n, 5)
    max_b, max_c, best_beam = floats(n, n_b), floats(n, n_c), doubles(record.n_samples)
    everything = floats(n, n_c, n_b) if all_beams or pxpy else None

    call('bf_timefisher', *_common(record, windows), beams.code, beams.limits,
         sponge, sponge_n, int(n_threads), n_b, n_c, n,
         best, fisher, valid, sponge_max, measures, max_b, max_c, best_beam, everything)

    ds = _dataset('timefisher', 'Melton & Bailey, 1957 - https://doi.org/10.1190/1.1438390',
                  record, windows, beams)
    _add(ds, 'best_Fisher_ratio', ('time',), fisher)
    _add_best(ds, ('time',), beams, best, valid)
    _add_grid(ds, 'Fisher_ratio', ('time',), beams, max_b, max_c, everything, all_beams, pxpy)
    if sponge:
        _add(ds, 'Fisher_ratio_sponge', ('time',), sponge_max)
    _add_measures(ds, record, measures, best_beam)
    if band is not None:
        _add_response(ds, record, beams, band)
    return _finish(ds)


def ccts(data, coordinates, *, window, overlap=50, oversampling=1,
         back_azimuth=(0, 358, 2), trace_velocity=(300, 450, 5), grid=None, px=None, py=None,
         sponge=None, sponge_n=101, all_beams=False, pxpy=False,
         sampling_rate=None, starttime=None, n_threads=0):
    """
    Cross-correlation Trace Stacking (Gibbons et al., 2015)

    The beams are stacks of the cross-correlation functions of all sensor pairs. Their
    Fisher ratio has names with ccts, such as best_ccts. best_Fisher_ratio is that of the
    data themselves for the same beam, as for the other methods.

    oversampling is the interpolation factor of the cross-correlation functions. See
    timefisher for the other parameters and the result.
    """
    oversampling = get_count('oversampling', oversampling, 1)
    record, windows, beams, sponge, sponge_n = _setup(
        data, coordinates, window, overlap, grid, back_azimuth, trace_velocity, px, py,
        sponge, sponge_n, sampling_rate, starttime)

    delays = np.tensordot(record.offsets, np.stack([beams.px, beams.py]), axes=(0, 0))
    largest = np.ptp(delays, axis=0).max()
    if largest > windows.window/2:
        warnings.warn(f'window is shorter than twice the largest delay between two sensors '
                      f'({largest:.1f} s). Use longer windows to find arrivals with that delay.',
                      stacklevel=2)

    n = windows.n
    n_c, n_b = beams.shape
    best, valid = ints(n), ints(n)
    ratio, fisher, sponge_max, measures = doubles(n), doubles(n), doubles(n), doubles(n, 5)
    max_b, max_c, best_beam = floats(n, n_b), floats(n, n_c), doubles(record.n_samples)
    everything = floats(n, n_c, n_b) if all_beams or pxpy else None

    call('bf_ccts', *_common(record, windows), oversampling, beams.code, beams.limits,
         sponge, sponge_n, int(n_threads), n_b, n_c, n,
         best, ratio, fisher, valid, sponge_max, measures, max_b, max_c, best_beam, everything)

    ds = _dataset('ccts', 'Gibbons et al., 2015 - https://doi.org/10.1785/0220140230',
                  record, windows, beams)
    _add(ds, 'best_ccts', ('time',), ratio)
    _add(ds, 'best_Fisher_ratio', ('time',), fisher)
    ds.best_Fisher_ratio.attrs['long_name'] = 'Fisher ratio of the data for the best beam'
    _add_best(ds, ('time',), beams, best, valid)
    _add_grid(ds, 'ccts', ('time',), beams, max_b, max_c, everything, all_beams, pxpy)
    if sponge:
        _add(ds, 'ccts_sponge', ('time',), sponge_max)
    _add_measures(ds, record, measures, best_beam)
    return _finish(ds)


def tdoa(data, coordinates, *, window, overlap=50, oversampling=1, robust=False,
         sampling_rate=None, starttime=None, n_threads=0):
    """
    Time Difference of Arrival (Szuberla & Olson, 2004)

    There is no slowness grid: the slowness follows from the time lags between the sensors.
    The names of the results are the same as for the other methods, such as
    best_back_azimuth, with uncertainties and measures of the quality in addition.

    Parameters
    ----------
    oversampling : int
        Interpolation factor of the cross-correlation functions.
    robust : bool
        Leave out sensor pairs with a time lag that does not fit a plane wave.

    See timefisher for the other parameters.
    """
    oversampling = get_count('oversampling', oversampling, 1)
    record = get_record(data, coordinates, sampling_rate, starttime)
    windows = get_windows(record, window, overlap)
    if np.linalg.matrix_rank(record.offsets - record.offsets[:, :1], tol=1e-3) < 2:
        raise ValueError('the sensors are on one line')

    n = windows.n
    names = ('best_px', 'best_py', 'best_Fisher_ratio', 'mccm', 'misfit', 'sigma', 'Q',
             'back_azimuth_uncertainty', 'trace_velocity_uncertainty')
    values = {name: doubles(n) for name in names}
    n_used, azimuth, velocity = ints(n), doubles(n), doubles(n)
    measures, best_beam = doubles(n, 5), doubles(record.n_samples)

    call('bf_tdoa', *_common(record, windows), oversampling, bool(robust), int(n_threads), n,
         *values.values(), n_used, azimuth, velocity, measures, best_beam)

    ds = _dataset('tdoa', 'Szuberla & Olson, 2004 - https://doi.org/10.1121/1.1635407',
                  record, windows)
    ds.attrs['robust'] = int(bool(robust))
    _add(ds, 'best_Fisher_ratio', ('time',), values.pop('best_Fisher_ratio'))
    _add(ds, 'best_back_azimuth', ('time',), azimuth)
    _add(ds, 'best_trace_velocity', ('time',), velocity)
    for name, value in values.items():
        _add(ds, name, ('time',), value)
    _add(ds, 'number_of_pairs', ('time',), n_used)
    for name in ('best_Fisher_ratio', 'best_back_azimuth', 'best_trace_velocity', 'best_px', 'best_py'):
        text = ds[name].attrs['long_name'].replace(f' {AT_BEST}', '')
        ds[name].attrs['long_name'] = text.replace('highest Fisher ratio of all beams', 'Fisher ratio')
    _add_measures(ds, record, measures, best_beam)
    return _finish(ds)


def freqfisher(data, coordinates, *, window, overlap=50, frequency, step=0.02, averaging=10, octave=None,
               back_azimuth=(0, 355, 5), trace_velocity=(300, 450, 10), grid=None, px=None, py=None,
               sponge=None, sponge_n=101, all_beams=False, pxpy=False,
               sampling_rate=None, starttime=None, n_threads=0):
    """
    Frequency-domain (F-K) Fisher detector (Smart & Flinn, 1971)

    The results are for each time window and frequency band.

    Parameters
    ----------
    frequency : (minimum, maximum)
        Frequency range in Hz. The minimum must be at least 1/window.
    step, averaging : float, int
        averaging frequencies, step Hz apart, are averaged. The bands are step x averaging
        wide, which should be several times 1/window to have effect.
    octave : int
        Use 1/octave octave bands instead. averaging is then not used, and step is made
        smaller if the narrowest band needs that.

    See timefisher for the other parameters. The array_response is always included.
    """
    record, windows, beams, sponge, sponge_n = _setup(
        data, coordinates, window, overlap, grid, back_azimuth, trace_velocity, px, py,
        sponge, sponge_n, sampling_rate, starttime)

    averaging = get_count('averaging', averaging, 1)
    octave = 0 if octave is None else get_count('octave', octave, 1)
    if np.shape(frequency) != (2,) or not 0 < frequency[0] < frequency[1]:
        raise ValueError('frequency must be (minimum, maximum), in Hz')
    if frequency[0] < (1 - 1e-6)/windows.window:
        raise ValueError(f'the lowest frequency must be at least 1/window = {1/windows.window:.4g} Hz')
    if not step > 0:
        raise ValueError('step must be positive')
    options = (float(frequency[0]), float(frequency[1]), float(step), averaging, octave)

    n_band, true_step = ints(1), doubles(1)
    call('bf_bands', record.sampling_rate, windows.binsize, *options, 0, n_band, true_step,
         doubles(1), doubles(1, 2), ints(1))
    n_f = int(n_band[0])
    if n_f < 1:
        raise ValueError('the frequency range is smaller than one frequency band')
    centre, bounds, n_freq = doubles(n_f), doubles(n_f, 2), ints(n_f)
    call('bf_bands', record.sampling_rate, windows.binsize, *options, n_f, n_band, true_step,
         centre, bounds, n_freq)

    n = windows.n
    n_c, n_b = beams.shape
    best, valid, reference = ints(n, n_f), ints(n, n_f), ints(1)
    fisher, sponge_max, power = doubles(n, n_f), doubles(n, n_f), doubles(n, n_f)
    max_b, max_c, response = floats(n, n_f, n_b), floats(n, n_f, n_c), floats(n_f, n_c, n_b)
    everything = floats(n, n_f, n_c, n_b) if all_beams or pxpy else None

    call('bf_freqfisher', *_common(record, windows), *options, beams.code, beams.limits,
         sponge, sponge_n, int(n_threads), n_b, n_c, n_f, n,
         best, fisher, valid, sponge_max, power, max_b, max_c, reference, response, everything)

    dims = ('time', 'frequency')
    ds = _dataset('freqfisher', 'Smart & Flinn, 1971, Geophysical Journal', record, windows, beams)
    ds.attrs['frequency_step_Hz'] = round(float(true_step[0]), 6)
    ds.attrs['frequency_bands'] = f'1/{octave} octave' if octave else 'fixed width'
    _add_coordinate(ds, 'frequency', centre)
    ds['frequency_bounds'] = (('frequency', 'nv'), bounds)
    ds.frequency.attrs['bounds'] = 'frequency_bounds'
    _add(ds, 'number_of_frequencies', ('frequency',), n_freq)
    _add(ds, 'best_Fisher_ratio', dims, fisher)
    _add_best(ds, dims, beams, best, valid)
    _add(ds, 'best_power', dims, power*fisher/(fisher + record.n_sensors - 1))
    _add(ds, 'sensor_power', dims, power)
    _add_grid(ds, 'Fisher_ratio', dims, beams, max_b, max_c, everything, all_beams, pxpy)
    if sponge:
        _add(ds, 'Fisher_ratio_sponge', dims, sponge_max)
    _add(ds, 'array_response', ('frequency', *beams.names), response)
    _describe_response(ds, beams, int(reference[0]))
    return _finish(ds)


# Shared parts

def _setup(data, coordinates, window, overlap, grid, back_azimuth, trace_velocity, px, py,
           sponge, sponge_n, sampling_rate, starttime):
    record = get_record(data, coordinates, sampling_rate, starttime)
    windows = get_windows(record, window, overlap)
    beams = get_grid(grid, back_azimuth, trace_velocity, px, py)
    return record, windows, beams, *get_sponge(beams, sponge, sponge_n)


def _common(record, windows):
    return (record.n_samples, record.n_sensors, record.sampling_rate, record.data, record.offsets,
            windows.window, windows.overlap)


def _dataset(method, reference, record, windows, beams=None):
    """
    Dataset with the attributes and coordinates that all methods have
    """
    ds = xr.Dataset(attrs={
        'Conventions': 'CF-1.8',
        'title': 'Array beamforming results',
        'source': method,
        'references': reference,
        'array_number_of_elements': record.n_sensors,
        'x_m': record.offsets[0] - record.offsets[0, 0],
        'y_m': record.offsets[1] - record.offsets[1, 0],
        'sampling_rate_Hz': record.sampling_rate,
        'binsize_s': windows.window,
        'overlap_percentage': 100 - round(100*windows.hop/windows.binsize)})
    if record.latitude is not None:
        ds.attrs['array_latitude_deg'] = record.latitude
        ds.attrs['array_longitude_deg'] = record.longitude
    if record.sensors is not None:
        ds.attrs['array_elements'] = ', '.join(record.sensors)

    ds = ds.assign_coords(time=('time', windows.centres(record)))
    ds.time.attrs['long_name'] = 'centre of the time window'
    if record.starttime is None:
        ds.time.attrs['units'] = 's'
    else:
        ds.time.attrs['standard_name'] = 'time'

    if beams is not None:
        c, b = beams.names
        _add_coordinate(ds, b, beams.axis_b)
        _add_coordinate(ds, c, beams.axis_c)
        others = ('back_azimuth', 'trace_velocity') if beams.square else ('px', 'py')
        for name in others:
            ds.coords[name] = ((c, b), getattr(beams, name), _attributes(name))
        if not beams.square:
            ds.coords['slowness'] = ((c,), 1/beams.axis_c,
                                     {'units': 's m-1', 'long_name': 'horizontal slowness'})
    return ds


def _finish(ds):
    """
    Settings for to_netcdf, to follow the CF conventions
    """
    now = datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
    ds.attrs['history'] = f'{now} beamforming.{ds.attrs["source"]} (Python)'
    for name in (*ds.coords, 'frequency_bounds'):
        if name not in ds.variables:
            continue
        ds[name].encoding['_FillValue'] = None
        if np.issubdtype(ds[name].dtype, np.datetime64):
            start = np.datetime_as_string(ds[name].values[0], unit='s').replace('T', ' ')
            ds[name].encoding.update(units=f'seconds since {start}', dtype='float64')
    return ds


def _attributes(name):
    units, text = VARIABLES.get(name) or VARIABLES[name.replace('ccts', 'Fisher_ratio')]
    if 'ccts' in name:
        text = text.replace('Fisher ratio', 'Fisher ratio of the cross-correlation functions')
    attributes = {'long_name': text}
    if units is not None:
        attributes['units'] = units
    return attributes


def _add(ds, name, dims, values):
    ds[name] = (dims, values, _attributes(name))


def _add_coordinate(ds, name, values):
    ds.coords[name] = ((name,), values, _attributes(name))


def _add_best(ds, dims, beams, best, valid):
    _add(ds, 'best_back_azimuth', dims, beams.back_azimuth.ravel()[best])
    _add(ds, 'best_trace_velocity', dims, beams.trace_velocity.ravel()[best])
    _add(ds, 'best_px', dims, beams.px.ravel()[best])
    _add(ds, 'best_py', dims, beams.py.ravel()[best])
    _add(ds, 'best_is_valid', dims, valid.astype(np.int8))
    ds.best_is_valid.attrs.update(flag_values=np.array([0, 1], dtype=np.int8),
                                  flag_meanings='not_valid valid')


def _add_grid(ds, name, dims, beams, max_b, max_c, everything, all_beams, pxpy):
    c, b = beams.names
    _add(ds, f'{name}_{b}', (*dims, b), max_b)
    _add(ds, f'{name}_{c}', (*dims, c), max_c)
    if all_beams or (pxpy and beams.square):        # the square grid is regular already
        _add(ds, name, (*dims, c, b), everything)
    if pxpy and not beams.square:
        px, py, beam = pxpy_beams(beams)
        _add_coordinate(ds, 'px_grid', px)
        _add_coordinate(ds, 'py_grid', py)
        values = everything.reshape(*everything.shape[:-2], -1)[..., beam]
        values[..., beam < 0] = np.nan
        _add(ds, f'{name}_pxpy', (*dims, 'py_grid', 'px_grid'), values)


def _add_measures(ds, record, measures, best_beam):
    for i, name in enumerate(MEASURES):
        _add(ds, name, ('time',), measures[:, i].copy())

    seconds = np.arange(record.n_samples)/record.sampling_rate
    if record.starttime is None:
        ds.coords['beam_time'] = (('beam_time',), seconds, {'units': 's'})
    else:
        ds.coords['beam_time'] = (('beam_time',), record.starttime
                                  + np.rint(1e9*seconds).astype('timedelta64[ns]'))
    ds.beam_time.attrs['long_name'] = 'time of the samples of the best beam'
    _add(ds, 'best_beam', ('beam_time',), best_beam)


def _add_response(ds, record, beams, band):
    """
    Theoretical array response, averaged over the band in steps of at most 0.02 Hz
    """
    if np.shape(band) != (2,) or not 0 <= band[0] < band[1]:
        raise ValueError('band must be (minimum, maximum), in Hz')
    n_freq = max(50, int(np.ceil((band[1] - band[0])/0.02)))
    step = (band[1] - band[0])/n_freq
    response, reference = doubles(*beams.shape), ints(1)
    call('bf_array_response', record.n_sensors, record.offsets, beams.code, beams.limits,
         float(band[0] + 0.5*step), float(step), n_freq, response.size, reference, response)
    _add(ds, 'array_response', beams.names, response.astype(np.float32))
    _describe_response(ds, beams, int(reference[0]))
    ds.array_response.attrs.update(frequency_minimum_Hz=float(band[0]), frequency_maximum_Hz=float(band[1]))


def _describe_response(ds, beams, k):
    attributes = {'plane_wave_px_s_per_m': beams.px.ravel()[k],
                  'plane_wave_py_s_per_m': beams.py.ravel()[k]}
    if np.isfinite(beams.trace_velocity.ravel()[k]):
        attributes['plane_wave_back_azimuth_deg'] = beams.back_azimuth.ravel()[k]
        attributes['plane_wave_trace_velocity_mps'] = beams.trace_velocity.ravel()[k]
    ds.array_response.attrs.update({key: float(value) for key, value in attributes.items()})
