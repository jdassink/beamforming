"""
Input of the routines: waveforms, sensor positions, time windows and slowness grid
"""
from dataclasses import dataclass

import numpy as np

from ._library import call, doubles, ints

GRID_TYPES = {'tele': 0, 'local': 1, 'square': 2}

# Highest trace velocity of the linear part of the local grid (linear_max in sa_array.f90)
LOCAL_LINEAR_MAX = 550.0


@dataclass
class Record:
    data: np.ndarray                # (sensor, sample)
    offsets: np.ndarray             # (east/north, sensor), in m
    sampling_rate: float
    starttime: np.datetime64 = None
    sensors: list = None
    latitude: float = None          # of the first sensor
    longitude: float = None

    @property
    def n_sensors(self):
        return self.data.shape[0]

    @property
    def n_samples(self):
        return self.data.shape[1]


def get_record(data, coordinates, sampling_rate=None, starttime=None):
    """
    Check the input, and convert it to a Record
    """
    if hasattr(data, 'traces'):
        if sampling_rate is not None or starttime is not None:
            raise ValueError('sampling_rate and starttime are only for NumPy arrays; '
                             'a Stream has its own')
        record = _from_stream(data, coordinates)
    else:
        record = _from_arrays(data, coordinates, sampling_rate, starttime)

    if record.n_sensors < 3:
        raise ValueError(f'at least 3 sensors are needed, not {record.n_sensors}')
    if not np.isfinite(record.data).all():
        raise ValueError('the data have NaN or infinite values')
    if not np.isfinite(record.offsets).all():
        raise ValueError('the coordinates have NaN or infinite values')
    return record


def _from_stream(st, coordinates):
    if len(st) == 0:
        raise ValueError('the Stream is empty')
    ids = [tr.id for tr in st]
    if len(set(ids)) < len(ids):
        raise ValueError('the Stream has several traces for the same channel; '
                         'merge them first, e.g. with st.merge(fill_value="interpolate")')
    if any(np.ma.is_masked(tr.data) for tr in st):
        raise ValueError('the Stream has gaps; fill them first, e.g. with '
                         'st.split() and st.merge(fill_value="interpolate")')

    stats = st[0].stats
    if any(abs(tr.stats.sampling_rate/stats.sampling_rate - 1) > 1e-6 for tr in st):
        raise ValueError('the traces have different sampling rates')
    start = max(tr.stats.starttime for tr in st)
    if any(start - tr.stats.starttime > 0.5*stats.delta for tr in st):
        raise ValueError(f'the traces start at different times; use st.trim() with a '
                         f'start time of {start} or later')

    # As the programs do, use the length of the shortest trace
    n_samples = min(tr.stats.npts for tr in st)
    data = np.array([np.ma.getdata(tr.data)[:n_samples] for tr in st], dtype=np.float64)
    record = Record(data, None, float(stats.sampling_rate),
                    np.datetime64(stats.starttime.ns, 'ns'), ids)

    if hasattr(coordinates, 'get_coordinates'):
        _positions_from_inventory(record, coordinates, stats.starttime)
    else:
        record.offsets = _check_offsets(coordinates, len(ids))
    return record


def _positions_from_inventory(record, inv, time):
    from obspy.signal.util import util_geo_km

    positions = []
    for seed_id in record.sensors:
        try:
            position = inv.get_coordinates(seed_id, time)
        except Exception as error:
            raise ValueError(f'{seed_id} is not in the inventory at {time}') from error
        positions.append((position['longitude'], position['latitude']))

    record.longitude, record.latitude = positions[0]
    record.offsets = 1e3*np.array([util_geo_km(*positions[0], *position)
                                   for position in positions]).T.copy(order='C')


def _from_arrays(data, coordinates, sampling_rate, starttime):
    data = np.array(data, dtype=np.float64, order='C')
    if data.ndim != 2:
        raise ValueError('data must have shape (sensors, samples)')
    if sampling_rate is None or not sampling_rate > 0:
        raise ValueError('sampling_rate is needed for NumPy arrays')
    if starttime is not None:
        if hasattr(starttime, 'ns'):            # UTCDateTime
            starttime = starttime.ns
            starttime = np.datetime64(starttime, 'ns')
        starttime = np.datetime64(starttime).astype('datetime64[ns]')
    return Record(data, _check_offsets(coordinates, len(data)), float(sampling_rate), starttime)


def _check_offsets(coordinates, n_sensors):
    offsets = np.asarray(coordinates, dtype=np.float64)
    if offsets.shape != (n_sensors, 2):
        raise ValueError(f'coordinates must be an Inventory, or an array of shape ({n_sensors}, 2) '
                         'with the east and north offsets of the sensors in m')
    return offsets.T.copy(order='C')


@dataclass
class Windows:
    window: float
    overlap: int
    binsize: int
    hop: int
    n: int

    def centres(self, record):
        """
        Centre of the time windows: datetime64, or seconds if there is no start time
        """
        seconds = (np.arange(self.n)*self.hop + self.binsize/2)/record.sampling_rate
        if record.starttime is None:
            return seconds
        return record.starttime + np.rint(1e9*seconds).astype('timedelta64[ns]')


def get_windows(record, window, overlap):
    if int(overlap) != overlap or not 0 <= overlap <= 99:
        raise ValueError('overlap must be a whole number from 0 to 99 (%)')
    if round(window*record.sampling_rate) < 2:
        raise ValueError('window is shorter than two samples')
    duration = record.n_samples/record.sampling_rate
    if window*record.sampling_rate > record.n_samples + 0.4:
        raise ValueError(f'window ({window} s) is longer than the data ({duration:.1f} s)')

    binsize, hop, n = ints(1), ints(1), ints(1)
    call('bf_windows', record.n_samples, record.sampling_rate, float(window), int(overlap),
         binsize, hop, n)
    return Windows(float(window), int(overlap), int(binsize[0]), int(hop[0]), int(n[0]))


@dataclass
class Grid:
    code: int
    limits: np.ndarray
    axis_b: np.ndarray              # back azimuth, or px
    axis_c: np.ndarray              # trace velocity, or py
    px: np.ndarray                  # of all beams, as the arrays below: (axis_c, axis_b)
    py: np.ndarray
    back_azimuth: np.ndarray
    trace_velocity: np.ndarray

    @property
    def square(self):
        return self.code == GRID_TYPES['square']

    @property
    def shape(self):
        return self.px.shape

    @property
    def names(self):
        return ('py', 'px') if self.square else ('trace_velocity', 'back_azimuth')


def get_grid(grid, back_azimuth, trace_velocity, px, py):
    """
    Slowness grid. The arguments are tuples of (minimum, maximum, step)
    """
    if px is not None or py is not None:
        if grid not in (None, 'square'):
            raise ValueError(f'px and py are for the square grid, not for {grid}')
        grid = 'square'
    grid = grid or 'tele'
    if grid not in GRID_TYPES:
        raise ValueError(f'grid must be one of {", ".join(GRID_TYPES)}')

    if grid == 'square':
        if px is None or py is None:
            raise ValueError('the square grid needs px and py: (minimum, maximum, step) in s/m')
        ranges = {'px': px, 'py': py}
    else:
        ranges = {'back_azimuth': back_azimuth, 'trace_velocity': trace_velocity}

    for name, value in ranges.items():
        if np.shape(value) != (3,) or not np.isfinite(value).all():
            raise ValueError(f'{name} must be (minimum, maximum, step)')
        if value[1] < value[0] or not value[2] > 0:
            raise ValueError(f'{name}: the maximum is below the minimum, or the step is not positive')
        if grid == 'square' and max(abs(value[0]), abs(value[1])) > 0.1:
            raise ValueError(f'{name} is larger than 0.1 s/m; is it in s/km?')
    if grid != 'square' and not trace_velocity[0] > 0:
        raise ValueError('trace_velocity must be positive')
    if grid == 'local' and not (trace_velocity[0] < LOCAL_LINEAR_MAX and
                                trace_velocity[1] > LOCAL_LINEAR_MAX + trace_velocity[2]):
        raise ValueError(f'the local grid needs trace velocities from below to above '
                         f'{LOCAL_LINEAR_MAX:g} m/s')

    limits = np.array([value for item in ranges.values() for value in item], dtype=np.float64)
    code = GRID_TYPES[grid]
    n_b, n_c = ints(1), ints(1)
    call('bf_grid_size', code, limits, n_b, n_c)
    n_b, n_c = int(n_b[0]), int(n_c[0])
    axis_b, axis_c = doubles(n_b), doubles(n_c)
    beams = [doubles(n_c, n_b) for _ in range(4)]
    call('bf_grid', code, limits, n_b, n_c, axis_b, axis_c, *beams)
    return Grid(code, limits, axis_b, axis_c, *beams)


def get_sponge(grid, sponge, sponge_n):
    if sponge is None or grid.square:
        return 0.0, 0
    if not sponge > 1:
        raise ValueError('sponge must be larger than 1')
    if int(sponge_n) != sponge_n or sponge_n < 3:
        raise ValueError('sponge_n must be a whole number of at least 3')
    return float(sponge), int(sponge_n)


def get_count(name, value, minimum):
    """
    Check a whole number
    """
    if int(value) != value or value < minimum:
        raise ValueError(f'{name} must be a whole number of at least {minimum}')
    return int(value)
