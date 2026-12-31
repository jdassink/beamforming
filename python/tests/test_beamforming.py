"""
Tests of the Python interface: python -m pytest python/tests

The results are compared with a known signal and, if they are compiled, with the programs.
"""
import subprocess
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from beamforming import ccts, freqfisher, tdoa, timefisher

ROOT = Path(__file__).resolve().parents[2]
RATE = 40.0
AZIMUTH, VELOCITY = 120.0, 340.0
OFFSETS = np.array([[0, 0], [240, -120], [350, -280], [-170, -1180], [-390, -1180],
                    [-580, -1180], [-1110, -310], [-1050, -130], [-970, 100], [-500, -240]], float)
GRID = dict(back_azimuth=(0, 355, 5), trace_velocity=(300, 400, 10))
SQUARE = dict(px=(-0.004, 0.004, 0.0002), py=(-0.004, 0.004, 0.0002))


@pytest.fixture(scope='module')
def data():
    """
    Pulse at 50 s in noise; single precision, as in SAC files
    """
    slowness = np.array([np.sin(np.radians(AZIMUTH)), np.cos(np.radians(AZIMUTH))])/VELOCITY
    time = np.arange(100*RATE)/RATE
    # the slowness points towards the source: sensors on that side are reached first
    t = time - 50 + (OFFSETS @ slowness)[:, None]
    pulse = (1 - 2*(np.pi*1.5*t)**2)*np.exp(-(np.pi*1.5*t)**2)
    noise = np.random.default_rng(0).normal(scale=0.1, size=t.shape)
    return (pulse + noise).astype(np.float32)


@pytest.mark.parametrize('method, options', [
    (timefisher, GRID), (timefisher, SQUARE), (ccts, GRID), (tdoa, {}), (tdoa, {'robust': True}),
    (freqfisher, dict(frequency=(0.5, 5), step=0.05, averaging=10, **GRID)),
    (freqfisher, dict(frequency=(0.5, 5), octave=3, **GRID))])
def test_known_signal(data, method, options):
    ds = method(data, OFFSETS, sampling_rate=RATE, window=10, overlap=50, **options)
    if 'frequency' in ds.dims:
        ds = ds.sel(frequency=1.5, method='nearest')
    best = ds.isel(time=int(np.argmax(ds.best_Fisher_ratio.values)))
    assert abs(best.time - 50) <= 5
    assert abs(best.best_back_azimuth - AZIMUTH) <= 5
    assert abs(best.best_trace_velocity - VELOCITY) <= 10


@pytest.mark.parametrize('sponge', [None, 1.5])
@pytest.mark.parametrize('method', [timefisher, freqfisher])
def test_best_is_maximum(data, method, sponge):
    options = {'frequency': (0.5, 5)} if method is freqfisher else {}
    ds = method(data, OFFSETS, sampling_rate=RATE, window=10, all_beams=True, sponge=sponge,
                **GRID, **options)
    axes = ('back_azimuth', 'trace_velocity')
    np.testing.assert_allclose(ds.Fisher_ratio.max(axes), ds.best_Fisher_ratio, rtol=1e-6)
    np.testing.assert_array_equal(ds.Fisher_ratio.max(axes[0]), ds.Fisher_ratio_trace_velocity)
    np.testing.assert_array_equal(ds.Fisher_ratio.max(axes[1]), ds.Fisher_ratio_back_azimuth)


def write_files(folder, data):
    obspy = pytest.importorskip('obspy')
    files = []
    with open(folder/'array.dat', 'w') as f:
        for i, (east, north) in enumerate(OFFSETS):
            trace = obspy.Trace(data[i], {'sampling_rate': RATE, 'station': f'S{i:02d}',
                                          'starttime': obspy.UTCDateTime(2020, 2, 29, 23, 59, 30)})
            files.append(f'{i:02d}.sac')
            trace.write(str(folder/files[-1]), 'SAC')
            f.write(f'S{i:02d} {east} {north} 0 0 52.0 5.0\n')
    return files


@pytest.mark.parametrize('grid', [GRID, SQUARE])
@pytest.mark.parametrize('program', ['timefisherCDF', 'freqfisher'])
def test_same_as_program(data, tmp_path, program, grid):
    if not (ROOT/program).exists():
        pytest.skip(f'{program} is not compiled')
    files = write_files(tmp_path, data)
    limits = [str(value) for item in grid.values() for value in item]
    name = 'square' if 'px' in grid else 'tele'
    if program == 'freqfisher':
        bands, output = ['0.5', '5', '0.02', '10'], 'freqfisher.nc'
        function, options = freqfisher, dict(frequency=(0.5, 5), step=0.02, averaging=10)
    else:
        bands, output, function, options = [], 'timefisher.nc', timefisher, {}
    subprocess.run([ROOT/program, 'array.dat', '10', '50', *bands, *limits, name, 'all', *files],
                   cwd=tmp_path, check=True, stdout=subprocess.DEVNULL)
    expected = xr.load_dataset(tmp_path/output)

    # the sampling interval in SAC files has single precision
    ds = function(data, OFFSETS, sampling_rate=1/float(np.float32(1/RATE)),
                  starttime='2020-02-29T23:59:30', window=10, overlap=50, all_beams=True, **grid, **options)
    assert abs(ds.time.values - expected.time.values).max() < np.timedelta64(1, 'us')
    for name in expected.data_vars:
        np.testing.assert_allclose(ds[name], expected[name], rtol=1e-5, atol=1e-7, err_msg=name)


@pytest.mark.parametrize('change, message', [
    (dict(window=1000), 'longer than the data'),
    (dict(overlap=100), 'overlap'),
    (dict(sampling_rate=None), 'sampling_rate'),
    (dict(back_azimuth=(0, 360)), 'back_azimuth'),
    (dict(px=(-4, 4, 0.2), py=(-4, 4, 0.2)), 's/km'),
    (dict(sponge=0.5), 'sponge'),
    (dict(grid='global'), 'grid')])
def test_mistakes(data, change, message):
    with pytest.raises(ValueError, match=message):
        timefisher(data, OFFSETS, **{**dict(sampling_rate=RATE, window=10), **change})


def test_bad_data(data):
    options = dict(sampling_rate=RATE, window=10)
    with pytest.raises(ValueError, match='coordinates'):
        timefisher(data, OFFSETS[:-1], **options)
    with pytest.raises(ValueError, match='at least 3'):
        timefisher(data[:2], OFFSETS[:2], **options)
    with pytest.raises(ValueError, match='NaN'):
        timefisher(np.where(data > 0.5, np.nan, data), OFFSETS, **options)
    with pytest.raises(ValueError, match='one line'):
        tdoa(data, np.c_[np.arange(10)*100, np.arange(10)*50], **options)
