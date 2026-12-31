"""
Tests of the interactive viewer, without a notebook
"""
import numpy as np
import pytest

matplotlib = pytest.importorskip('matplotlib')
pytest.importorskip('ipywidgets')
matplotlib.use('Agg')

from matplotlib.backend_bases import KeyEvent, MouseEvent  # noqa: E402

from beamforming import (beam_spectra, custom_scatter, explore, freqfisher,  # noqa: E402
                         plot_beam_spectra, significance_level, timefisher)
from beamforming._input import get_record  # noqa: E402
from beamforming._mesh import INTERPOLATIONS, Mesh  # noqa: E402
from beamforming._viewer import Explorer  # noqa: E402

OFFSETS = np.array([[0, 0], [240, -120], [350, -280], [-170, -1180], [-390, -1180], [-1110, -310]], float)
SQUARE = dict(px=(-0.004, 0.004, 0.0004), py=(-0.004, 0.004, 0.0004))
OPTIONS = dict(sampling_rate=20, window=10, overlap=50, starttime='2020-01-01')


@pytest.fixture(autouse=True)
def close_figures():
    yield
    matplotlib.pyplot.close('all')


@pytest.fixture(scope='module')
def data():
    return np.random.default_rng(0).normal(size=(len(OFFSETS), 1200))


def click(explorer, ax, x, y):
    canvas = explorer.figure.canvas
    position = ax.transData.transform((x, y))
    canvas.callbacks.process('button_press_event', MouseEvent('button_press_event', canvas, *position, button=1))


@pytest.mark.parametrize('grid', [{}, SQUARE])
def test_time(data, grid):
    ds = timefisher(data, OFFSETS, all_beams=True, band=(0.5, 4), **OPTIONS, **grid)
    explorer = Explorer(ds, fk=True)
    assert explorer.i_time == int(ds.best_Fisher_ratio.values.argmax())
    click(explorer, explorer.left_axes[1], explorer.times[3], 1)
    assert explorer.i_time == explorer.time_slider.value == 3

    # the response is the same as that of the Fortran code
    reference = [ds.array_response.attrs[f'plane_wave_p{c}_s_per_m'] for c in 'xy']
    k = int(np.argmin(np.hypot(explorer.px - reference[0], explorer.py - reference[1])))
    np.testing.assert_allclose(explorer._response(k), ds.array_response, atol=0.01)


@pytest.mark.parametrize('grid', [{}, SQUARE])
def test_frequency(data, grid, tmp_path):
    ds = freqfisher(data, OFFSETS, frequency=(0.2, 5), octave=3, all_beams=True, **OPTIONS, **grid)
    pytest.importorskip('netCDF4')
    ds.to_netcdf(tmp_path/'results.nc')
    import xarray as xr
    with xr.open_dataset(tmp_path/'results.nc') as stored:
        explorer = Explorer(stored, time='2020-01-01T00:00:20', frequency=1)
        assert (explorer.i_time, float(explorer.current.frequency)) == (3, 1)
        click(explorer, explorer.left_axes[0], explorer.times[5], 2.0)
        assert (explorer.i_time, float(explorer.current.frequency)) == (5, 2)
        canvas = explorer.figure.canvas
        canvas.callbacks.process('key_press_event', KeyEvent('key_press_event', canvas, 'right'))
        assert explorer.i_time == 6
        explorer.frequency_slider.value = 0
        assert explorer.i_frequency == 0


def test_all_beams_needed(data):
    with pytest.raises(ValueError, match='all_beams'):
        Explorer(timefisher(data, OFFSETS, **OPTIONS), fk=True)


def test_spectra(data):
    """
    Without averaging over frequency, freqfisher has the same values
    """
    ds = freqfisher(data, OFFSETS, frequency=(0.5, 5), step=0.1, averaging=1, **OPTIONS)
    for selected in (ds.isel(time=2, frequency=10), ds.isel(time=7, frequency=30)):
        spectra = beam_spectra(data, OFFSETS, sampling_rate=20, starttime='2020-01-01', window=10,
                               time=selected.time.values, px=float(selected.best_px),
                               py=float(selected.best_py))
        at = spectra.sel(frequency=float(selected.frequency), method='nearest')
        np.testing.assert_allclose(at.Fisher_ratio, selected.best_Fisher_ratio, rtol=1e-6)
        np.testing.assert_allclose(at.total_power, selected.sensor_power, rtol=1e-6)
        np.testing.assert_allclose(at.signal_power, selected.best_power, rtol=1e-6)
    assert len(plot_beam_spectra(spectra, band=(1, 2)).axes) == 4


def test_spectra_in_viewer(data):
    ds = freqfisher(data, OFFSETS, frequency=(0.2, 5), octave=3, all_beams=True, **OPTIONS)
    explorer = Explorer(ds, record=get_record(data, OFFSETS, 20, '2020-01-01'))
    for i_time in (0, 4, ds.sizes['time'] - 1):
        explorer.select_index(i_time, 5)
        assert explorer.spectra_plot.bands[0].get_x() == pytest.approx(ds.frequency_bounds.values[5, 0])
    canvas = explorer.figure.canvas
    x, y = explorer.spectra_plot.axes[2].transData.transform((2.0, 1))
    canvas.callbacks.process('button_press_event', MouseEvent('button_press_event', canvas, x, y, button=1))
    assert float(explorer.current.frequency) == 2


def test_colormap_and_size(data):
    ds = timefisher(data, OFFSETS, all_beams=True, **OPTIONS, **SQUARE)
    explorer = Explorer(ds, cmap='bone', size=(10, 5))
    assert tuple(explorer.figure.get_size_inches()) == (10, 5)
    assert all(mesh.get_cmap().name == 'bone' for mesh in explorer.colour_meshes)
    explorer.cmap_menu.value = 'viridis'
    assert all(mesh.get_cmap().name == 'viridis' for mesh in explorer.colour_meshes)
    explorer.figure.set_size_inches(14, 7)
    explorer.figure.canvas.draw()


def test_event(data):
    ds = timefisher(data, OFFSETS, **OPTIONS)
    event = dict(time='2019-12-31T23:30:00', distance=600, back_azimuth=45)
    explorer = Explorer(ds, event=event, minimum=1, units='Pa')
    assert not explorer.fk_shown
    np.testing.assert_allclose(explorer.times, 1800 + (ds.time - ds.beam_time[0])/np.timedelta64(1, 's'))
    # the ticks are at the travel times of the celerities in the labels
    axis = explorer.celerity_axis.xaxis
    for tick in axis.get_major_locator()():
        assert float(axis.get_major_formatter()(tick, 0)) == pytest.approx(600/tick, rel=0.01)
    explorer.minimum_slider.value = 2.5
    assert len(explorer.points[2].get_offsets()) == (
        (ds.best_Fisher_ratio >= 2.5) & (ds.best_is_valid == 1)).sum()
    with pytest.raises(ValueError, match='distance'):
        Explorer(ds, event=dict(time='2019-12-31', latitude=50, longitude=5))
    assert not hasattr(Explorer(ds), 'celerity_axis')


def test_event_position():
    obspy = pytest.importorskip('obspy')
    from beamforming._event import get_source
    from obspy.core.event import Event, Origin
    time = obspy.UTCDateTime(2020, 1, 1)
    event = Event(origins=[Origin(time=time, latitude=53, longitude=5)])
    for item in (event, dict(time=time, latitude=53, longitude=5)):
        source = get_source(item, 52, 5)
        assert source.distance == pytest.approx(111.3, abs=0.1)
        assert source.back_azimuth % 360 == pytest.approx(0, abs=1e-6)


def test_scatter(data):
    ds = timefisher(data, OFFSETS, **OPTIONS)
    explorer = Explorer(ds, minimum=2, below=True)
    valid = ds.best_is_valid.values == 1
    detections = valid & (ds.best_Fisher_ratio.values >= 2)
    points = explorer.points[2]
    assert len(points.get_offsets()) == detections.sum()
    assert (np.diff(points.get_array()) >= 0).all()                 # higher values on top
    # an outline and markers, for the low and for the other values
    assert [len(layer.get_offsets()) for layer in explorer.layers[:4]] == \
        2*[(valid & ~detections).sum()] + 2*[detections.sum()]
    explorer.below_box.value = False
    assert len(explorer.layers) == 6


def test_custom_scatter():
    ax = matplotlib.pyplot.figure().add_subplot()
    x = np.arange(5)
    points = custom_scatter(x, x, ax, c=[3, 1, 5, 2, 4], s=[30, 10, 50, 20, 40], vmin=2, cmap='magma_r', label='a')
    np.testing.assert_array_equal(points.get_array(), [2, 3, 4, 5])
    np.testing.assert_array_equal(points.get_sizes(), [20, 30, 40, 50])
    assert len(ax.collections) == 4 and len(ax.get_legend_handles_labels()[1]) == 1
    custom_scatter(x, x, ax)
    custom_scatter(x, x, ax, c=0, vmin=1)


def test_significance():
    pytest.importorskip('scipy')
    noise = np.random.default_rng(1).normal(size=(len(OFFSETS), 60000))
    options = dict(sampling_rate=20, window=10, overlap=0, **SQUARE)
    ds = timefisher(noise, OFFSETS, band=(0.1, 10), **options)
    level = significance_level(ds, 0.9)
    assert 0.03 < (ds.best_Fisher_ratio > level).mean() < 0.2
    assert significance_level(ds, 0.99) > level
    explorer = Explorer(ds, significance=0.9)
    assert explorer.level_lines[0].get_ydata()[0] == level
    explorer.level_box.value = False
    assert not explorer.level_lines[0].get_visible()

    ds = freqfisher(noise, OFFSETS, frequency=(0.2, 5), octave=3, **options)
    above = ds.best_Fisher_ratio > significance_level(ds, 0.9)
    assert 0.01 < above.mean() < 0.2
    Explorer(ds, significance=True, fk=False)
    record = get_record(noise, OFFSETS, 20, None)
    Explorer(ds, significance=True, fk=False, record=record).figure.canvas.draw()
    with pytest.raises(ValueError, match='band'):
        significance_level(timefisher(noise, OFFSETS, **options))


@pytest.mark.parametrize('name', INTERPOLATIONS)
def test_interpolation(name):
    ax = matplotlib.pyplot.figure().add_subplot()
    x, y = np.arange(9), np.geomspace(1, 10, 7)
    values = np.add.outer(np.arange(6.0), 2*np.arange(8.0))
    mesh = Mesh(ax, x, y, values, 'magma_r', interpolation=name, log_y=True)
    new = mesh.mesh.get_array()
    assert values.min() <= new.min() <= new.max() <= values.max()
    if name in ('bilinear', 'bicubic'):             # exact for a plane, away from the edges
        n = len(new)//6
        rows, columns = np.arange(2*n, 4*n), np.arange(2*n, 6*n)
        plane = np.add.outer((rows + 0.5)/n - 0.5, 2*((columns + 0.5)/n - 0.5))
        np.testing.assert_allclose(new[2*n:4*n, 2*n:6*n], plane)
    values[2, 3] = np.nan                           # stays empty, without effect on the others
    mesh.update(values, None)
    new = mesh.mesh.get_array()
    assert new.mask.mean() == pytest.approx(1/values.size) and np.isfinite(new.compressed()).all()


@pytest.mark.parametrize('grid', [{}, SQUARE])
def test_interpolation_in_viewer(data, grid):
    for ds in (timefisher(data, OFFSETS, all_beams=True, band=(0.5, 4), **OPTIONS, **grid),
               freqfisher(data, OFFSETS, frequency=(0.2, 5), octave=3, all_beams=True, **OPTIONS, **grid)):
        explorer = Explorer(ds, fk=True, interpolation='bilinear')
        limits = [ax.get_xlim() + ax.get_ylim() for ax in explorer.figure.axes]
        for name in ('nearest', 'bicubic'):
            explorer.interpolation_menu.value = name
            explorer.select_index(3)
            explorer.figure.canvas.draw()
            assert all(mesh.interpolation == name for mesh in explorer.meshes)
        assert limits[:2] == [ax.get_xlim() + ax.get_ylim() for ax in explorer.figure.axes[:2]]
    with pytest.raises(ValueError, match='bilinear'):
        Explorer(ds, interpolation='smooth')


def test_beam_spectra_option(data):
    ds = timefisher(data, OFFSETS, **OPTIONS)
    options = dict(sampling_rate=20, starttime='2020-01-01')
    assert explore(ds, data, OFFSETS, **options).spectra_plot is None
    explorer = explore(ds, data, OFFSETS, beam_spectra=True, **options)
    assert len(explorer.spectra_plot.axes) == 4
    with pytest.raises(ValueError, match='needs the data'):
        explore(ds, beam_spectra=True)


def test_aligned_labels(data):
    ds = freqfisher(data, OFFSETS, frequency=(0.2, 5), octave=3, all_beams=True, **OPTIONS)
    figure = Explorer(ds).figure
    figure.canvas.draw()
    for part in figure.subfigs[1:]:
        axes = part.get_axes()
        for column in ([ax for ax in axes if ax.get_subplotspec() is not None],
                       [ax for ax in axes if ax.get_subplotspec() is None]):
            assert np.ptp([ax.yaxis.label.get_window_extent().x0 for ax in column]) < 1
