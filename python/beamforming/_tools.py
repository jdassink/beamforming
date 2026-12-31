"""
Functions on the results
"""
import numpy as np


def best_beam_trace(ds):
    """
    Best beam of timefisher, ccts or tdoa, as ObsPy Trace
    """
    from obspy import Trace, UTCDateTime

    if 'best_beam' not in ds:
        raise ValueError('this Dataset has no best_beam')
    header = {'sampling_rate': ds.attrs['sampling_rate_Hz'], 'station': 'BEAM'}
    start = ds.beam_time.values[0]
    if np.issubdtype(ds.beam_time.dtype, np.datetime64):
        header['starttime'] = UTCDateTime(ns=int(start.astype('datetime64[ns]').astype(np.int64)))
    return Trace(ds.best_beam.values.copy(), header)


def pxpy_beams(grid):
    """
    Regular (px,py) grid that covers the beams, and the nearest beam of each point

    As make_pxpy_grid in sa_netcdf.f90, although points that are exactly between two beams
    can have the other one. The beam is -1 for points outside the beams.
    """
    azimuth, velocity = grid.axis_b, grid.axis_c
    d_azimuth, d_velocity = grid.limits[2], grid.limits[5]

    step = max(np.radians(d_azimuth)/velocity.max(), 2/velocity.min()/400)
    axes = [np.linspace(p.min(), p.max(), int(np.floor((p.max() - p.min())/step + 0.5)) + 1)
            for p in (grid.px, grid.py)]
    px, py = np.meshgrid(*axes)
    size = np.hypot(px, py)
    origin = size < 1e-10
    v = np.where(origin, np.inf, 1/np.where(origin, 1, size))

    # nearest back azimuth, over the edge of the circle too
    distance = np.full(px.shape, np.inf)
    ib = np.zeros(px.shape, dtype=int)
    angle = np.degrees(np.arctan2(px, py))
    for i, value in enumerate(azimuth):
        d = np.abs((value - angle + 180) % 360 - 180)
        closer = d < distance
        distance[closer], ib[closer] = d[closer], i

    ic = np.abs(velocity[:, None, None] - np.where(origin, 0, v)).argmin(axis=0)
    # half the distance to the neighbouring trace velocity
    gaps = np.diff(velocity)
    below = np.concatenate([[d_velocity], gaps])[ic]
    above = np.concatenate([gaps, [d_velocity]])[ic]
    half = 0.5*np.where(v > velocity[ic], above, below)

    inside = ~origin & (distance <= 0.501*d_azimuth) & (np.abs(velocity[ic] - v) <= 1.001*half)
    return *axes, np.where(inside, ic*len(azimuth) + ib, -1)
