"""
Python interface to the Fortran beamforming routines

The functions run in memory on an ObsPy Stream with its Inventory, or on NumPy arrays,
and return an xarray Dataset:

    timefisher   Time-domain Fisher detector
    ccts         Cross-correlation Trace Stacking
    tdoa         Time Difference of Arrival
    freqfisher   Frequency-domain (F-K) Fisher detector

Build the Fortran library first, with ``./configure && make python`` in the main folder.
"""
from ._methods import ccts, freqfisher, tdoa, timefisher
from ._tools import best_beam_trace

__all__ = ['timefisher', 'ccts', 'tdoa', 'freqfisher', 'best_beam_trace']
