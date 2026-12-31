"""
Python interface to the Fortran beamforming routines

The functions run in memory on an ObsPy Stream with its Inventory, or on NumPy arrays,
and return an xarray Dataset:

    timefisher   Time-domain Fisher detector
    ccts         Cross-correlation Trace Stacking
    tdoa         Time Difference of Arrival
    freqfisher   Frequency-domain (F-K) Fisher detector

explore shows the results of timefisher and freqfisher interactively in a notebook, and
beam_spectra compares the spectra of a beam and the noise. significance_level is the Fisher
ratio above which a detection is statistically significant.

Build the Fortran library first, with ``./configure && make python`` in the main folder.
"""
from ._methods import ccts, freqfisher, tdoa, timefisher
from ._scatter import custom_scatter
from ._significance import significance_level
from ._spectra import beam_spectra, plot_beam_spectra
from ._tools import best_beam_trace
from ._viewer import explore

__all__ = ['timefisher', 'ccts', 'tdoa', 'freqfisher', 'best_beam_trace', 'explore',
           'beam_spectra', 'plot_beam_spectra', 'significance_level', 'custom_scatter']
