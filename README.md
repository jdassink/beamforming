# beamforming

Array processing routines written in Fortran 90. 

These algorithms have been designed and implemented previously by other scientists and have been documented in the literature. I have included a set of references that I am familiar with, along with the description of each algorithm. Please do refer to these papers when using the algorithms. 

A short explanation of the routines is included below. More information on the usage can be found by executing the program. Some (basic) knowledge of data processing and UNIX computing is assumed.

--

All programs can be compiled with the GNU Fortran and Intel compilers (gfortran/ifort), by invoking the typical ``make`` command. Individual programs can be compiled by invoking ``make [program name]``, e.g. ``make timefisher``. The program uses the Fastest Fourier Transform in the West version 3 (FFTW3) which can be downloaded on http://www.fftw.org. Make sure to change the INCLUDE and LIB_INC environmental variables in the ``Makefile`` to link to the FFTW3 headers and library files on your computer. The ``CPU`` optimization tag should match the CPU architecture of your computer.

The algorithms work on detrended and band-pass filtered waveforms. The data is to be formatted either in binary SAC format or plain ASCII (two columns showing time and sample value). Signal processing tools to obtain such waveforms include Seismic Analysis Code (SAC; http://ds.iris.edu/ds/nodes/dmc/software/downloads/SAC/101-6a/) and Obspy (www.obspy.org). For now, the order of stations in the stationtable file must match the order of input files.

--

I have included a few example cases to get familiar with the algorithms. Both synthetic and real data cases are included. The datasets are described in their respective folders, and [`examples/README.md`](examples/README.md) explains how to run them. If you do have questions, feel free to ask.

Have fun beamforming!
Jelle

---

**timefisher**

Time-Domain Fisher detector (Melton and Bailey, 1957). A detailed decription of ``timefisher`` can be found in Evers, 2008.

A beamforming technique for the detection of coherent waveforms from array recordings. The detector seeks for coherent signals over a grid of plane wave parameters, i.e. back azimuth and apparent velocity. The detection of a signal is based on the evaluation of a Fisher ratio. The probability of detection can be estimated through the statistical framework of Fisher statistics. Moreover, a SNR value can be estimated from the Fisher ratio. Array recordings up to one day (with typical sample rates on the order of 100 Hz) can be processed by application of a sliding window with a certain overlap. The window size in seconds and overlap in seconds can be specified from the command line.

The user can design the back azimuth and apparent velocity grid over which the beamforming is done. There are several options. The ``tele`` option sets up a linearly spaced apparent velocity & back azimuth grid (a 'cylindrical' slowness grid) and is the recommended choice. Single beams can also be computed. The ``local`` option spaces apparent velocities above 450 m/s logarithmically and is useful for nearby infrasound but also the joint observation of seismic and infrasonic waves. 

Moreover, it is common to focus on the dominant source of energy within a time windows. The ``max`` option outputs the apparent velocity and back azimuth corresponding to the maximum Fisher ratio in the grid. The ``all`` option outputs the full slowness grid. Concurrent sources can be displayed in this sense.

**freqfisher**

Frequency-Domain Fisher detector (Smart and Flinn, 1971). A detailed decription of ``freqfisher`` can be found in Evers, 2008.

This algorithm estimates the aforementioned parameters in discrete frequency bands. The user can specify the frequency band and averaging over frequency bands. Note that this algorithm works on raw unfiltered data as well as the estimation occurs in the frequency domain.

The frequency bands are ``f_step`` x ``f_averaging`` wide. Averaging smooths the Fisher ratio if this is several times the frequency resolution of a time window, 1/binsize: for example 0.2 Hz for windows of 30 s. Wider bands are better for broadband signals, narrower bands for signals with a single frequency. The option ``--octave=3`` uses 1/3 octave bands instead, which are wider at higher frequencies.

The output is a NetCDF file (CF conventions) with the best beam and the Fisher ratio as function of time and frequency. ``freqfisher`` and ``timefisherCDF`` need the netCDF-Fortran library.

**tdoa**

Time-difference of arrival (e.g., Szuberla and Olson, 2004), estimates back azimuth and apparent velocity from time-delays that are estimated from cross-correlation functions of sensor pairs, including 95% uncertainty bounds.

**ccts**

Cross-correlation Trace Stacking algorithm (e.g., Gibbons, 2015), beamforms pair-wise cross-correlation functions over a horizontal grid of slowness values. This algorithm can be considered as a cross-over between ``timefisher`` and ``tdoa``.

--

# Python interface

``timefisher``, ``ccts``, ``tdoa`` and ``freqfisher`` can also be called from Python, for example in a notebook. They work in memory, without SAC files or station tables, and return an xarray Dataset. The netCDF library is not needed for this.

```
./configure && make python
pip install -e python
```

```python
from beamforming import timefisher, ccts, tdoa, freqfisher

# st: ObsPy Stream, corrected and filtered. inv: ObsPy Inventory
ds = timefisher(st, inv, window=12, overlap=90, back_azimuth=(0, 359, 1), trace_velocity=(300, 450, 5))
ds.best_back_azimuth.where(ds.best_is_valid == 1).plot(x='time')

ds = tdoa(st, inv, window=12, overlap=90, robust=True)
ds = freqfisher(st, inv, window=30, overlap=90, frequency=(0.05, 10), octave=3)

# or with NumPy arrays: data (sensors, samples), and east and north offsets (sensors, 2) in m
ds = timefisher(data, offsets, sampling_rate=40, window=12)
```

See ``help(timefisher)`` for all options, and [`examples/python_interface.ipynb`](examples/python_interface.ipynb) for an example. Run ``make python`` again after changes in the Fortran code, and then restart Python.

--

# bibliography

Assink, J. D., G. Averbuch, P. S. M. Smets, and L. G. Evers (2016), On the infrasound detected from the 2013 and 2016 DPRK's underground nuclear tests, Geophys. Res. Lett., 43, 3526–3533, https://doi.org/10.1002/2016GL068497 

Evers, L.G. (2008), "The inaudible symphony: On the detection and source identification of atmospheric infrasound", Ph.D Thesis, Delft University of Technology, https://repository.tudelft.nl/islandora/object/uuid%3A4de38d6f-8f68-4706-bf34-4003d3dff0ce

Evers, L.G., J D Assink, P SM Smets (2018); Infrasound from the 2009 and 2017 DPRK rocket launches, Geophysical Journal International, Volume 213, Issue 3, 1 June 2018, Pages 1785–1791, https://doi.org/10.1093/gji/ggy092

Gibbons, S.J., Vladimir Asming, Lars Eliasson, Andrei Fedorov, Jan Fyen, Johan Kero, Elena Kozlovskaya, Tormod Kværna, Ludwik Liszka, Sven Peter Näsholm, Tero Raita, Michael Roth, Timo Tiira, Yuri Vinogradov; The European Arctic: A Laboratory for Seismoacoustic Studies. Seismological Research Letters ; 86 (3): 917–928. doi: https://doi.org/10.1785/0220140230

Melton, B.S. and L. F. Bailey (1957). ”MULTIPLE SIGNAL CORRELATORS.” GEOPHYSICS, 22(3), 565-588.
https://doi.org/10.1190/1.1438390

Smart, E. and Flinn, E. A. (1971), Fast Frequency‐Wavenumber Analysis and Fisher Signal Detection in Real‐Time Infrasonic Array Data Processing. Geophysical Journal of the Royal Astronomical Society, 26: 279-284. http://dx.doi.org/10.1111/j.1365-246X.1971.tb03401.x

Szuberla, C. and J. Olson (2004), "Uncertainties associated with parameter estimation in atmospheric infrasound arrays", The Journal of the Acoustical Society of America 115:1, 253-258, https://doi.org/10.1121/1.1635407
