# Synthetic pulse in coherent noise

Synthetic data for the 16 elements of infrasound array DIA, with the following signals:

1. Coherent noise from 300 deg (WNW), propagating with 350 m/s. This signal has a signal-to-noise
   ratio (SNR) of 1 and is coherent in the 0.2-0.3 Hz band.
2. A simple Ricker wavelet from 90 deg (E), propagating with 340 m/s. This signal has a peak
   amplitude of 10 Pa and is mostly coherent between 1.0-5.0 Hz.
3. Incoherent noise, added so that signal 1 has a SNR of 1.

- `data`: waveforms as MiniSEED files, in SDS structure. The data are in Pa.
- `../NL.DIA.xml`: the station inventory (StationXML)

The detectability of signal 2 can be enhanced with a frequency filter (`bandpass`), or by 'beaming'
in its direction, which corresponds to a wavenumber filter: `azimuth_range='45./135./1.0'`.
