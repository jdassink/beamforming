# Synthetic pulse in incoherent noise

Synthetic data for the 16 elements of infrasound array DIA, with the following signals:

1. A simple Ricker wavelet from 90 deg (E), propagating with 340 m/s. This signal has a peak
   amplitude of 10 Pa and is mostly coherent between 1.0-5.0 Hz.
2. Incoherent noise with an amplitude of 1.0 Pa.

- `data`: waveforms as MiniSEED files, in SDS structure. The data are in Pa.
- `../NL.DIA.xml`: the station inventory (StationXML)
