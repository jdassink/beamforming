# Bidirectional duct at IMS station I48TN

One day of infrasound recordings of IMS station I48TN in Tunisia, 17 January 2011. It is the
dataset of the following paper:

> Assink, J. D., R. Waxler, P. Smets, and L. G. Evers (2014), Bidirectional infrasonic ducts
> associated with sudden stratospheric warming events, J. Geophys. Res. Atmos., 119, 1140-1153,
> https://doi.org/10.1002/2013JD021062

A minor sudden stratospheric warming in January 2011 led to a bidirectional duct (bi-duct) in the
middle atmosphere. As a result, microbaroms from the Mediterranean and from the Atlantic Ocean
could be observed in the same period.

## Data

The waveforms and the station inventory are not part of this repository. The data are available
through the [virtual Data Exploitation Centre (vDEC)](https://www.ctbto.org/specials/vdec/) of the
CTBTO. To run this example, add:

- `data`: the waveforms, in SDS structure (or a symbolic link: `ln -s /path/to/sds data`)
- `../IM.I48TN.xml`: the station inventory (StationXML)

Use `deconvolution='gain'` or `'response'` in `config.sh` for data in counts, and `'none'` for data
that are in Pa already.
