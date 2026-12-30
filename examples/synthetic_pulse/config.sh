# Synthetic pulse in incoherent noise, see README.md
# A setting for one method only gets the name of the method in front, e.g. ccts_overlap

array_name='NL.DIA'
inventory='../NL.DIA.xml'
data='data'                 # root directory, SDS structure

starttime='2007-01-01T00:00:00'
endtime='2007-01-01T00:30:00'

deconvolution='none'
skip_elements=''
srate='40'

# Time windows [s] and [%]
binsize='20'
overlap='90'

# Filter, and frequency bands of freqfisher and tfreqfisher (fmin/fmax/fstep/averaging).
# The bands are fstep x averaging wide, which should be several times 1/binsize.
bandpass='0.1/5.0'
spectral_band='0.05/10.0/0.02/10'

# Slowness grid
azimuth_range='0./359./1.0'
appvel_range='300.0/400.0/5.0'
grid_type='tele'
grid_return='max'

# Exceptions
# - timefisherCDF: write all beams, also on a regular (px,py) grid
timefisherCDF_grid_return='all'
timefisherCDF_options='--pxpy'

# - tdoa: leave out sensor pairs that do not fit a plane wave
tdoa_options='--robust'

# - ccts and freqfisher: fewer windows and beams, to limit the run time and file size
ccts_overlap='50'
ccts_azimuth_range='0./358./2.0'

freqfisher_binsize='30'
freqfisher_overlap='50'
freqfisher_azimuth_range='0./355./5.0'
freqfisher_appvel_range='300.0/400.0/10.0'

tfreqfisher_binsize='30'
tfreqfisher_overlap='50'
