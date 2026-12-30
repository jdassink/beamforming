# Bidirectional duct at IMS station I48TN, see README.md
# A setting for one method only gets the name of the method in front, e.g. ccts_overlap

array_name='IM.I48TN'
inventory='../IM.I48TN.xml'
data='data'                 # root directory, SDS structure

starttime='2011-01-17T00:00:00'
endtime='2011-01-18T00:00:00'

deconvolution='gain'         # 'none' if your data are in Pa already
skip_elements=''
srate='20'

# Time windows [s] and [%]
binsize='30'
overlap='50'

# Filter, and frequency bands of freqfisher and tfreqfisher (fmin/fmax/fstep/averaging).
# The bands are fstep x averaging wide, which should be several times 1/binsize.
bandpass='0.1/1.0'
spectral_band='0.05/9.0/0.01/5'

# Slowness grid
azimuth_range='0./359./0.5'
appvel_range='300.0/450.0/2.5'
grid_type='tele'
grid_return='max'

# Exceptions
# - timefisherCDF: write all beams, also on a regular (px,py) grid
timefisherCDF_grid_return='all'
timefisherCDF_options='--pxpy'

# - tdoa: leave out sensor pairs that do not fit a plane wave. It is fast, so more
#   overlap is possible
tdoa_options='--robust'
tdoa_overlap='95'

# - ccts and freqfisher: fewer beams, to limit the run time and file size. Longer windows are
#   needed for narrow frequency bands, for the microbaroms
ccts_azimuth_range='0./358./2.0'
ccts_appvel_range='300.0/450.0/5.0'

freqfisher_binsize='100'
freqfisher_azimuth_range='0./355./5.0'
freqfisher_appvel_range='300.0/450.0/10.0'

tfreqfisher_binsize='100'
