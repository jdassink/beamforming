# File: run_biduct.sh

# This example uses one day of infrasound recordings of IMS station I48TN in Tunisia,
# 17 January 2011. It is the dataset of the following paper:

#   Assink, J. D., R. Waxler, P. Smets, and L. G. Evers (2014), Bidirectional infrasonic
#   ducts associated with sudden stratospheric warming events, J. Geophys. Res. Atmos.,
#   119, 1140-1153, https://doi.org/10.1002/2013JD021062

# A minor sudden stratospheric warming in January 2011 led to a bidirectional duct (bi-duct)
# in the middle atmosphere. As a result, microbaroms from the Mediterranean and from the
# Atlantic Ocean could be observed in the same period.

# The waveforms and the station inventory are not part of this repository. The data are
# available through the virtual Data Exploitation Centre (vDEC) of the CTBTO:
# https://www.ctbto.org/specials/vdec/

# Before running this script, set 'inventory' and 'data' below to the StationXML file and to
# the root directory of the waveforms (SDS structure).

# To process the full day with 30 second time windows with 50% overlap:

script=../../python/array_process.py
array_name='IM.I48TN'
inventory='../IM.I48TN.xml'
deconvolution='gain' # or 'response', or 'none' if the data are in Pa already
skip_elements=''

starttime='2011-01-17T00:00:00'
endtime='2011-01-18T00:00:00'

tbinsize='30'
overlap='50'
bandpass='0.1/1.0'

data='../../../../examples/real_data/biduct/data'
srate='20'

azimuth_range='0./359./0.5'
appvel_range='300.0/450.0/2.5'
grid_type='tele'
grid_return='max'

#Time-domain Fisher
${script} \
    -n ${array_name} -m timefisher \
    -st ${starttime} -et ${endtime} \
    -bs ${tbinsize} -ov ${overlap} \
    -fr ${bandpass} -inv ${inventory} \
    -th ${azimuth_range} -ct ${appvel_range} \
    -gt ${grid_type} -gr ${grid_return} \
    -dr ${data} -fs ${srate} -el ${skip_elements} \
    -decon ${deconvolution} -v

# You can further enhance detectability of one of the signals by applying a frequency filter and/or
# by 'beaming' in its direction (this corresponds to a wavenumber filter). For example, for signals
# from the east, it is possible to limit the back azimuth angles to 45-135 degrees:

# azimuth_range='45./135./1.0'

# #Time-domain Fisher
# ${script} \
#     -n ${array_name} -m timefisher \
#     -st ${starttime} -et ${endtime} \
#     -bs ${tbinsize} -ov ${overlap} \
#     -fr ${bandpass} -inv ${inventory} \
#     -th ${azimuth_range} -ct ${appvel_range} \
#     -gt ${grid_type} -gr ${grid_return} \
#     -dr ${data} -fs ${srate} -el ${skip_elements} \
#     -decon ${deconvolution}

# -------------------------------------------------------------------------------------------------
# Another method is the use of time-delay of arrival processing.
# The method relies on time-differences between sensor pairs to
# estimate the back azimuth and trace (apparent) velocity in a
# least-squares sense. This method works better with larger time windows

tbinsize='30'
overlap='95'

${script} \
    -n ${array_name} -m tdoa \
    -st ${starttime} -et ${endtime} \
    -bs ${tbinsize} -ov ${overlap} \
    -fr ${bandpass} -inv ${inventory} \
    -dr ${data} -fs ${srate} -el ${skip_elements} \
    -decon ${deconvolution}

# -------------------------------------------------------------------------------------------------

# Next step is Fisher FK analysis, to analyse the coherence as a function of time and frequency.
# The following script analyses in windows of 30 seconds with 50% overlap, over a band from
# 0.05-10 Hz, with spectral steps of 0.005 Hz. The results are averaged over 10 frequency bands.

fbinsize='30'
overlap='95'
spectral_band='0.05/10.0/0.005/10'

# # FK+ Fisher (script uses beamforming results from timefisher)
# ${script} \
#     -n ${array_name} -m tfreqfisher \
#     -st ${starttime} -et ${endtime} \
#     -bs ${fbinsize} -ov ${overlap} \
#     -fr ${spectral_band} -inv ${inventory} \
#     -dr ${data} -fs ${srate} -el ${skip_elements} \
#     -decon ${deconvolution} -tdm timefisher

# # FK Fisher (script beamforms over grid specified above)
# ./array_process.py \
#     -n ${array_name} -m freqfisher \
#     -st ${starttime} -et ${endtime} \
#     -bs ${fbinsize} -ov ${overlap} \
#     -fr ${spectral_band} -inv ${inventory} \
#     -th ${azimuth_range} -ct ${appvel_range} \
#     -gt ${grid_type} \
#     -dr ${data} -fs ${srate} -el ${skip_elements} \
#     -decon ${deconvolution}

