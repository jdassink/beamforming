"""
Fisher ratio above which a detection is statistically significant
"""
import numpy as np

# The Fisher ratio varies faster with slowness than the array response, so there are more
# independent beams than main lobes of the response. This number is from simulations of noise.
BEAMS_PER_LOBE = 20


def significance_level(results, probability=0.99):
    """
    Highest Fisher ratio of all beams that incoherent noise stays below with this probability

    For one beam, the Fisher ratio of noise has an F-distribution with K and K(N-1) degrees
    of freedom, for N sensors. K is 2 x bandwidth x length of the time window. The best beam
    is the highest of many, so its Fisher ratio is higher. With M independent beams, all of
    them stay below the level with the given probability if each does with probability^(1/M).

    The level is for a single time window (and frequency): with 0.99, about 1 in 100 windows
    with only noise is above it. Noise that is coherent between the sensors can be higher.

    Parameters
    ----------
    results : xarray.Dataset
        Result of timefisher, with band=(minimum, maximum), or of freqfisher.
    probability : float

    Returns
    -------
    float for timefisher, or an array with a value for each frequency for freqfisher
    """
    from scipy.stats import f

    if not 0 < probability < 1:
        raise ValueError('the probability must be between 0 and 1, for example 0.99')
    if 'array_response' not in results:
        raise ValueError('the significance needs the frequency band of the data: use '
                         'band=(minimum, maximum) in timefisher')
    n_sensors = int(results.attrs['array_number_of_elements'])
    if 'frequency' in results.dims:
        degrees, n_beams = _degrees_frequency(results), _independent_beams(results.array_response)
    else:
        degrees, n_beams = _time_domain(results)
    single = probability**(1/n_beams)
    level = f.ppf(single, degrees, degrees*(n_sensors - 1))
    return level if 'frequency' in results.dims else float(level)


def _independent_beams(response):
    dims = [name for name in response.dims if name != 'frequency']
    n_beams = np.prod([response.sizes[name] for name in dims])
    in_lobe = (response >= 0.5*response.max(dims)).sum(dims).values
    return np.minimum(n_beams, BEAMS_PER_LOBE*n_beams/np.maximum(in_lobe, 1))


def _time_domain(results):
    """
    Degrees of freedom, and number of independent beams. If the noise is mainly at low
    frequencies, its effective bandwidth is smaller, and the main lobe is wider
    """
    window = float(results.attrs['binsize_s'])
    attributes = results.array_response.attrs
    band = attributes['frequency_minimum_Hz'], attributes['frequency_maximum_Hz']
    bandwidth = band[1] - band[0]
    n_beams = _independent_beams(results.array_response)
    if 'best_beam' in results:
        spectrum = _typical_spectrum(results.best_beam.values, float(results.attrs['sampling_rate_Hz']),
                                     window, band)
        if spectrum is not None:
            f, power, effective = spectrum
            bandwidth = min(bandwidth, effective)
            # the area of the main lobe is proportional to 1/f^2
            n_beams = n_beams*(f**2*power).sum()/power.sum()/(f**2).mean()
    return max(2*bandwidth*window, 2.0), max(n_beams, 1.0)


def _typical_spectrum(x, sampling_rate, window, band):
    """
    Frequencies, power spectrum S and effective bandwidth, (sum of S)^2 / sum of S^2

    The spectrum is the median of the windows, so that short signals have no influence.
    """
    n = min(max(int(round(window*sampling_rate)), 16), len(x))
    starts = np.arange(0, len(x) - n + 1, max(n//2, (len(x) - n)//2000, 1))
    pieces = np.stack([x[i:i + n] for i in starts])
    power = np.abs(np.fft.rfft((pieces - pieces.mean(axis=1, keepdims=True))*np.hanning(n)))**2
    power = power[power.sum(axis=1) > 0]
    f = np.fft.rfftfreq(n, 1/sampling_rate)
    inside = (f >= band[0]) & (f <= band[1])
    if len(power) < 5 or inside.sum() < 2:
        return None
    typical = np.median(power, axis=0)
    # the median of a few windows varies between the frequencies, which adds to the sum of S^2
    excess = 1 + 1.9/len(power)
    effective = sampling_rate/n*typical.sum()**2/(typical**2).sum()*excess
    return f[inside], typical[inside], effective


def _degrees_frequency(results):
    """
    2 for each independent frequency in the band. Neighbouring ones are correlated by the taper
    """
    window = float(results.attrs['binsize_s'])
    width = np.diff(results.frequency_bounds.values, axis=1)[:, 0]
    degrees = []
    for n, bandwidth in zip(results.number_of_frequencies.values.astype(int), width):
        lag = np.arange(1, n)*bandwidth/n*window
        # Fourier transform of the square of the Hann taper
        correlation = np.sinc(lag) + 2/3*(np.sinc(lag - 1) + np.sinc(lag + 1)) \
            + 1/6*(np.sinc(lag - 2) + np.sinc(lag + 2))
        degrees.append(2*n**2/(n + 2*((n - np.arange(1, n))*correlation**2).sum()))
    return np.array(degrees)
