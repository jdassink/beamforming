"""
Colours and layout of the figures
"""
from contextlib import contextmanager

CMAP = 'magma_r'                    # Fisher ratio and array response
CMAP_AZIMUTH = 'twilight'

# These go with magma
DARK = '#3b0f70'                    # total power, Fisher ratio, waveforms
SIGNAL = '#de4968'
NOISE = '0.45'
SENSORS = '0.75'
SHADE = '0.85'                      # background, and range of the noise
SELECTED = '#009e9e'                # the selected time, frequency and beam

TITLE_SIZE = 9


@contextmanager
def style():
    import matplotlib.pyplot as plt

    with plt.ioff(), plt.rc_context({'font.size': 9, 'axes.titlesize': TITLE_SIZE, 'legend.fontsize': 7.5,
                                     'axes.linewidth': 0.6}):
        yield


def update_layout(figure):
    """
    Find the positions of the axes. This is not done for every drawing, as it is slow
    """
    figure.set_layout_engine('constrained')
    figure.draw_without_rendering()
    figure.set_layout_engine('none')
