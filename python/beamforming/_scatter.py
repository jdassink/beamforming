"""
Scatter plot with an outline behind the markers
"""
import numpy as np

COLOUR_OPTIONS = ('cmap', 'norm', 'vmin', 'vmax')


def custom_scatter(x, y, ax=None, **kwargs):
    """
    Scatter with:
      - optional sorting by numeric `c` so higher values plot on top
      - optional special styling for points where c < vmin
      - outline drawn "behind" filled markers

    The options are those of Axes.scatter. Points with c < vmin are white with a gray outline,
    below the other points. Returns the filled markers, for example for a colorbar.
    """
    import matplotlib.pyplot as plt

    ax = plt.gca() if ax is None else ax
    x, y = np.ravel(x), np.ravel(y)
    ec = kwargs.pop('edgecolor', None)
    ec = kwargs.pop('edgecolors', 'k') if ec is None else ec
    c = kwargs.pop('c', 'k')
    s = kwargs.pop('s', None)

    # the outlines have no colormap, and must not be in a legend
    outline = {key: value for key, value in kwargs.items() if key not in (*COLOUR_OPTIONS, 'label')}

    def draw(points, face, edge, options):
        size = s if np.ndim(s) == 0 else np.ravel(s)[points]
        ax.scatter(x[points], y[points], s=size, c='none', edgecolor=edge, **outline)
        return ax.scatter(x[points], y[points], s=size, c=face, edgecolor='none', **options)

    if isinstance(c, str):
        return draw(slice(None), c, ec, outline | {key: kwargs[key] for key in ('label',) if key in kwargs})

    c = np.broadcast_to(np.ravel(c), x.shape)
    order = np.argsort(c, kind='stable')
    vmin = kwargs.get('vmin')
    if vmin is None and kwargs.get('norm') is not None:
        vmin = kwargs['norm'].vmin
    if vmin is not None:
        low = c[order] < vmin
        if low.any():
            draw(order[low], 'w', '0.5', outline)
        order = order[~low]
    return draw(order, c[order], ec, kwargs)
