"""
Colour plot of values on a grid, with interpolation between the cells
"""
import numpy as np


def _cubic(x):
    return np.where(x < 1, 1.5*x**3 - 2.5*x**2 + 1, -0.5*x**3 + 2.5*x**2 - 4*x + 2)


# Name: (half width in cells, weight as a function of the distance in cells)
KERNELS = {
    'nearest': None,
    'bilinear': (1, lambda x: 1 - x),
    'bicubic': (2, _cubic),
    'hanning': (1, lambda x: 0.5 + 0.5*np.cos(np.pi*x)),
    'gaussian': (2, lambda x: np.exp(-2*x**2)),
    'lanczos': (3, lambda x: np.sinc(x)*np.sinc(x/3)),
}
INTERPOLATIONS = tuple(KERNELS)
MAX_FACTOR = 8                      # each cell is divided in at most 8 x 8 smaller cells
MAX_CELLS = 150000


class Mesh:
    """
    pcolormesh with one of INTERPOLATIONS

    Matplotlib can only do this for images on a regular grid. Here, the values are interpolated
    between the cells first, so that any grid is possible. It does not change the results.

    Parameters
    ----------
    x, y : arrays
        Edges of the cells.
    position : function
        Converts x and y to the coordinates in the plot, for other grids than x and y.
    log_y : bool
        Divide the cells on a logarithmic y axis.
    periodic : bool
        The first and last cells in the direction of x are next to each other.
    under : colour
        For values below the range of the colours.
    """
    def __init__(self, ax, x, y, values, cmap, norm=None, interpolation='nearest', position=None,
                 log_y=False, periodic=False, under=None):
        from matplotlib.cm import ScalarMappable

        self.ax, self.x, self.y = ax, np.asarray(x, float), np.asarray(y, float)
        self.position, self.log_y, self.periodic, self.under = position, log_y, periodic, under
        self.values = np.asarray(values, float)
        self.colours = ScalarMappable(norm)         # for the colorbar, as mesh is replaced
        self.mesh = None
        self.set_cmap(cmap)
        self.set_interpolation(interpolation)

    def set_interpolation(self, name):
        check_interpolation(name)
        shape = self.values.shape
        factor = 1
        if KERNELS[name] is not None:
            factor = int(np.clip(np.sqrt(MAX_CELLS/self.values.size), 1, MAX_FACTOR))
        self.weights = None
        if factor > 1:
            self.weights = (_weights(shape[0], factor, *KERNELS[name]),
                            _weights(shape[1], factor, *KERNELS[name], self.periodic))
            self.nearest = [np.repeat(np.arange(n), factor) for n in shape]
        x = _divide(self.x, factor)
        y = np.exp(_divide(np.log(self.y), factor)) if self.log_y else _divide(self.y, factor)
        if self.position is not None:
            x, y = self.position(*np.meshgrid(x, y))

        limits = self.ax.get_xlim(), self.ax.get_ylim()
        if self.mesh is not None:
            self.mesh.remove()
        self.mesh = self.ax.pcolormesh(x, y, self._interpolate(), cmap=self.colours.get_cmap(),
                                       norm=self.colours.norm, rasterized=True)
        if hasattr(self, 'interpolation'):
            self.ax.set(xlim=limits[0], ylim=limits[1])
        self.interpolation = name

    def _interpolate(self):
        if self.weights is None:
            return np.ma.masked_invalid(self.values)
        rows, columns = self.weights
        valid = np.isfinite(self.values)
        values = rows @ np.where(valid, self.values, 0) @ columns.T
        if not valid.all():
            with np.errstate(divide='ignore', invalid='ignore'):
                values /= rows @ valid.astype(float) @ columns.T
            values[~valid[np.ix_(*self.nearest)]] = np.nan
        if valid.any():
            # bicubic and lanczos can go outside the range of the values
            values = np.clip(values, self.values[valid].min(), self.values[valid].max())
        return np.ma.masked_invalid(values)

    def update(self, values, norm):
        self.values = np.asarray(values, float)
        self.colours.set_norm(norm)
        self.mesh.set(array=self._interpolate(), norm=norm)

    def get_cmap(self):
        return self.colours.get_cmap()

    def set_cmap(self, cmap):
        from matplotlib import colormaps

        cmap = colormaps[cmap] if isinstance(cmap, str) else cmap
        if self.under is not None:
            cmap = cmap.with_extremes(under=self.under)
        self.colours.set_cmap(cmap)
        if self.mesh is not None:
            self.mesh.set_cmap(cmap)


def check_interpolation(name):
    if name not in KERNELS:
        raise ValueError(f'interpolation must be one of {", ".join(INTERPOLATIONS)}')


def _divide(edges, factor):
    n = len(edges) - 1
    return np.interp(np.arange(n*factor + 1)/factor, np.arange(n + 1), edges)


def _weights(n, factor, half_width, kernel, periodic=False):
    """
    Matrix that interpolates n values to the centres of n x factor smaller cells
    """
    centres = (np.arange(n*factor) + 0.5)/factor - 0.5
    weights = np.zeros((n*factor, n))
    first = np.floor(centres).astype(int) - half_width + 1
    for k in range(2*half_width):
        index = first + k
        distance = np.abs(centres - index)
        weight = np.where(distance < half_width, kernel(distance), 0)
        index = index % n if periodic else np.clip(index, 0, n - 1)
        np.add.at(weights, (np.arange(n*factor), index), weight)
    return weights/weights.sum(axis=1, keepdims=True)
