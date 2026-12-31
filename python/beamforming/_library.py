"""
Loading of the Fortran library, and conversion of the arguments
"""
import ctypes
import os
import threading
from functools import lru_cache
from pathlib import Path

import numpy as np

# The FFTW planner cannot be used by several threads at the same time
_lock = threading.Lock()


@lru_cache(maxsize=None)
def load():
    """
    Return the library. The environment variable BEAMFORMING_LIB overrides its location
    """
    default = Path(__file__).with_name('libbeamforming.so')
    path = Path(os.environ.get('BEAMFORMING_LIB', default))
    if not path.exists():
        raise ImportError(f'{path} not found. Run "./configure && make python" in '
                          'the main folder of the beamforming repository.')
    return ctypes.CDLL(str(path))


def call(name, *args):
    """
    Call a Fortran routine

    int and float are passed by value, arrays as pointers, and None as null pointer.
    """
    converted = []
    for arg in args:
        if arg is None:
            converted.append(ctypes.c_void_p(None))
        elif isinstance(arg, np.ndarray):
            if not arg.flags['C_CONTIGUOUS'] or \
               arg.dtype not in (np.float64, np.float32, np.int32):
                raise TypeError(f'{name}: unsupported array')
            converted.append(arg.ctypes.data_as(ctypes.c_void_p))
        elif isinstance(arg, (bool, int, np.integer)):
            converted.append(ctypes.c_int(int(arg)))
        else:
            converted.append(ctypes.c_double(float(arg)))

    routine = getattr(load(), name)
    routine.restype = None
    with _lock:
        routine(*converted)


def ints(*shape):
    return np.zeros(shape, dtype=np.int32)


def doubles(*shape):
    return np.zeros(shape, dtype=np.float64)


def floats(*shape):
    return np.zeros(shape, dtype=np.float32)
