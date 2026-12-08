"""EVM (efficient vector math): SIMD kernels from include/evm.h.

The arrays must be 1-D, C-contiguous and float32 or complex64; others raise
a TypeError rather than being copied (convert once with x.astype(np.float32)
or np.ascontiguousarray(x)).  Each call runs the AVX-512, AVX2, AVX or
default version of the kernel, whichever the CPU supports (opt_level() says
which).

    from dsp_support import evm
    y = evm.mult(a, b)
    out, avg = evm.agc(x, avg, desired, coeff)   # pass avg to the next call
"""
# The compiled functions; Python-side helpers go below
from ._evm import *  # noqa: F401,F403
