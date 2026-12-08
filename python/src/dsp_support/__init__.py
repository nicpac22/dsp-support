"""dsp-support: speed-optimized SIMD DSP functions.

Modules:
    evm     efficient vector math (the kernels in include/evm.h)

The functions take 1-D, C-contiguous float32 or complex64 NumPy arrays.
"""
from . import evm

__all__ = ["evm"]
