"""Times a few dsp_support.evm functions against their NumPy equivalents."""
import timeit

import numpy as np
from dsp_support import evm

N = 16384
rng = np.random.default_rng(1)
a = rng.standard_normal(N).astype(np.float32)   # EVM wants float32 ...
b = rng.standard_normal(N).astype(np.float32)
c = (rng.standard_normal(N) + 1j*rng.standard_normal(N)).astype(np.complex64)
d = (rng.standard_normal(N) + 1j*rng.standard_normal(N)).astype(np.complex64)
s = np.complex64(0.6 - 1.3j)  # a complex64 scalar keeps NumPy in complex64


def us(stmt):
    """Best of 5, microseconds per call."""
    t = timeit.repeat(stmt, number=200, repeat=5, globals=globals())
    return min(t)/200*1e6


print(f"EVM path: {evm.opt_level()}")
print(f"{N} elements, us per call:      EVM     NumPy")
print(f"  mult (float)           {us('evm.mult(a, b)'):8.2f}  {us('a*b'):8.2f}")
print(f"  mult (complex)         {us('evm.mult(c, d)'):8.2f}  {us('c*d'):8.2f}")
print(f"  mults (complex scale)  {us('evm.mults(c, d, s)'):8.2f}  "
      f"{us('c*d*s'):8.2f}")
print(f"  mag_sq                 {us('evm.mag_sq(c)'):8.2f}  "
      f"{us('c.real**2 + c.imag**2'):8.2f}")
print(f"  exp                    {us('evm.exp(a)'):8.2f}  "
      f"{us('np.exp(a)'):8.2f}")
print(f"  dotp (complex)         {us('evm.dotp(c, d)'):8.2f}  "
      f"{us('np.dot(c, d)'):8.2f}")
print(f"  norm_sq (complex)      {us('evm.norm_sq(c)'):8.2f}  "
      f"{us('np.vdot(c, c).real'):8.2f}")
print(f"  agc (complex)          {us('evm.agc(c, 1.0, 1.0, 0.99)'):8.2f}"
      "  (no NumPy equivalent)")
print(f"  call overhead (len 1)  {us('evm.mult(a[:1], b[:1])'):8.2f}"
      f"  {us('a[:1]*b[:1]'):8.2f}")
