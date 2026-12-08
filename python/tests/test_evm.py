"""Checks dsp_support.evm against NumPy.

Runs under pytest ("pytest python/tests") or on its own
("python python/tests/test_evm.py"); either way it tests the installed
package, not the source folder.
"""
import contextlib

import numpy as np
from dsp_support import evm

# lengths around the 4/8/16-element registers, plus empty
LENGTHS = [0, 1, 7, 8, 15, 16, 17, 33, 1000]
rng = np.random.default_rng(20260927)


def real(n):
    return rng.standard_normal(n).astype(np.float32)


def cplx(n):
    return (rng.standard_normal(n) + 1j*rng.standard_normal(n)).astype(
        np.complex64)


@contextlib.contextmanager
def raises(exc):
    """Like pytest.raises, so the file also runs without pytest."""
    try:
        yield
    except exc:
        return
    raise AssertionError(f"{exc.__name__} not raised")


def test_opt_level():
    assert evm.opt_level() in ("AVX512", "AVX2", "AVX", "SSE4.2",
                               "SIMD Disabled")


def test_mult():
    for n in LENGTHS:
        a, b, c, d = real(n), real(n), cplx(n), cplx(n)
        out = evm.mult(a, b)
        assert out.dtype == np.float32 and out.shape == (n,)
        assert np.array_equal(out, a*b)              # true multiply: exact
        out = evm.mult(c, d)
        assert out.dtype == np.complex64
        np.testing.assert_allclose(out, c*d, rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(evm.mult(a, c), a*c, rtol=1e-6)


def test_mults():
    # a Python float or complex scale picks the overload; EVM gets it as a
    # float32 or complex64, so the references use those values
    s, cs = 0.7, 0.6 - 1.3j
    s32, cs64 = float(np.float32(s)), complex(np.complex64(cs))
    for n in LENGTHS:
        a, b, c, d = real(n), real(n), cplx(n), cplx(n)
        c128 = c.astype(np.complex128)
        for x, y, sc, ref in ((a, b, s, a.astype(np.float64)*b*s32),
                              (c, d, s, c128*d*s32),
                              (c, a, s, c128*a*s32),
                              (c, d, cs, c128*d*cs64),
                              (c, a, cs, c128*a*cs64)):
            out = evm.mults(x, y, sc)
            assert out.dtype == x.dtype and out.shape == (n,)
            np.testing.assert_allclose(out, ref, rtol=1e-5, atol=1e-6)
    # any kind of number works as the scale; NumPy complex scalars must keep
    # their imaginary part
    c, d, a = cplx(9), cplx(9), real(9)
    for sc in (np.complex64(cs), np.complex128(cs), cs):
        np.testing.assert_allclose(evm.mults(c, d, sc), c*d*cs64, rtol=1e-5,
                                   atol=1e-6)
        np.testing.assert_allclose(evm.mults(c, a, sc), c*a*cs64, rtol=1e-5,
                                   atol=1e-6)
    for sc in (np.float32(s), np.float64(s), s):
        np.testing.assert_allclose(evm.mults(a, a, sc), a*a*s32, rtol=1e-6)
    assert evm.mults(a, a, 2).dtype == np.float32
    for sc in (cs, np.complex64(cs)):
        with raises(TypeError):
            evm.mults(a, a, sc)            # no real*real with complex scale
    with raises(TypeError):
        evm.mults(a, c, s)                 # the real array goes second


def test_norm_sq():
    # every term is positive, so measure against the sum itself, within the
    # bound for a float sum of n terms (2n for complex), plus a rounding
    u = 2.0**-24
    for n in LENGTHS:
        a, c = real(n), cplx(n)
        ref = np.sum(a.astype(np.float64)**2)
        assert abs(evm.norm_sq(a) - ref) <= (n + 2)*u*ref
        ref = np.sum(np.abs(c.astype(np.complex128))**2)
        assert abs(evm.norm_sq(c) - ref) <= (2*n + 2)*u*ref
    assert evm.norm_sq(real(0)) == 0 and evm.norm_sq(cplx(0)) == 0


def test_mag_sq():
    for n in LENGTHS:
        c = cplx(n)
        out = evm.mag_sq(c)
        assert out.dtype == np.float32
        np.testing.assert_allclose(out, np.abs(c)**2, rtol=1e-6)


def test_exp():
    for n in LENGTHS:
        a = 10*real(n)
        np.testing.assert_allclose(evm.exp(a), np.exp(a), rtol=1e-6)


def test_dotp():
    # a reduction can cancel, so measure the error against sum(|terms|)
    for n in LENGTHS:
        a, b, c, d = real(n), real(n), cplx(n), cplx(n)
        terms = a.astype(np.float64)*b
        assert abs(evm.dotp(a, b) - terms.sum()) <= 1e-6*np.abs(terms).sum()
        terms = c.astype(np.complex128)*d
        assert abs(evm.dotp(c, d) - terms.sum()) <= 1e-6*np.abs(terms).sum()
    assert evm.dotp(real(0), real(0)) == 0


def agc_ref(x, avg, desired, coeff, eps=0.0):
    """The default version's loop, one element at a time, in float64."""
    out = np.empty_like(x)
    for i, v in enumerate(x):
        avg = coeff*avg + (1 - coeff)*abs(v)**2
        out[i] = v*np.sqrt(desired/max(avg, eps))
    return out, avg


def test_agc_continues():
    # the average comes back so the next call can continue from it
    for x in (real(3000), cplx(3000)):
        out1, avg = evm.agc(x[:1001], 1.0, 1.0, 0.99)
        out2, avg = evm.agc(x[1001:], avg, 1.0, 0.99)
        ref, ref_avg = agc_ref(x, 1.0, 1.0, 0.99)
        # the gains use a fast reciprocal square root (about 4e-4 on AVX)
        np.testing.assert_allclose(np.concatenate([out1, out2]), ref,
                                   rtol=1e-3)
        np.testing.assert_allclose(avg, ref_avg, rtol=1e-4)


def test_wrong_arrays_refused():
    a, b = real(64), real(64)
    with raises(TypeError):
        evm.mult(a.astype(np.float64), b)          # wrong dtype
    with raises(TypeError):
        evm.mult(a[::2], b[::2])                   # strided view
    with raises(TypeError):
        evm.mult(a.reshape(8, 8), b.reshape(8, 8))  # not 1-D
    with raises(ValueError):
        evm.mult(a, b[:63])                        # lengths differ


def test_read_only_input():
    a = real(16)
    a.flags.writeable = False
    np.testing.assert_array_equal(evm.mult(a, a), a*a)


if __name__ == "__main__":
    tests = [f for name, f in sorted(globals().items())
             if name.startswith("test_") and callable(f)]
    for t in tests:
        t()
        print("passed", t.__name__)
    print(f"{len(tests)} tests passed [{evm.opt_level()}]")
