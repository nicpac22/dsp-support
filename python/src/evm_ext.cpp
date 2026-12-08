/*
 * Copyright (c) 2026 Nick Xenias
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation, version 3.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Lesser Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 */
//==============================================================================
// Name:     evm_ext.cpp
//
// Purpose:  nanobind bindings for evm.h (the dsp_support._evm module)
//
// Created:  2026/11/30
//
// Description:
//  Each wrapper checks its arrays, allocates the output, releases the GIL
//  around the EVM call and returns the result as a NumPy array (the
//  reductions return a Python float or complex).  The EVM calls dispatch at
//  run time to the AVX512, AVX2, AVX or default version, so the module is
//  built without -march.  The array arguments are noconvert(): an array of
//  the wrong dtype or with a stride is a TypeError rather than a silent copy
//  on every call.  A function that updates state through a reference (agc's
//  average) returns the new value in a tuple, to pass to the next call.
//==============================================================================
#include <nanobind/stl/complex.h> // std::complex <-> Python complex
#include <nanobind/stl/pair.h>    // std::pair <-> Python tuple
#include <nanobind/stl/string.h>  // std::string <-> Python str
#include <type_traits>
#include "nb_common.h"
#include "evm.h"

using namespace nb::literals; // lets us write "a"_a for argument names
using namespace dsp_py;
using cf = std::complex<float>;

namespace {

// Elementwise a*b for any pair of input types EVM supports (float*float,
// complex*complex, float*complex), output type TO
template<class TA, class TB, class TO>
Out<TO> multImpl(In<TA> a, In<TB> b)
{
  const int n = sameLen(a, b);
  TO *o;
  Out<TO> out = newArray<TO>(n, o);
  {
    // let other Python threads run while EVM works; no Python objects may
    // be touched inside this block
    nb::gil_scoped_release unlock;
    EVM::mult(a.data(), b.data(), n, o);
  }
  return out;
}

// Elementwise a*b*scale.  The scale arrives as a complex, which any Python or
// NumPy number converts to: separate float and complex overloads would let
// NumPy's complex scalars pick the float one (their __float__ drops the
// imaginary part with only a warning).  A scale with no imaginary part runs
// EVM's float-scale kernel, so a real scale gives the same results whatever
// its type
template<class TA, class TB, class TO>
Out<TO> multsImpl(In<TA> a, In<TB> b, const cf scale)
{
  const int n = sameLen(a, b);
  const bool realScale = (scale.imag() == 0.0f);
  if constexpr (std::is_same_v<TO, float>)
  {
    if(!realScale)
      throw nb::type_error("a complex scale needs a complex64 array");
  }
  TO *o;
  Out<TO> out = newArray<TO>(n, o);
  {
    nb::gil_scoped_release unlock;
    if constexpr (std::is_same_v<TO, float>)
      EVM::mults(a.data(), b.data(), n, scale.real(), o);
    else if(realScale)
      EVM::mults(a.data(), b.data(), n, scale.real(), o);
    else
      EVM::mults(a.data(), b.data(), n, scale, o);
  }
  return out;
}

// Euclidean norm squared, sum(|x|^2), of a real or complex array
template<class T>
float normSqImpl(In<T> x)
{
  const int n = toLen(x.shape(0));
  float r;
  {
    nb::gil_scoped_release unlock;
    EVM::normSq(x.data(), n, r);
  }
  return r;
}

// agc for real or complex input: returns (out, average for the next call),
// which reaches Python as a tuple
template<class T>
std::pair<Out<T>, float> agcImpl(In<T> in, float avg, const float desired,
    const float coeff, const float eps)
{
  const int n = toLen(in.shape(0));
  T *o;
  Out<T> out = newArray<T>(n, o);
  {
    nb::gil_scoped_release unlock;
    EVM::agc(in.data(), n, o, avg, desired, coeff, eps);
  }
  return {out, avg};
}

} // namespace

NB_MODULE(_evm, m)
{
  m.doc() = "EVM (efficient vector math): SIMD kernels from evm.h";

  m.def("opt_level", []() { return EVM::getOptLevel(); },
        "The SIMD path EVM dispatches to on this CPU");

  m.def("enable_fast_denormals", []() { EVM::enableFastDenormals(); },
        "Set flush-to-zero and denormals-are-zero for the calling thread\n"
        "(this affects NumPy and everything else running in that thread)");

  // Three overloads under one Python name: nanobind tries them in order
  m.def("mult", &multImpl<float, float, float>,
        "a"_a.noconvert(), "b"_a.noconvert(), "Elementwise a*b");
  m.def("mult", &multImpl<cf, cf, cf>,
        "a"_a.noconvert(), "b"_a.noconvert());
  m.def("mult", &multImpl<float, cf, cf>,
        "a"_a.noconvert(), "b"_a.noconvert());

  // As in evm.h, a real b comes second here (mult takes the real array
  // first)
  m.def("mults", &multsImpl<float, float, float>,
        "a"_a.noconvert(), "b"_a.noconvert(), "scale"_a,
        "Elementwise a*b*scale (scale real or complex; complex only with a\n"
        "complex64 array)");
  m.def("mults", &multsImpl<cf, cf, cf>,
        "a"_a.noconvert(), "b"_a.noconvert(), "scale"_a);
  m.def("mults", &multsImpl<cf, float, cf>,
        "a"_a.noconvert(), "b"_a.noconvert(), "scale"_a);

  // complex in, real out
  m.def("mag_sq", [](In<cf> x) {
          const int n = toLen(x.shape(0));
          float *o;
          Out<float> out = newArray<float>(n, o);
          {
            nb::gil_scoped_release unlock;
            EVM::magSq(x.data(), n, o);
          }
          return out;
        }, "x"_a.noconvert(), "|x|^2 of a complex64 array");

  // The dot-products normally run on short buffers, where releasing the
  // GIL would cost more than it gains
  m.def("dotp", [](In<float> a, In<float> b) {
          return EVM::dotp(a.data(), b.data(), sameLen(a, b));
        }, "a"_a.noconvert(), "b"_a.noconvert(), "Dot product sum(a*b)");
  m.def("dotp", [](In<cf> a, In<cf> b) {
          return EVM::dotp(a.data(), b.data(), sameLen(a, b));
        }, "a"_a.noconvert(), "b"_a.noconvert());

  // a reduction like the dot-products, but over a whole buffer like the
  // elementwise functions, so it releases the GIL
  m.def("norm_sq", &normSqImpl<float>, "x"_a.noconvert(),
        "Euclidean norm squared, sum(|x|^2)");
  m.def("norm_sq", &normSqImpl<cf>, "x"_a.noconvert());

  m.def("exp", [](In<float> x) {
          const int n = toLen(x.shape(0));
          float *o;
          Out<float> out = newArray<float>(n, o);
          {
            nb::gil_scoped_release unlock;
            EVM::exp(x.data(), n, o);
          }
          return out;
        }, "x"_a.noconvert(), "Elementwise e^x");

  // EVM's agc updates initAvg through a reference; Python floats can't be
  // changed in place, so the new average comes back in a tuple.  Default
  // arguments are fine here: the wrappers aren't multiversioned.
  m.def("agc", &agcImpl<float>, "x"_a.noconvert(), "avg"_a, "desired"_a,
        "coeff"_a, "eps"_a = 0.0f,
        "AGC of x; returns (out, average to pass to the next call)");
  m.def("agc", &agcImpl<cf>, "x"_a.noconvert(), "avg"_a, "desired"_a,
        "coeff"_a, "eps"_a = 0.0f);
}
