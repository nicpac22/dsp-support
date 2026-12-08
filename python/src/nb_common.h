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
// Name:     nb_common.h
//
// Purpose:  Array types and helpers shared by the nanobind extension modules
//
// Created:  2026/11/30
//
// Description:
//  In<T> is an input array and Out<T> an output array (a NumPy array once it
//  reaches Python).  newArray() allocates an output whose memory Python
//  owns, and toLen()/sameLen() check array lengths before they are passed to
//  the C++ functions as int.  A C++ exception thrown by nb::value_error
//  reaches Python as a ValueError.
//==============================================================================
#ifndef NB_COMMON_H
#define NB_COMMON_H

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <algorithm>
#include <climits>
#include <cstddef>
#include <new>

namespace nb = nanobind;

namespace dsp_py {

// An input array: read-only (const T), 1-D, C-contiguous, in CPU memory.
// nanobind checks all of this before the wrapper runs.
template<class T>
using In = nb::ndarray<const T, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

// An output array that reaches Python as a numpy.ndarray
template<class T>
using Out = nb::ndarray<nb::numpy, T, nb::ndim<1>>;

// Allocates n elements (64-byte aligned, which suits AVX-512) and wraps them
// in an ndarray.  The capsule owns the memory: Python frees it when the last
// reference to the array (or a view of it) goes away, so nothing is copied
// or leaked.
template<class T>
Out<T> newArray(const size_t n, T *&data)
{
  data = static_cast<T *>(::operator new(std::max<size_t>(n, 1)*sizeof(T),
      std::align_val_t(64)));
  nb::capsule owner(data, [](void *p) noexcept {
    ::operator delete(p, std::align_val_t(64));
  });
  return Out<T>(data, {n}, owner);
}

// The C++ functions take int lengths
inline int toLen(const size_t n)
{
  if(n > static_cast<size_t>(INT_MAX))
    throw nb::value_error("array is too long (more than INT_MAX elements)");
  return static_cast<int>(n);
}

template<class A, class B>
int sameLen(const A &a, const B &b)
{
  if(a.shape(0) != b.shape(0))
    throw nb::value_error("inputs must have the same length");
  return toLen(a.shape(0));
}

} // namespace dsp_py

#endif
