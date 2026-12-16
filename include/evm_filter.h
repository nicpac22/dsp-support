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
// Name:     evm_filter.h
//
// Purpose:  Compute a series of dot-products (FIR filtering) using SIMD
//           instructions
//
// Created:  2026/12/13
//
// Description:
//  Implements functions that compute a series of dot-products between a
//  buffer of input data and a set of filter taps in a single call, with the
//  same runtime dispatch as evm.h (which this file includes): each function
//  takes the AVX512, AVX2, AVX or default branch for the CPU it runs on.  A
//  dispatched function can't be inlined, so calling dotp once per output in a
//  tight loop of short dot-products pays the call overhead for each of them;
//  these functions compute all of them in one call.  Include this file to use
//  them (it includes evm.h).  The functions are:
//  
//  General Filtering
//    filter = compute a series of dot-products between a buffer of input data
//        and static set of filter taps
//    dynamicFilter = compute a series of dot-products between a buffer of
//        input data and a bank of filters, with dynamic indices for each data
//        sample and filter
//
//  Polyphase filter banks:
//    polyphaseLookup = computes the filter indices in a polyphase filter bank
//        closest to a series of input phases in cycles, and the offset of the
//        input sample to apply each filter at
//
//  Important notes on speed/accuracy:
//    1. filter with stride 1 puts consecutive outputs along the lanes of a
//       register and broadcasts each tap, so it needs no sums across lanes and
//       is the fastest case.
//    2. filter with other strides and dynamicFilter put the taps along the
//       lanes and sum the lanes of a group of outputs together at the end,
//       which costs a few shuffles per output: short filters gain the most
//       over a call to dotp per output.
//    3. The SIMD versions add up the products in a different order than the
//       default versions, so the results can differ in the last bits.
//    4. polyphaseLookup finds the nearest filter with an FMA on the AVX512
//       and AVX2 paths (and with a phase increment, computes the phases with
//       one), so a phase within rounding error of halfway between two
//       filters may be matched to a different filter on those paths than on
//       the AVX and default paths.  The effects will be negligible for large
//       filter banks but may be pronounced if there are very few filters in
//       the bank.
//==============================================================================
#ifndef EVM_FILTER_H
#define EVM_FILTER_H

#include <algorithm> // for std::min and std::max
#include <complex>
#include <cstddef>   // for std::ptrdiff_t
#include <x86intrin.h>
#include "evm.h"

namespace EVM
{
  //==================//
  // Filter Functions //
  //==================//
  // Compute a series of dot-products between a buffer of input data and a
  // static set of filter taps.  Note that this is a straight dot-product
  // between input and filter taps and the taps will not be time reversed.
  //    in = input data to filter, must contain at least (len-1)*stride+flen
  //        samples
  //    len = number of output samples to produce (i.e. number of dot-products
  //        to compute)
  //    stride = input samples to skip forward by for the start of each
  //        dot-product
  //    filt = filter taps to compute dot-product with, will NOT be time
  //        reversed
  //    flen = number of taps in the filter
  //    out = output buffer to hold dot-products, must not be the same as the
  //        filter buffer but may be the same as the input buffer (with
  //        stride >= 1) for the real*real, complex*real, and complex*complex
  //        case but NOT the real*complex case unless stride >= 2
  inline void filter(float const * const in, const int len, const int stride,
      float const * const filt, const int flen, float * const out);
  inline void filter(complex<float> const * const in, const int len,
      const int stride, complex<float> const * const filt, const int flen,
      complex<float> * const out);
  inline void filter(complex<float> const * const in, const int len,
      const int stride, float const * const filt, const int flen,
      complex<float> * const out);
  inline void filter(float const * const in, const int len, const int stride,
      complex<float> const * const filt, const int flen,
      complex<float> * const out);
  
  // Compute a series of dot-products between a buffer of input data and a bank
  // of filters, with dynamic indices for each data sample and filter. Note
  // that this is a straight dot-product between input data and filter taps
  // and the taps will not be time-reversed.  Intended use is for things like
  // polyphase filtering and resampling.  All filters are expected to be the
  // same length, but zero-padding can be used as a quick way to support
  // variable length filters if desired.
  //    in = buffer of input data to filter, must contain at least
  //        max(indices)+flen samples
  //    indices = buffer of starting indices in the input buffer for each
  //        dot-product
  //    len = number of dot-products to compute (i.e. number of samples in
  //        indices and findices, and number of output samples to produce)
  //    filts = buffer of FIR filter taps to compute dot-product with, each
  //        filter is expected to be flen taps long
  //    findices = starting index in filts of each filter to compute
  //        dot-product with
  //    flen = length of the individual filters in samples (each filter must
  //        contain at least this many samples)
  //    out = output buffer to hold result of each dot-product, should not be
  //        the same as the input or filts buffer
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, float const * const filts, int const * const findices,
      const int flen, float * const out);
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len,
      complex<float> const * const filts, int const * const findices,
      const int flen, complex<float> * const out);
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len, float const * const filts,
      int const * const findices, const int flen, complex<float> * const out);
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, complex<float> const * const filts,
      int const * const findices, const int flen, complex<float> * const out);
  
  //=================================//
  // Polyphase Filter Bank Functions //
  //=================================//
  // Compute the index of each filter in a polyphase filter bank with phase
  // closest to the phases listed in the input buffer in cycles, and the
  // offset of the input sample to apply it at.  This function assumes the
  // filters in the polyphase bank interpolate phases
  // [bankStart : 1.0+bankStart) cycles, with filter k interpolating phase
  // bankStart+k/nfilters cycles, so phases[i] is matched to
  // didx[i]+bankStart+k/nfilters cycles.  An optional scale factor may be
  // provided to multiply the output filter indices by to convert them to the
  // starting sample of each filter in the bank.  Either output may be the same
  // as the input buffer.  Note that phases must be finite, with
  // phases[i]-bankStart within the range of an int.
  //    phases = input buffer of phases in cycles to compute filter indices of
  //    len = number of phases in input buffer
  //    bankStart = phase in cycles of the first filter in the polyphase
  //        filter bank
  //    nfilters = number of filters in the bank (must be at least 1)
  //    scale = multiplier for output filter indices, set to 1 to output the
  //        filter index, or set to the spacing between filters in samples to
  //        compute the starting sample of the specific filter in the bank
  //        (assuming the filters are stored in contiguous memory)
  //    fidx = output buffer of filter indices times scale, fidx[i]/scale is
  //        the filter that interpolates phases[i]
  //    didx = output buffer of offsets (indices) in the input data to apply
  //        each filter at, i.e. the whole samples of phases[i]-bankStart, or
  //        offset from the reference sample corresponding to interpolation
  //        phase 0
  inline void polyphaseLookup(double const * const phases, const int len,
      const double bankStart, const int nfilters, const int scale,
      int * const fidx, int * const didx);
  
  // Alternate interface where the list of phases to lookup is computed from
  // an initial starting phase and linear phase increment per sample: fidx[n]
  // and didx[n] are the filter index and offset for phase phStart+n*phIncr
  // cycles, as in the version above.  Each phase is computed from multiplying
  // by the sample index n, so no rounding builds up over the buffer.  Returns
  // the phase of the sample after the last one computed, to use as phStart of
  // the next call for phase continuity.
  //    phStart = initial phase to compute filter of in cycles
  //    phIncr = phase increment in cycles used to generate the phase buffer
  //    len = number of indices to compute
  //    bankStart = phase in cycles of the first filter in the polyphase
  //        filter bank
  //    nfilters = number of filters in the bank (must be at least 1)
  //    scale = multiplier for output filter indices, set to 1 to output the
  //        filter index, or set to the spacing between filters in samples to
  //        compute the starting sample of the specific filter in the bank
  //        (assuming the filters are stored in contiguous memory)
  //    fidx = output buffer of filter indices times scale, fidx[n]/scale is
  //        the filter that interpolates phase phStart+n*phIncr cycles
  //    didx = output buffer of offsets (indices) in the input data to apply
  //        each filter at (see the version above)
  //    EVM::polyphaseLookup = phase in cycles of the sample after the last
  //        one computed, phStart+len*phIncr (phStart for len <= 0)
  inline double polyphaseLookup(const double phStart, const double phIncr,
      const int len, const double bankStart, const int nfilters,
      const int scale, int * const fidx, int * const didx);

  //=========================//
  // Filter Helper Functions //
  //=========================//
  // The filter functions compute their dot-products in one of two ways.  With
  // stride 1, filter puts consecutive outputs along the lanes of a register
  // and broadcasts each tap (the filtPass and filtBcast helpers), so no sums
  // across lanes are needed.  Otherwise the taps run along the lanes, a group
  // of outputs (dot-products) at a time, and the lanes of each output's
  // accumulator are summed together with those of the rest of its group (the
  // filtReduce helpers), so that the shuffles are shared.
  // The helpers (the suffix 512, Avx2 or Avx gives the instruction set, 256
  // is for both AVX2 and AVX):
  //    filtOut, filtAcc : the lane of each sum in the result of filtReduce
  //    filtReduce : horizontal sums of a group of accumulator registers
  //    filtPass : one pass of filtering with stride 1, NREG registers of
  //        outputs
  //    filtBcast : filtering with stride 1, in passes of filtPass
  //    filtDot : NOUT dot-products at once, for dynamicFilter
  //    filtDup : copies each of 4 floats to both parts of a complex element
  //        (AVX2 and AVX)

  // These constexpr's help to locate the result of each horizontal sum
  // computed by the filtReduce methods (which compute horizontal sums of N
  // input registers and place each sum in one of the lanes of a single output
  // register, but not necessarily contiguously). The sum of input register m
  // will be in lane filtOut(m) of the output register (for the complex ones,
  // in complex element filtOut(m): the real part in lane 2*filtOut(m) and the
  // imaginary part in the next).  Note the limits on input m for the following
  // functions:
  //    filtReduce16x512 (m = 0-15)
  //    filtReduce8c512 (complex, m = 0-7)
  //    filtReduce8x256 (m = 0-7)
  //    filtReduce4c256 (complex, m = 0-3)
  //    m = index of the input register (accumulator) passed to filtReduce
  //    EVM::filtOut16, filtOut8c, filtOut8, filtOut4c = lane (complex element
  //        for filtOut8c and filtOut4c) of the result holding the sum of acc[m]
  constexpr int filtOut16(const int m) {return 4*(m&3)+(m>>2);}
  constexpr int filtOut8c(const int m) {return 2*(m&3)+(m>>2);}
  constexpr int filtOut8(const int m) {return 4*(m&1)+(m>>1);}
  constexpr int filtOut4c(const int m) {return 2*(m&1)+(m>>1);}

  // These constexpr's are the opposite of filtOut: given a lane L of the
  // output register returned by the filtReduce functions, they return the
  // index of the input register that the sum was computed over, i.e. the sum
  // in lane L of filtReduce8x256 was computed from input register
  // acc[filtAcc8(L)].  Note that filtOut16 == filtAcc16 and
  // filtOut4c == filtAcc4c, but they are included here for clarity.
  //    L = lane (complex element for filtAcc8c and filtAcc4c) of the result
  //        returned by filtReduce
  //    EVM::filtAcc16, filtAcc8c, filtAcc8, filtAcc4c = index of the input
  //        register (accumulator) whose sum is in lane L
  constexpr int filtAcc16(const int L) {return 4*(L&3)+(L>>2);}
  constexpr int filtAcc8c(const int L) {return (L>>1)+4*(L&1);}
  constexpr int filtAcc8(const int L) {return 2*(L&3)+(L>>2);}
  constexpr int filtAcc4c(const int L) {return 2*(L&1)+(L>>1);}

  // Sums the lanes (horizontal sum across the register) of each of 16
  // registers, placing the results in a single output register (i.e. each
  // lane of the output contains the horizontal sum of one of the 16 input
  // registers).  Pairs of registers are added in halves, then in quarters,
  // then in pairs of lanes.
  //    acc = the 16 registers to compute horizontal sums of
  //    EVM::filtReduce16x512 = register containing the horizontal sums of the
  //        input registers, the sum of acc[m] is in lane filtOut16(m)
  __attribute__((__target__("avx512f"), __always_inline__))
  inline __m512 filtReduce16x512(__m512 const * const acc);

  // Sums the even and the odd lanes of each of 8 registers, as the real and
  // imaginary parts of complex dot-products: complex element filtOut8c(m) of
  // the result (lanes 2*filtOut8c(m) and 2*filtOut8c(m)+1) holds the sum of
  // the even lanes of acc[m] as its real part and the sum of the odd lanes as
  // its imaginary part.
  //    acc = the 8 registers holding complex (re, im) pairs to sum horizontally
  //    EVM::filtReduce8c512 = single register holding the 8 complex sums of
  //        the input registers, with the real part of sum(acc[m]) in lane
  //        2*filtOut8c(m) and the imaginary part in lane 2*filtOut8c(m)+1
  __attribute__((__target__("avx512f"), __always_inline__))
  inline __m512 filtReduce8c512(__m512 const * const acc);

  // Sums the lanes of each of 8 registers: lane m of the result is the sum of
  // the lanes of acc[m].  filtReduce8c512's sums of the even and odd lanes
  // are added, and the permute takes the sum of acc[m] from lane
  // 2*filtOut8c(m).
  //    acc = the 8 registers to compute horizontal sums of
  //    EVM::filtReduce8x512 = register containing the horizontal sums of the
  //        input registers, the sum of acc[m] is in lane m of the output
  __attribute__((__target__("avx512f"), __always_inline__))
  inline __m256 filtReduce8x512(__m512 const * const acc);

  // One pass of filtering with stride 1 for real taps, which computes 16*NREG
  // consecutive output floats, out[k] = sum_j taps[j]*in[k+step*j]:
  //    NREG = number of registers of outputs (16 floats each) in this pass
  //    NACC = number of accumulators per output register: the taps are split
  //        NACC ways (accumulator t sums taps t, t+NACC, t+2*NACC, ...) and
  //        the NACC partial sums are added at the end, so that NREG*NACC
  //        independent FMA chains run at once (NACC is not the number of
  //        taps, which is flen)
  //    MASK = load and store register r with mk[r] (the last, partial pass)
  // Real data uses step 1.  Complex data with real taps uses step 2: each
  // float of a complex output is the dot-product of the taps with the same
  // part (real or imaginary) of the inputs, which are 2 floats apart.
  //    in = input data of the first output: out[k] reads in[k], in[k+step],
  //        ..., in[k+step*(flen-1)]
  //    step = floats from one tap's input to the next (1 for real data, 2
  //        for complex data)
  //    taps = filter taps, flen floats
  //    flen = number of taps (>= 0)
  //    out = where the 16*NREG output floats go (out may be in: every input
  //        is read before any output is stored)
  //    mk = (MASK only) the mask of each of the NREG registers, set in the
  //        lanes in use (only those are loaded and stored); nullptr without
  //        MASK
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtPassR512(float const * const in, const int step,
      float const * const taps, const int flen, float * const out,
      __mmask16 const * const mk);

  // Filters with stride 1 and real taps: out[k] = sum_j taps[j]*in[k+step*j]
  // for k = 0 to outLen-1, in passes of filtPassR512 with 4 registers (64
  // output floats) and 2 accumulators each.  The last pass is masked, and has
  // 1 register with 4 accumulators when 16 or fewer floats are left, or 2
  // registers with 4 accumulators each when 32 or fewer are.  Each pass reads
  // all of its input before it stores its outputs, so out may be in.
  //    in = input data, at least outLen+step*(flen-1) floats
  //    outLen = number of output floats (len for real data, 2*len for
  //        complex)
  //    step = floats from one tap's input to the next (1 for real data, 2
  //        for complex data)
  //    taps = filter taps, flen floats
  //    flen = number of taps (>= 0)
  //    out = output buffer, outLen floats
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtBcastR512(float const * const in, const int outLen,
      const int step, float const * const taps, const int flen,
      float * const out);

  // One pass of filtering with stride 1 for complex data and taps, which
  // computes 8*NREG consecutive complex outputs,
  // out[k] = sum_j taps[j]*in[k+j].  For an input a+bi and a tap c+di, acc1
  // collects the input times c ([ac, bc]) and acc2 the input times d
  // ([ad, bd]).  At the end the parts of acc2 are swapped and subtracted from
  // (even lanes) or added to (odd lanes) acc1, which gives [ac-bd, bc+ad].
  //    NREG = number of registers of outputs (8 complex outputs each)
  //    NACC = number of accumulator pairs per output register, splitting the
  //        taps as in filtPassR512
  //    MASK = load and store register r with mk[r] (the last, partial pass)
  //    in = input data of the first output (as floats): out[k] reads in[k]
  //        to in[k+flen-1]
  //    taps = filter taps (as floats), flen complex taps
  //    flen = number of taps (>= 0)
  //    out = where the 8*NREG complex outputs go (as floats; out may be in)
  //    mk = (MASK only) the mask of each of the NREG registers, set in the
  //        floats in use; nullptr without MASK
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtPassCC512(float const * const in, float const * const taps,
      const int flen, float * const out, __mmask16 const * const mk);

  // Filters with stride 1, complex data and complex taps:
  // out[k] = sum_j taps[j]*in[k+j] for k = 0 to outLen-1, in passes of
  // filtPassCC512 with 4 registers (32 complex outputs) and 1 accumulator
  // pair each.  The last pass is masked, and has 1 register with 4
  // accumulator pairs when 8 or fewer outputs are left, or 2 registers with 2
  // pairs each when 16 or fewer are.  Each pass reads all of its input before
  // it stores its outputs, so out may be in.
  //    in = input data (as floats), at least outLen+flen-1 complex values
  //    outLen = number of complex outputs
  //    taps = filter taps (as floats), flen complex taps
  //    flen = number of taps (>= 0)
  //    out = output buffer (as floats), outLen complex values
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtBcastCC512(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out);

  // One pass of filtering with stride 1 for real data and complex taps, which
  // computes 16*NREG consecutive complex outputs,
  // out[k] = sum_j taps[j]*in[k+j].  Each register of 16 inputs has an
  // accumulator for the real parts of its outputs (the input times the real
  // part of each tap) and one for the imaginary parts, which are interleaved
  // into 2 registers of complex outputs at the end.
  //    NREG = number of registers of inputs (16 floats each, which give 16
  //        complex outputs)
  //    NACC = number of accumulator pairs per register, splitting the taps as
  //        in filtPassR512
  //    MASK = load input register r with mx[r] and store its 2 registers of
  //        outputs with mo[2*r] and mo[2*r+1] (the last, partial pass)
  //    in = input data of the first output: out[k] reads in[k] to
  //        in[k+flen-1]
  //    taps = filter taps (as floats), flen complex taps
  //    flen = number of taps (>= 0)
  //    out = where the 16*NREG complex outputs go (as floats)
  //    mx = (MASK only) the mask of each of the NREG input registers, set in
  //        the floats in use; nullptr without MASK
  //    mo = (MASK only) the mask of each of the 2*NREG output registers, set
  //        in the floats in use; nullptr without MASK
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtPassRC512(float const * const in, float const * const taps,
      const int flen, float * const out, __mmask16 const * const mx,
      __mmask16 const * const mo);

  // Filters with stride 1, real data and complex taps:
  // out[k] = sum_j taps[j]*in[k+j] for k = 0 to outLen-1, in passes of
  // filtPassRC512 with 2 registers (32 complex outputs) and 2 accumulator
  // pairs each.  The last pass is masked, and has 1 register with 4
  // accumulator pairs when 16 or fewer outputs are left.
  //    in = input data, at least outLen+flen-1 floats
  //    outLen = number of complex outputs
  //    taps = filter taps (as floats), flen complex taps
  //    flen = number of taps (>= 0)
  //    out = output buffer (as floats), outLen complex values
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtBcastRC512(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out);

  // Dot-products for dynamicFilter (AVX512): NOUT outputs at once, so that
  // their FMA chains overlap.  Output n is the dot-product of the input data
  // at data[n] with the filter taps at taps[n], over nf full registers of
  // taps and the first tr taps of one more.  Each function sets acc[n] to a
  // register whose lanes sum to output n (for complex outputs, the even lanes
  // to the real part and the odd lanes to the imaginary part), for the caller
  // to sum with a filtReduce function.  The real*real one multiplies the
  // registers of data[n] and taps[n] lane by lane.
  //    NOUT = number of outputs
  //    data = NOUT pointers, data[n] = the first input value of output n
  //    taps = NOUT pointers, taps[n] = the first tap of output n
  //    nf = number of full registers of taps (16 real or 8 complex taps each)
  //    tr = number of taps left over (0-15 real or 0-7 complex)
  //    acc = NOUT registers to set, acc[n] = the register to sum for output n
  template<int NOUT>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtDotRR512(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m512 * const acc);

  // Complex data times real taps (see filtDotRR512): data[n] points to
  // complex values (as floats) and taps[n] to real taps, each tap copied to
  // both parts of its complex element ([h0,h0,h1,h1,...]).  Real data with
  // complex taps uses it as well, with the two swapped (the complex taps
  // passed as data and the real data as taps), since x*h is the same product
  // either way.
  template<int NOUT>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtDotCR512(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m512 * const acc);

  // Complex data times complex taps (see filtDotRR512): data[n] and taps[n]
  // point to complex values (as floats).  For an input x+yi and a tap c+di,
  // acc[n] collects their product lane by lane ([xc, yd]) and acc2[n] the
  // input times the tap with its parts swapped ([xd, yc]).  At the end yd is
  // negated, and the two registers are interleaved and added, so that the
  // even lanes sum to xc-yd and the odd lanes to xd+yc.
  template<int NOUT>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtDotCC512(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m512 * const acc);

  // Sums the lanes of each of 8 registers (AVX and AVX2), placing the results
  // in a single output register: lane filtOut8(m) of the result is the sum of
  // the lanes of acc[m].  Pairs of registers are added in halves, then in
  // pairs of lanes, then lane by lane.
  //    acc = the 8 registers to compute horizontal sums of
  //    EVM::filtReduce8x256 = register containing the horizontal sums of the
  //        input registers, the sum of acc[m] is in lane filtOut8(m)
  __attribute__((__target__("avx"), __always_inline__))
  inline __m256 filtReduce8x256(__m256 const * const acc);

  // Sums the even and the odd lanes of each of 4 registers (AVX and AVX2), as
  // the real and imaginary parts of complex dot-products: complex element
  // filtOut4c(m) of the result (lanes 2*filtOut4c(m) and 2*filtOut4c(m)+1)
  // holds the sum of the even lanes of acc[m] as its real part and the sum of
  // the odd lanes as its imaginary part.
  //    acc = the 4 registers holding complex (re, im) pairs to sum horizontally
  //    EVM::filtReduce4c256 = register holding the 4 complex sums of the input
  //        registers, with the real part of sum(acc[m]) in lane
  //        2*filtOut4c(m) and the imaginary part in lane 2*filtOut4c(m)+1
  __attribute__((__target__("avx"), __always_inline__))
  inline __m256 filtReduce4c256(__m256 const * const acc);

  // Copies each of the 4 floats of vals to two adjacent lanes (AVX2), so that
  // each lines up with both parts of a complex element
  //    vals = the 4 floats to copy, [v0,v1,v2,v3]
  //    EVM::filtDupAvx2 = [v0,v0,v1,v1,v2,v2,v3,v3]
  __attribute__((__target__("avx2"), __always_inline__))
  inline __m256 filtDupAvx2(const __m128 vals);

  // AVX version of filtDupAvx2: AVX has no permute across the halves, so vals
  // goes into both halves and each half picks its two
  //    vals = the 4 floats to copy, [v0,v1,v2,v3]
  //    EVM::filtDupAvx = [v0,v0,v1,v1,v2,v2,v3,v3]
  __attribute__((__target__("avx"), __always_inline__))
  inline __m256 filtDupAvx(const __m128 vals);

  // One pass of filtering with stride 1 for real taps (AVX2 version of
  // filtPassR512), which computes 8*NREG consecutive output floats with
  // registers of 8 floats
  //    NREG, NACC, MASK = as in filtPassR512, with registers of 8 floats
  //    in, step, taps, flen, out = as in filtPassR512
  //    mk = (MASK only) the mask of each of the NREG registers, from masks[]
  //        (all bits set in the lanes in use); nullptr without MASK
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtPassRAvx2(float const * const in, const int step,
      float const * const taps, const int flen, float * const out,
      __m256i const * const mk);

  // Filters with stride 1 and real taps (AVX2 version of filtBcastR512), in
  // passes of filtPassRAvx2 with 4 registers (32 output floats) and 2
  // accumulators each.  The last pass is masked, and has 1 register with 4
  // accumulators when 8 or fewer floats are left, or 2 registers with 4
  // accumulators each when 16 or fewer are.
  //    in, outLen, step, taps, flen, out = as in filtBcastR512
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtBcastRAvx2(float const * const in, const int outLen,
      const int step, float const * const taps, const int flen,
      float * const out);

  // One pass of filtering with stride 1 for complex data and taps (AVX2
  // version of filtPassCC512), which computes 4*NREG consecutive complex
  // outputs with registers of 4 complex values; the parts of acc2 are
  // combined with acc1 by an addsub
  //    NREG, NACC, MASK = as in filtPassCC512, with registers of 4 complex
  //        values
  //    in, taps, flen, out = as in filtPassCC512
  //    mk = (MASK only) the mask of each of the NREG registers, from masks[]
  //        (all bits set in the floats in use); nullptr without MASK
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtPassCCAvx2(float const * const in, float const * const taps,
      const int flen, float * const out, __m256i const * const mk);

  // Filters with stride 1, complex data and complex taps (AVX2 version of
  // filtBcastCC512), in passes of filtPassCCAvx2 with 4 registers (16 complex
  // outputs) and 1 accumulator pair each.  The last pass is masked, and has 1
  // register with 4 accumulator pairs when 4 or fewer outputs are left, or 2
  // registers with 2 pairs each when 8 or fewer are.
  //    in, outLen, taps, flen, out = as in filtBcastCC512
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtBcastCCAvx2(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out);

  // One pass of filtering with stride 1 for real data and complex taps (AVX2
  // version of filtPassRC512), which computes 8*NREG consecutive complex
  // outputs with input registers of 8 floats, each interleaved into 2
  // registers of 4 complex outputs
  //    NREG, NACC, MASK = as in filtPassRC512, with input registers of 8
  //        floats
  //    in, taps, flen, out = as in filtPassRC512
  //    mx = (MASK only) the mask of each of the NREG input registers, from
  //        masks[]; nullptr without MASK
  //    mo = (MASK only) the mask of each of the 2*NREG output registers, from
  //        masks[]; nullptr without MASK
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtPassRCAvx2(float const * const in, float const * const taps,
      const int flen, float * const out, __m256i const * const mx,
      __m256i const * const mo);

  // Filters with stride 1, real data and complex taps (AVX2 version of
  // filtBcastRC512), in passes of filtPassRCAvx2 with 2 registers (16 complex
  // outputs) and 2 accumulator pairs each.  The last pass is masked, and has 1
  // register with 4 accumulator pairs when 8 or fewer outputs are left.
  //    in, outLen, taps, flen, out = as in filtBcastRC512
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtBcastRCAvx2(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out);

  // Dot-products for dynamicFilter (AVX2 versions of filtDotRR512,
  // filtDotCR512 and filtDotCC512), with registers of 8 real or 4 complex
  // taps
  //    NOUT, data, taps, acc = as in filtDotRR512
  //    nf = number of full registers of taps (8 real or 4 complex taps each)
  //    tr = number of taps left over (0-7 real or 0-3 complex)
  template<int NOUT>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtDotRRAvx2(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc);

  // Complex data times real taps (AVX2 version of filtDotCR512), each tap
  // copied to both parts of its complex element by filtDupAvx2
  template<int NOUT>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtDotCRAvx2(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc);

  // Complex data times complex taps (AVX2 version of filtDotCC512)
  template<int NOUT>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtDotCCAvx2(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc);

  // AVX version of filtPassRAvx2, with a multiply and an add in place of
  // each FMA (same parameters)
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtPassRAvx(float const * const in, const int step,
      float const * const taps, const int flen, float * const out,
      __m256i const * const mk);

  // AVX version of filtBcastRAvx2, in passes of filtPassRAvx (same
  // parameters)
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtBcastRAvx(float const * const in, const int outLen,
      const int step, float const * const taps, const int flen,
      float * const out);

  // AVX version of filtPassCCAvx2, with a multiply and an add in place of
  // each FMA (same parameters)
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtPassCCAvx(float const * const in, float const * const taps,
      const int flen, float * const out, __m256i const * const mk);

  // AVX version of filtBcastCCAvx2, in passes of filtPassCCAvx (same
  // parameters)
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtBcastCCAvx(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out);

  // AVX version of filtPassRCAvx2, with a multiply and an add in place of
  // each FMA (same parameters)
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtPassRCAvx(float const * const in, float const * const taps,
      const int flen, float * const out, __m256i const * const mx,
      __m256i const * const mo);

  // AVX version of filtBcastRCAvx2, in passes of filtPassRCAvx (same
  // parameters)
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtBcastRCAvx(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out);

  // Dot-products for dynamicFilter (AVX versions of filtDotRRAvx2,
  // filtDotCRAvx2 and filtDotCCAvx2), with a multiply and an add in place of
  // each FMA (same parameters)
  template<int NOUT>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtDotRRAvx(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc);

  // Complex data times real taps (AVX version of filtDotCRAvx2), each tap
  // copied to both parts of its complex element by filtDupAvx
  template<int NOUT>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtDotCRAvx(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc);

  // Complex data times complex taps (AVX version of filtDotCCAvx2)
  template<int NOUT>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtDotCCAvx(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc);

  //========================================//
  // Polyphase Filter Bank Helper Functions //
  //========================================//
  // Find the filter in a polyphase filter bank nearest to each of 8 phases
  // and the offset of the input sample to apply it at, for polyphaseLookup.
  // The phases are relative to the first filter in the bank (bankStart
  // already subtracted).  Like round() in the default versions, a phase
  // halfway between two filters is matched to the later one.
  //    phase = register of 8 phases in cycles, less bankStart
  //    nfiltReg = register with the number of filters in the bank in every
  //        lane
  //    scaleReg = register with the multiplier for the filter indices in
  //        every lane
  //    filtIdx = output register of the 8 filter indices times the scale
  //    dataIdx = output register of the 8 offsets in the input data
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void polyIdx512(const __m512d phase, const __m512d nfiltReg,
      const __m512d scaleReg, __m256i& filtIdx, __m256i& dataIdx);

  // AVX2 version of polyIdx512, for a register of 4 phases (same parameters,
  // with 4 indices in each output register)
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void polyIdxAvx2(const __m256d phase, const __m256d nfiltReg,
      const __m256d scaleReg, __m128i& filtIdx, __m128i& dataIdx);

  // AVX version of polyIdxAvx2, with a multiply and an add in place of the
  // FMA (same parameters)
  __attribute__((__target__("avx"), __always_inline__))
  inline void polyIdxAvx(const __m256d phase, const __m256d nfiltReg,
      const __m256d scaleReg, __m128i& filtIdx, __m128i& dataIdx);

  //=======================================//
  // Filter Helper Function Implementation //
  //=======================================//
  // Horizontal sums of 16 registers, acc[m] in lane filtOut16(m)
  __attribute__((__target__("avx512f"), __always_inline__))
  inline __m512 filtReduce16x512(__m512 const * const acc)
  {
    __m512 sum8[8], sum4[4], sum2[2];
    for(int m=0; m<8; ++m) // [x.lo+x.hi | y.lo+y.hi]
    {
      sum8[m] = _mm512_add_ps(_mm512_shuffle_f32x4(acc[2*m], acc[2*m+1], 0x44),
          _mm512_shuffle_f32x4(acc[2*m], acc[2*m+1], 0xee));
    }
    for(int m=0; m<4; ++m) // 4 lanes for each of 4 registers
    {
      sum4[m] = _mm512_add_ps(
          _mm512_shuffle_f32x4(sum8[2*m], sum8[2*m+1], 0x88),
          _mm512_shuffle_f32x4(sum8[2*m], sum8[2*m+1], 0xdd));
    }
    for(int m=0; m<2; ++m) // 2 lanes for each of 8 registers
    {
      sum2[m] = _mm512_add_ps(_mm512_shuffle_ps(sum4[2*m], sum4[2*m+1], 0x44),
          _mm512_shuffle_ps(sum4[2*m], sum4[2*m+1], 0xee));
    }
    return _mm512_add_ps(_mm512_shuffle_ps(sum2[0], sum2[1], 0x88),
        _mm512_shuffle_ps(sum2[0], sum2[1], 0xdd));
  }

  // Complex horizontal sums of 8 registers, acc[m] in element filtOut8c(m)
  __attribute__((__target__("avx512f"), __always_inline__))
  inline __m512 filtReduce8c512(__m512 const * const acc)
  {
    __m512 sum8[4], sum4[2];
    for(int m=0; m<4; ++m) // [x.lo+x.hi | y.lo+y.hi]
    {
      sum8[m] = _mm512_add_ps(_mm512_shuffle_f32x4(acc[2*m], acc[2*m+1], 0x44),
          _mm512_shuffle_f32x4(acc[2*m], acc[2*m+1], 0xee));
    }
    for(int m=0; m<2; ++m) // 4 lanes for each of 4 registers
    {
      sum4[m] = _mm512_add_ps(
          _mm512_shuffle_f32x4(sum8[2*m], sum8[2*m+1], 0x88),
          _mm512_shuffle_f32x4(sum8[2*m], sum8[2*m+1], 0xdd));
    }
    return _mm512_add_ps(_mm512_shuffle_ps(sum4[0], sum4[1], 0x44),
        _mm512_shuffle_ps(sum4[0], sum4[1], 0xee));
  }

  // Horizontal sums of 8 registers, acc[m] in lane m
  __attribute__((__target__("avx512f"), __always_inline__))
  inline __m256 filtReduce8x512(__m512 const * const acc)
  {
    const __m512 csum = filtReduce8c512(acc);
    return _mm512_castps512_ps256(_mm512_permutexvar_ps(_mm512_setr_epi32(0,
        4, 8, 12, 2, 6, 10, 14, 0, 0, 0, 0, 0, 0, 0, 0),
        _mm512_add_ps(csum, _mm512_movehdup_ps(csum))));
  }

  // One pass of stride 1 filtering with real taps, 16*NREG output floats
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtPassR512(float const * const in, const int step,
      float const * const taps, const int flen, float * const out,
      __mmask16 const * const mk)
  {
    __m512 acc[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t) acc[r][t] = _mm512_setzero_ps();
    }
    __m512 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m512 tapReg = _mm512_set1_ps(taps[tapIdx+t]);
        float const * const pdata = in + step*(tapIdx+t);
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm512_maskz_loadu_ps(mk[r],
              pdata+16*r);
          else dataReg = _mm512_loadu_ps(pdata+16*r);
          acc[r][t] = _mm512_fmadd_ps(dataReg, tapReg, acc[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m512 tapReg = _mm512_set1_ps(taps[tapIdx]);
      float const * const pdata = in + step*tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm512_maskz_loadu_ps(mk[r], pdata+16*r);
        else dataReg = _mm512_loadu_ps(pdata+16*r);
        acc[r][0] = _mm512_fmadd_ps(dataReg, tapReg, acc[r][0]);
      }
    }
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t) acc[r][0] = _mm512_add_ps(acc[r][0], acc[r][t]);
      if constexpr (MASK) _mm512_mask_storeu_ps(out+16*r, mk[r], acc[r][0]);
      else _mm512_storeu_ps(out+16*r, acc[r][0]);
    }
  }

  // Stride 1 filtering with real taps, in passes of filtPassR512
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtBcastR512(float const * const in, const int outLen,
      const int step, float const * const taps, const int flen,
      float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-64; pos+=64)
    {
      filtPassR512<4, 2, false>(in+pos, step, taps, flen, out+pos, nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __mmask16 mk[4];
    for(int r=0; r<4; ++r) mk[r] = mask16(std::min(std::max(rem-16*r, 0), 16));
    if(rem<=16) filtPassR512<1, 4, true>(in+pos, step, taps, flen, out+pos, mk);
    else if(rem<=32) filtPassR512<2, 4, true>(in+pos, step, taps, flen, out+pos,
        mk);
    else filtPassR512<4, 2, true>(in+pos, step, taps, flen, out+pos, mk);
  }

  // One pass of stride 1 filtering of complex data with complex taps, 8*NREG
  // outputs
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtPassCC512(float const * const in, float const * const taps,
      const int flen, float * const out, __mmask16 const * const mk)
  {
    __m512 acc1[NREG][NACC], acc2[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t)
      {
        acc1[r][t] = _mm512_setzero_ps();
        acc2[r][t] = _mm512_setzero_ps();
      }
    }
    __m512 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m512 tapRe = _mm512_set1_ps(taps[2*(tapIdx+t)]);
        const __m512 tapIm = _mm512_set1_ps(taps[2*(tapIdx+t)+1]);
        float const * const pdata = in + 2*(tapIdx+t);
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm512_maskz_loadu_ps(mk[r],
              pdata+16*r);
          else dataReg = _mm512_loadu_ps(pdata+16*r);
          acc1[r][t] = _mm512_fmadd_ps(dataReg, tapRe, acc1[r][t]);
          acc2[r][t] = _mm512_fmadd_ps(dataReg, tapIm, acc2[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m512 tapRe = _mm512_set1_ps(taps[2*tapIdx]);
      const __m512 tapIm = _mm512_set1_ps(taps[2*tapIdx+1]);
      float const * const pdata = in + 2*tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm512_maskz_loadu_ps(mk[r], pdata+16*r);
        else dataReg = _mm512_loadu_ps(pdata+16*r);
        acc1[r][0] = _mm512_fmadd_ps(dataReg, tapRe, acc1[r][0]);
        acc2[r][0] = _mm512_fmadd_ps(dataReg, tapIm, acc2[r][0]);
      }
    }
    const __m512 one = _mm512_set1_ps(1.0f);
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t)
      {
        acc1[r][0] = _mm512_add_ps(acc1[r][0], acc1[r][t]);
        acc2[r][0] = _mm512_add_ps(acc2[r][0], acc2[r][t]);
      }
      // [ac-bd, bc+ad]: acc1 - swapped acc2 (even), acc1 + swapped acc2 (odd)
      const __m512 res = _mm512_fmaddsub_ps(acc1[r][0], one,
          _mm512_permute_ps(acc2[r][0], 0xb1));
      if constexpr (MASK) _mm512_mask_storeu_ps(out+16*r, mk[r], res);
      else _mm512_storeu_ps(out+16*r, res);
    }
  }

  // Stride 1 filtering of complex data with complex taps, in passes of
  // filtPassCC512
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtBcastCC512(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-32; pos+=32)
    {
      filtPassCC512<4, 1, false>(in+2*pos, taps, flen, out+2*pos, nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __mmask16 mk[4];
    for(int r=0; r<4; ++r)
    {
      mk[r] = mask16(2*std::min(std::max(rem-8*r, 0), 8));
    }
    if(rem<=8) filtPassCC512<1, 4, true>(in+2*pos, taps, flen, out+2*pos, mk);
    else if(rem<=16) filtPassCC512<2, 2, true>(in+2*pos, taps, flen, out+2*pos,
        mk);
    else filtPassCC512<4, 1, true>(in+2*pos, taps, flen, out+2*pos, mk);
  }

  // One pass of stride 1 filtering of real data with complex taps, 16*NREG
  // outputs
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtPassRC512(float const * const in, float const * const taps,
      const int flen, float * const out, __mmask16 const * const mx,
      __mmask16 const * const mo)
  {
    __m512 accr[NREG][NACC], acci[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t)
      {
        accr[r][t] = _mm512_setzero_ps();
        acci[r][t] = _mm512_setzero_ps();
      }
    }
    __m512 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m512 tapRe = _mm512_set1_ps(taps[2*(tapIdx+t)]);
        const __m512 tapIm = _mm512_set1_ps(taps[2*(tapIdx+t)+1]);
        float const * const pdata = in + tapIdx + t;
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm512_maskz_loadu_ps(mx[r],
              pdata+16*r);
          else dataReg = _mm512_loadu_ps(pdata+16*r);
          accr[r][t] = _mm512_fmadd_ps(dataReg, tapRe, accr[r][t]);
          acci[r][t] = _mm512_fmadd_ps(dataReg, tapIm, acci[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m512 tapRe = _mm512_set1_ps(taps[2*tapIdx]);
      const __m512 tapIm = _mm512_set1_ps(taps[2*tapIdx+1]);
      float const * const pdata = in + tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm512_maskz_loadu_ps(mx[r], pdata+16*r);
        else dataReg = _mm512_loadu_ps(pdata+16*r);
        accr[r][0] = _mm512_fmadd_ps(dataReg, tapRe, accr[r][0]);
        acci[r][0] = _mm512_fmadd_ps(dataReg, tapIm, acci[r][0]);
      }
    }
    // indices to interleave the real and imaginary parts
    const __m512i ilo = _mm512_setr_epi32(0,16,1,17,2,18,3,19,4,20,5,21,6,22,
        7,23);
    const __m512i ihi = _mm512_setr_epi32(8,24,9,25,10,26,11,27,12,28,13,29,
        14,30,15,31);
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t)
      {
        accr[r][0] = _mm512_add_ps(accr[r][0], accr[r][t]);
        acci[r][0] = _mm512_add_ps(acci[r][0], acci[r][t]);
      }
      const __m512 lo = _mm512_permutex2var_ps(accr[r][0], ilo, acci[r][0]);
      const __m512 hi = _mm512_permutex2var_ps(accr[r][0], ihi, acci[r][0]);
      if constexpr (MASK)
      {
        _mm512_mask_storeu_ps(out+32*r, mo[2*r], lo);
        _mm512_mask_storeu_ps(out+32*r+16, mo[2*r+1], hi);
      }
      else
      {
        _mm512_storeu_ps(out+32*r, lo);
        _mm512_storeu_ps(out+32*r+16, hi);
      }
    }
  }

  // Stride 1 filtering of real data with complex taps, in passes of
  // filtPassRC512
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtBcastRC512(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-32; pos+=32)
    {
      filtPassRC512<2, 2, false>(in+pos, taps, flen, out+2*pos, nullptr,
          nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __mmask16 mx[2], mo[4];
    for(int r=0; r<2; ++r)
    {
      mx[r] = mask16(std::min(std::max(rem-16*r, 0), 16));
    }
    for(int r=0; r<4; ++r)
    {
      mo[r] = mask16(2*std::min(std::max(rem-8*r, 0), 8));
    }
    if(rem<=16) filtPassRC512<1, 4, true>(in+pos, taps, flen, out+2*pos, mx,
        mo);
    else filtPassRC512<2, 2, true>(in+pos, taps, flen, out+2*pos, mx, mo);
  }

  // NOUT real*real dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtDotRR512(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m512 * const acc)
  {
    for(int n=0; n<NOUT; ++n) acc[n] = _mm512_setzero_ps();
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=16)
    {
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm512_fmadd_ps(_mm512_loadu_ps(data[n]+tapIdx),
            _mm512_loadu_ps(taps[n]+tapIdx), acc[n]);
      }
    }
    if(tr)
    {
      const __mmask16 mt = mask16(tr);
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm512_fmadd_ps(_mm512_maskz_loadu_ps(mt, data[n]+tapIdx),
            _mm512_maskz_loadu_ps(mt, taps[n]+tapIdx), acc[n]);
      }
    }
  }

  // NOUT complex*real dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtDotCR512(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m512 * const acc)
  {
    // indices to copy each tap to both parts of a complex element
    const __m512i dup = _mm512_setr_epi32(0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7);
    for(int n=0; n<NOUT; ++n) acc[n] = _mm512_setzero_ps();
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=8)
    {
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm512_fmadd_ps(_mm512_loadu_ps(data[n]+2*tapIdx),
            _mm512_permutexvar_ps(dup, _mm512_castps256_ps512(
            _mm256_loadu_ps(taps[n]+tapIdx))), acc[n]);
      }
    }
    if(tr)
    {
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm512_fmadd_ps(
            _mm512_maskz_loadu_ps(mask16(2*tr), data[n]+2*tapIdx),
            _mm512_permutexvar_ps(dup,
            _mm512_maskz_loadu_ps(mask16(tr), taps[n]+tapIdx)), acc[n]);
      }
    }
  }

  // NOUT complex*complex dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void filtDotCC512(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m512 * const acc)
  {
    __m512 acc2[NOUT], dataReg, tapReg;
    for(int n=0; n<NOUT; ++n)
    {
      acc[n] = _mm512_setzero_ps();
      acc2[n] = _mm512_setzero_ps();
    }
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=8)
    {
      for(int n=0; n<NOUT; ++n)
      {
        dataReg = _mm512_loadu_ps(data[n]+2*tapIdx);
        tapReg = _mm512_loadu_ps(taps[n]+2*tapIdx);
        // [xc,yd] and [xd,yc]
        acc[n] = _mm512_fmadd_ps(dataReg, tapReg, acc[n]);
        acc2[n] = _mm512_fmadd_ps(dataReg, _mm512_permute_ps(tapReg, 0xb1),
            acc2[n]);
      }
    }
    if(tr)
    {
      const __mmask16 mt = mask16(2*tr);
      for(int n=0; n<NOUT; ++n)
      {
        dataReg = _mm512_maskz_loadu_ps(mt, data[n]+2*tapIdx);
        tapReg = _mm512_maskz_loadu_ps(mt, taps[n]+2*tapIdx);
        acc[n] = _mm512_fmadd_ps(dataReg, tapReg, acc[n]);
        acc2[n] = _mm512_fmadd_ps(dataReg, _mm512_permute_ps(tapReg, 0xb1),
            acc2[n]);
      }
    }
    // negate yd (the odd lanes of acc), then interleave with acc2 so that the
    // even lanes hold xc and -yd and the odd lanes xd and yc
    const __m512i neg = _mm512_set1_epi64(
        static_cast<long long>(0x8000000000000000ULL));
    for(int n=0; n<NOUT; ++n)
    {
      const __m512 flip = _mm512_castsi512_ps(
          _mm512_xor_si512(_mm512_castps_si512(acc[n]), neg));
      acc[n] = _mm512_add_ps(_mm512_unpacklo_ps(flip, acc2[n]),
          _mm512_unpackhi_ps(flip, acc2[n]));
    }
  }

  // Horizontal sums of 8 registers, acc[m] in lane filtOut8(m) (AVX and AVX2)
  __attribute__((__target__("avx"), __always_inline__))
  inline __m256 filtReduce8x256(__m256 const * const acc)
  {
    __m256 sum4[4], sum2[2];
    for(int m=0; m<4; ++m) // [x.lo+x.hi | y.lo+y.hi]
    {
      sum4[m] = _mm256_add_ps(
          _mm256_permute2f128_ps(acc[2*m], acc[2*m+1], 0x20),
          _mm256_permute2f128_ps(acc[2*m], acc[2*m+1], 0x31));
    }
    for(int m=0; m<2; ++m) // 2 lanes for each of 4 registers in each half
    {
      sum2[m] = _mm256_add_ps(_mm256_shuffle_ps(sum4[2*m], sum4[2*m+1], 0x44),
          _mm256_shuffle_ps(sum4[2*m], sum4[2*m+1], 0xee));
    }
    return _mm256_add_ps(_mm256_shuffle_ps(sum2[0], sum2[1], 0x88),
        _mm256_shuffle_ps(sum2[0], sum2[1], 0xdd));
  }

  // Complex horizontal sums of 4 registers, acc[m] in element filtOut4c(m) (AVX
  // and AVX2)
  __attribute__((__target__("avx"), __always_inline__))
  inline __m256 filtReduce4c256(__m256 const * const acc)
  {
    // [x.lo+x.hi | y.lo+y.hi] for acc[0] and acc[1], and for acc[2] and acc[3]
    const __m256 sum01 = _mm256_add_ps(_mm256_permute2f128_ps(acc[0], acc[1],
        0x20), _mm256_permute2f128_ps(acc[0], acc[1], 0x31));
    const __m256 sum23 = _mm256_add_ps(_mm256_permute2f128_ps(acc[2], acc[3],
        0x20), _mm256_permute2f128_ps(acc[2], acc[3], 0x31));
    return _mm256_add_ps(_mm256_shuffle_ps(sum01, sum23, 0x44),
        _mm256_shuffle_ps(sum01, sum23, 0xee));
  }

  // [v0,v0,v1,v1,v2,v2,v3,v3] from the 4 floats of vals
  __attribute__((__target__("avx2"), __always_inline__))
  inline __m256 filtDupAvx2(const __m128 vals)
  {
    return _mm256_permutevar8x32_ps(_mm256_castps128_ps256(vals),
        _mm256_setr_epi32(0, 0, 1, 1, 2, 2, 3, 3));
  }

  // [v0,v0,v1,v1,v2,v2,v3,v3] from the 4 floats of vals
  __attribute__((__target__("avx"), __always_inline__))
  inline __m256 filtDupAvx(const __m128 vals)
  {
    return _mm256_permutevar_ps(_mm256_set_m128(vals, vals),
        _mm256_setr_epi32(0, 0, 1, 1, 2, 2, 3, 3));
  }

  // One pass of stride 1 filtering with real taps, 8*NREG output floats
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtPassRAvx2(float const * const in, const int step,
      float const * const taps, const int flen, float * const out,
      __m256i const * const mk)
  {
    __m256 acc[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t) acc[r][t] = _mm256_setzero_ps();
    }
    __m256 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m256 tapReg = _mm256_set1_ps(taps[tapIdx+t]);
        float const * const pdata = in + step*(tapIdx+t);
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mk[r]);
          else dataReg = _mm256_loadu_ps(pdata+8*r);
          acc[r][t] = _mm256_fmadd_ps(dataReg, tapReg, acc[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m256 tapReg = _mm256_set1_ps(taps[tapIdx]);
      float const * const pdata = in + step*tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mk[r]);
        else dataReg = _mm256_loadu_ps(pdata+8*r);
        acc[r][0] = _mm256_fmadd_ps(dataReg, tapReg, acc[r][0]);
      }
    }
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t) acc[r][0] = _mm256_add_ps(acc[r][0], acc[r][t]);
      if constexpr (MASK) _mm256_maskstore_ps(out+8*r, mk[r], acc[r][0]);
      else _mm256_storeu_ps(out+8*r, acc[r][0]);
    }
  }

  // Stride 1 filtering with real taps, in passes of filtPassRAvx2
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtBcastRAvx2(float const * const in, const int outLen,
      const int step, float const * const taps, const int flen,
      float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-32; pos+=32)
    {
      filtPassRAvx2<4, 2, false>(in+pos, step, taps, flen, out+pos, nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __m256i mk[4];
    for(int r=0; r<4; ++r)
    {
      mk[r] = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[std::min(std::max(rem-8*r, 0), 8)]));
    }
    if(rem<=8) filtPassRAvx2<1, 4, true>(in+pos, step, taps, flen, out+pos, mk);
    else if(rem<=16) filtPassRAvx2<2, 4, true>(in+pos, step, taps, flen,
        out+pos, mk);
    else filtPassRAvx2<4, 2, true>(in+pos, step, taps, flen, out+pos, mk);
  }

  // One pass of stride 1 filtering of complex data with complex taps, 4*NREG
  // outputs
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtPassCCAvx2(float const * const in, float const * const taps,
      const int flen, float * const out, __m256i const * const mk)
  {
    __m256 acc1[NREG][NACC], acc2[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t)
      {
        acc1[r][t] = _mm256_setzero_ps();
        acc2[r][t] = _mm256_setzero_ps();
      }
    }
    __m256 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m256 tapRe = _mm256_set1_ps(taps[2*(tapIdx+t)]);
        const __m256 tapIm = _mm256_set1_ps(taps[2*(tapIdx+t)+1]);
        float const * const pdata = in + 2*(tapIdx+t);
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mk[r]);
          else dataReg = _mm256_loadu_ps(pdata+8*r);
          acc1[r][t] = _mm256_fmadd_ps(dataReg, tapRe, acc1[r][t]);
          acc2[r][t] = _mm256_fmadd_ps(dataReg, tapIm, acc2[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m256 tapRe = _mm256_set1_ps(taps[2*tapIdx]);
      const __m256 tapIm = _mm256_set1_ps(taps[2*tapIdx+1]);
      float const * const pdata = in + 2*tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mk[r]);
        else dataReg = _mm256_loadu_ps(pdata+8*r);
        acc1[r][0] = _mm256_fmadd_ps(dataReg, tapRe, acc1[r][0]);
        acc2[r][0] = _mm256_fmadd_ps(dataReg, tapIm, acc2[r][0]);
      }
    }
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t)
      {
        acc1[r][0] = _mm256_add_ps(acc1[r][0], acc1[r][t]);
        acc2[r][0] = _mm256_add_ps(acc2[r][0], acc2[r][t]);
      }
      // [ac-bd, bc+ad]: acc1 - swapped acc2 (even), acc1 + swapped acc2 (odd)
      const __m256 res = _mm256_addsub_ps(acc1[r][0],
          _mm256_permute_ps(acc2[r][0], 0xb1));
      if constexpr (MASK) _mm256_maskstore_ps(out+8*r, mk[r], res);
      else _mm256_storeu_ps(out+8*r, res);
    }
  }

  // Stride 1 filtering of complex data with complex taps, in passes of
  // filtPassCCAvx2
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtBcastCCAvx2(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-16; pos+=16)
    {
      filtPassCCAvx2<4, 1, false>(in+2*pos, taps, flen, out+2*pos, nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __m256i mk[4];
    for(int r=0; r<4; ++r)
    {
      mk[r] = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[2*std::min(std::max(rem-4*r, 0), 4)]));
    }
    if(rem<=4) filtPassCCAvx2<1, 4, true>(in+2*pos, taps, flen, out+2*pos, mk);
    else if(rem<=8) filtPassCCAvx2<2, 2, true>(in+2*pos, taps, flen, out+2*pos,
        mk);
    else filtPassCCAvx2<4, 1, true>(in+2*pos, taps, flen, out+2*pos, mk);
  }

  // One pass of stride 1 filtering of real data with complex taps, 8*NREG
  // outputs
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtPassRCAvx2(float const * const in, float const * const taps,
      const int flen, float * const out, __m256i const * const mx,
      __m256i const * const mo)
  {
    __m256 accr[NREG][NACC], acci[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t)
      {
        accr[r][t] = _mm256_setzero_ps();
        acci[r][t] = _mm256_setzero_ps();
      }
    }
    __m256 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m256 tapRe = _mm256_set1_ps(taps[2*(tapIdx+t)]);
        const __m256 tapIm = _mm256_set1_ps(taps[2*(tapIdx+t)+1]);
        float const * const pdata = in + tapIdx + t;
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mx[r]);
          else dataReg = _mm256_loadu_ps(pdata+8*r);
          accr[r][t] = _mm256_fmadd_ps(dataReg, tapRe, accr[r][t]);
          acci[r][t] = _mm256_fmadd_ps(dataReg, tapIm, acci[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m256 tapRe = _mm256_set1_ps(taps[2*tapIdx]);
      const __m256 tapIm = _mm256_set1_ps(taps[2*tapIdx+1]);
      float const * const pdata = in + tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mx[r]);
        else dataReg = _mm256_loadu_ps(pdata+8*r);
        accr[r][0] = _mm256_fmadd_ps(dataReg, tapRe, accr[r][0]);
        acci[r][0] = _mm256_fmadd_ps(dataReg, tapIm, acci[r][0]);
      }
    }
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t)
      {
        accr[r][0] = _mm256_add_ps(accr[r][0], accr[r][t]);
        acci[r][0] = _mm256_add_ps(acci[r][0], acci[r][t]);
      }
      // interleave: [r0 i0 r1 i1 | r4 i4 r5 i5] and [r2 i2 r3 i3 | r6 i6 r7 i7]
      const __m256 ul = _mm256_unpacklo_ps(accr[r][0], acci[r][0]);
      const __m256 uh = _mm256_unpackhi_ps(accr[r][0], acci[r][0]);
      const __m256 lo = _mm256_permute2f128_ps(ul, uh, 0x20);
      const __m256 hi = _mm256_permute2f128_ps(ul, uh, 0x31);
      if constexpr (MASK)
      {
        _mm256_maskstore_ps(out+16*r, mo[2*r], lo);
        _mm256_maskstore_ps(out+16*r+8, mo[2*r+1], hi);
      }
      else
      {
        _mm256_storeu_ps(out+16*r, lo);
        _mm256_storeu_ps(out+16*r+8, hi);
      }
    }
  }

  // Stride 1 filtering of real data with complex taps, in passes of
  // filtPassRCAvx2
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtBcastRCAvx2(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-16; pos+=16)
    {
      filtPassRCAvx2<2, 2, false>(in+pos, taps, flen, out+2*pos, nullptr,
          nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __m256i mx[2], mo[4];
    for(int r=0; r<2; ++r)
    {
      mx[r] = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[std::min(std::max(rem-8*r, 0), 8)]));
    }
    for(int r=0; r<4; ++r)
    {
      mo[r] = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[2*std::min(std::max(rem-4*r, 0), 4)]));
    }
    if(rem<=8) filtPassRCAvx2<1, 4, true>(in+pos, taps, flen, out+2*pos, mx,
        mo);
    else filtPassRCAvx2<2, 2, true>(in+pos, taps, flen, out+2*pos, mx, mo);
  }

  // NOUT real*real dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtDotRRAvx2(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc)
  {
    for(int n=0; n<NOUT; ++n) acc[n] = _mm256_setzero_ps();
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=8)
    {
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm256_fmadd_ps(_mm256_loadu_ps(data[n]+tapIdx),
            _mm256_loadu_ps(taps[n]+tapIdx), acc[n]);
      }
    }
    if(tr)
    {
      const __m256i mt = _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[tr]));
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm256_fmadd_ps(_mm256_maskload_ps(data[n]+tapIdx, mt),
            _mm256_maskload_ps(taps[n]+tapIdx, mt), acc[n]);
      }
    }
  }

  // NOUT complex*real dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtDotCRAvx2(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc)
  {
    for(int n=0; n<NOUT; ++n) acc[n] = _mm256_setzero_ps();
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=4)
    {
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm256_fmadd_ps(_mm256_loadu_ps(data[n]+2*tapIdx),
            filtDupAvx2(_mm_loadu_ps(taps[n]+tapIdx)), acc[n]);
      }
    }
    if(tr)
    {
      const __m256i mt = _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*tr]));
      const __m128i mb = _mm_load_si128(
          reinterpret_cast<__m128i const *>(masks[tr]));
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm256_fmadd_ps(_mm256_maskload_ps(data[n]+2*tapIdx, mt),
            filtDupAvx2(_mm_maskload_ps(taps[n]+tapIdx, mb)), acc[n]);
      }
    }
  }

  // NOUT complex*complex dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void filtDotCCAvx2(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc)
  {
    __m256 acc2[NOUT], dataReg, tapReg;
    for(int n=0; n<NOUT; ++n)
    {
      acc[n] = _mm256_setzero_ps();
      acc2[n] = _mm256_setzero_ps();
    }
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=4)
    {
      for(int n=0; n<NOUT; ++n)
      {
        dataReg = _mm256_loadu_ps(data[n]+2*tapIdx);
        tapReg = _mm256_loadu_ps(taps[n]+2*tapIdx);
        // [xc,yd] and [xd,yc]
        acc[n] = _mm256_fmadd_ps(dataReg, tapReg, acc[n]);
        acc2[n] = _mm256_fmadd_ps(dataReg, _mm256_permute_ps(tapReg, 0xb1),
            acc2[n]);
      }
    }
    if(tr)
    {
      const __m256i mt = _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*tr]));
      for(int n=0; n<NOUT; ++n)
      {
        dataReg = _mm256_maskload_ps(data[n]+2*tapIdx, mt);
        tapReg = _mm256_maskload_ps(taps[n]+2*tapIdx, mt);
        acc[n] = _mm256_fmadd_ps(dataReg, tapReg, acc[n]);
        acc2[n] = _mm256_fmadd_ps(dataReg, _mm256_permute_ps(tapReg, 0xb1),
            acc2[n]);
      }
    }
    // negate yd (the odd lanes of acc), then interleave with acc2 so that the
    // even lanes hold xc and -yd and the odd lanes xd and yc
    const __m256 neg = _mm256_castsi256_ps(_mm256_set1_epi64x(
        static_cast<long long>(0x8000000000000000ULL)));
    for(int n=0; n<NOUT; ++n)
    {
      const __m256 flip = _mm256_xor_ps(acc[n], neg);
      acc[n] = _mm256_add_ps(_mm256_unpacklo_ps(flip, acc2[n]),
          _mm256_unpackhi_ps(flip, acc2[n]));
    }
  }

  // One pass of stride 1 filtering with real taps, 8*NREG output floats
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtPassRAvx(float const * const in, const int step,
      float const * const taps, const int flen, float * const out,
      __m256i const * const mk)
  {
    __m256 acc[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t) acc[r][t] = _mm256_setzero_ps();
    }
    __m256 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m256 tapReg = _mm256_set1_ps(taps[tapIdx+t]);
        float const * const pdata = in + step*(tapIdx+t);
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mk[r]);
          else dataReg = _mm256_loadu_ps(pdata+8*r);
          acc[r][t] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapReg), acc[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m256 tapReg = _mm256_set1_ps(taps[tapIdx]);
      float const * const pdata = in + step*tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mk[r]);
        else dataReg = _mm256_loadu_ps(pdata+8*r);
        acc[r][0] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapReg), acc[r][0]);
      }
    }
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t) acc[r][0] = _mm256_add_ps(acc[r][0], acc[r][t]);
      if constexpr (MASK) _mm256_maskstore_ps(out+8*r, mk[r], acc[r][0]);
      else _mm256_storeu_ps(out+8*r, acc[r][0]);
    }
  }

  // Stride 1 filtering with real taps, in passes of filtPassRAvx
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtBcastRAvx(float const * const in, const int outLen,
      const int step, float const * const taps, const int flen,
      float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-32; pos+=32)
    {
      filtPassRAvx<4, 2, false>(in+pos, step, taps, flen, out+pos, nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __m256i mk[4];
    for(int r=0; r<4; ++r)
    {
      mk[r] = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[std::min(std::max(rem-8*r, 0), 8)]));
    }
    if(rem<=8) filtPassRAvx<1, 4, true>(in+pos, step, taps, flen, out+pos, mk);
    else if(rem<=16) filtPassRAvx<2, 4, true>(in+pos, step, taps, flen, out+pos,
        mk);
    else filtPassRAvx<4, 2, true>(in+pos, step, taps, flen, out+pos, mk);
  }

  // One pass of stride 1 filtering of complex data with complex taps, 4*NREG
  // outputs
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtPassCCAvx(float const * const in, float const * const taps,
      const int flen, float * const out, __m256i const * const mk)
  {
    __m256 acc1[NREG][NACC], acc2[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t)
      {
        acc1[r][t] = _mm256_setzero_ps();
        acc2[r][t] = _mm256_setzero_ps();
      }
    }
    __m256 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m256 tapRe = _mm256_set1_ps(taps[2*(tapIdx+t)]);
        const __m256 tapIm = _mm256_set1_ps(taps[2*(tapIdx+t)+1]);
        float const * const pdata = in + 2*(tapIdx+t);
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mk[r]);
          else dataReg = _mm256_loadu_ps(pdata+8*r);
          acc1[r][t] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapRe), acc1[r][t]);
          acc2[r][t] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapIm), acc2[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m256 tapRe = _mm256_set1_ps(taps[2*tapIdx]);
      const __m256 tapIm = _mm256_set1_ps(taps[2*tapIdx+1]);
      float const * const pdata = in + 2*tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mk[r]);
        else dataReg = _mm256_loadu_ps(pdata+8*r);
        acc1[r][0] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapRe), acc1[r][0]);
        acc2[r][0] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapIm), acc2[r][0]);
      }
    }
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t)
      {
        acc1[r][0] = _mm256_add_ps(acc1[r][0], acc1[r][t]);
        acc2[r][0] = _mm256_add_ps(acc2[r][0], acc2[r][t]);
      }
      // [ac-bd, bc+ad]: acc1 - swapped acc2 (even), acc1 + swapped acc2 (odd)
      const __m256 res = _mm256_addsub_ps(acc1[r][0],
          _mm256_permute_ps(acc2[r][0], 0xb1));
      if constexpr (MASK) _mm256_maskstore_ps(out+8*r, mk[r], res);
      else _mm256_storeu_ps(out+8*r, res);
    }
  }

  // Stride 1 filtering of complex data with complex taps, in passes of
  // filtPassCCAvx
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtBcastCCAvx(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-16; pos+=16)
    {
      filtPassCCAvx<4, 1, false>(in+2*pos, taps, flen, out+2*pos, nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __m256i mk[4];
    for(int r=0; r<4; ++r)
    {
      mk[r] = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[2*std::min(std::max(rem-4*r, 0), 4)]));
    }
    if(rem<=4) filtPassCCAvx<1, 4, true>(in+2*pos, taps, flen, out+2*pos, mk);
    else if(rem<=8) filtPassCCAvx<2, 2, true>(in+2*pos, taps, flen, out+2*pos,
        mk);
    else filtPassCCAvx<4, 1, true>(in+2*pos, taps, flen, out+2*pos, mk);
  }

  // One pass of stride 1 filtering of real data with complex taps, 8*NREG
  // outputs
  template<int NREG, int NACC, bool MASK>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtPassRCAvx(float const * const in, float const * const taps,
      const int flen, float * const out, __m256i const * const mx,
      __m256i const * const mo)
  {
    __m256 accr[NREG][NACC], acci[NREG][NACC];
    for(int r=0; r<NREG; ++r)
    {
      for(int t=0; t<NACC; ++t)
      {
        accr[r][t] = _mm256_setzero_ps();
        acci[r][t] = _mm256_setzero_ps();
      }
    }
    __m256 dataReg;
    int tapIdx = 0;
    for(; tapIdx<=flen-NACC; tapIdx+=NACC)
    {
      for(int t=0; t<NACC; ++t)
      {
        const __m256 tapRe = _mm256_set1_ps(taps[2*(tapIdx+t)]);
        const __m256 tapIm = _mm256_set1_ps(taps[2*(tapIdx+t)+1]);
        float const * const pdata = in + tapIdx + t;
        for(int r=0; r<NREG; ++r)
        {
          if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mx[r]);
          else dataReg = _mm256_loadu_ps(pdata+8*r);
          accr[r][t] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapRe), accr[r][t]);
          acci[r][t] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapIm), acci[r][t]);
        }
      }
    }
    for(; tapIdx<flen; ++tapIdx) // fewer than NACC taps left
    {
      const __m256 tapRe = _mm256_set1_ps(taps[2*tapIdx]);
      const __m256 tapIm = _mm256_set1_ps(taps[2*tapIdx+1]);
      float const * const pdata = in + tapIdx;
      for(int r=0; r<NREG; ++r)
      {
        if constexpr (MASK) dataReg = _mm256_maskload_ps(pdata+8*r, mx[r]);
        else dataReg = _mm256_loadu_ps(pdata+8*r);
        accr[r][0] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapRe), accr[r][0]);
        acci[r][0] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapIm), acci[r][0]);
      }
    }
    for(int r=0; r<NREG; ++r)
    {
      for(int t=1; t<NACC; ++t)
      {
        accr[r][0] = _mm256_add_ps(accr[r][0], accr[r][t]);
        acci[r][0] = _mm256_add_ps(acci[r][0], acci[r][t]);
      }
      // interleave: [r0 i0 r1 i1 | r4 i4 r5 i5] and [r2 i2 r3 i3 | r6 i6 r7 i7]
      const __m256 ul = _mm256_unpacklo_ps(accr[r][0], acci[r][0]);
      const __m256 uh = _mm256_unpackhi_ps(accr[r][0], acci[r][0]);
      const __m256 lo = _mm256_permute2f128_ps(ul, uh, 0x20);
      const __m256 hi = _mm256_permute2f128_ps(ul, uh, 0x31);
      if constexpr (MASK)
      {
        _mm256_maskstore_ps(out+16*r, mo[2*r], lo);
        _mm256_maskstore_ps(out+16*r+8, mo[2*r+1], hi);
      }
      else
      {
        _mm256_storeu_ps(out+16*r, lo);
        _mm256_storeu_ps(out+16*r+8, hi);
      }
    }
  }

  // Stride 1 filtering of real data with complex taps, in passes of
  // filtPassRCAvx
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtBcastRCAvx(float const * const in, const int outLen,
      float const * const taps, const int flen, float * const out)
  {
    int pos = 0;
    for(; pos<=outLen-16; pos+=16)
    {
      filtPassRCAvx<2, 2, false>(in+pos, taps, flen, out+2*pos, nullptr,
          nullptr);
    }
    const int rem = outLen-pos;
    if(rem<=0) return;
    __m256i mx[2], mo[4];
    for(int r=0; r<2; ++r)
    {
      mx[r] = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[std::min(std::max(rem-8*r, 0), 8)]));
    }
    for(int r=0; r<4; ++r)
    {
      mo[r] = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[2*std::min(std::max(rem-4*r, 0), 4)]));
    }
    if(rem<=8) filtPassRCAvx<1, 4, true>(in+pos, taps, flen, out+2*pos, mx, mo);
    else filtPassRCAvx<2, 2, true>(in+pos, taps, flen, out+2*pos, mx, mo);
  }

  // NOUT real*real dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtDotRRAvx(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc)
  {
    for(int n=0; n<NOUT; ++n) acc[n] = _mm256_setzero_ps();
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=8)
    {
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm256_add_ps(_mm256_mul_ps(_mm256_loadu_ps(data[n]+tapIdx),
            _mm256_loadu_ps(taps[n]+tapIdx)), acc[n]);
      }
    }
    if(tr)
    {
      const __m256i mt = _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[tr]));
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm256_add_ps(
            _mm256_mul_ps(_mm256_maskload_ps(data[n]+tapIdx, mt),
            _mm256_maskload_ps(taps[n]+tapIdx, mt)), acc[n]);
      }
    }
  }

  // NOUT complex*real dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtDotCRAvx(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc)
  {
    for(int n=0; n<NOUT; ++n) acc[n] = _mm256_setzero_ps();
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=4)
    {
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm256_add_ps(_mm256_mul_ps(_mm256_loadu_ps(data[n]+2*tapIdx),
            filtDupAvx(_mm_loadu_ps(taps[n]+tapIdx))), acc[n]);
      }
    }
    if(tr)
    {
      const __m256i mt = _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*tr]));
      const __m128i mb = _mm_load_si128(
          reinterpret_cast<__m128i const *>(masks[tr]));
      for(int n=0; n<NOUT; ++n)
      {
        acc[n] = _mm256_add_ps(
            _mm256_mul_ps(_mm256_maskload_ps(data[n]+2*tapIdx, mt),
            filtDupAvx(_mm_maskload_ps(taps[n]+tapIdx, mb))), acc[n]);
      }
    }
  }

  // NOUT complex*complex dot-products for dynamicFilter
  template<int NOUT>
  __attribute__((__target__("avx"), __always_inline__))
  inline void filtDotCCAvx(float const * const * const data,
      float const * const * const taps, const int nf, const int tr,
      __m256 * const acc)
  {
    __m256 acc2[NOUT], dataReg, tapReg;
    for(int n=0; n<NOUT; ++n)
    {
      acc[n] = _mm256_setzero_ps();
      acc2[n] = _mm256_setzero_ps();
    }
    int tapIdx = 0;
    for(int c=0; c<nf; ++c, tapIdx+=4)
    {
      for(int n=0; n<NOUT; ++n)
      {
        dataReg = _mm256_loadu_ps(data[n]+2*tapIdx);
        tapReg = _mm256_loadu_ps(taps[n]+2*tapIdx);
        // [xc,yd] and [xd,yc]
        acc[n] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapReg), acc[n]);
        acc2[n] = _mm256_add_ps(
            _mm256_mul_ps(dataReg, _mm256_permute_ps(tapReg, 0xb1)), acc2[n]);
      }
    }
    if(tr)
    {
      const __m256i mt = _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*tr]));
      for(int n=0; n<NOUT; ++n)
      {
        dataReg = _mm256_maskload_ps(data[n]+2*tapIdx, mt);
        tapReg = _mm256_maskload_ps(taps[n]+2*tapIdx, mt);
        acc[n] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapReg), acc[n]);
        acc2[n] = _mm256_add_ps(
            _mm256_mul_ps(dataReg, _mm256_permute_ps(tapReg, 0xb1)), acc2[n]);
      }
    }
    // negate yd (the odd lanes of acc), then interleave with acc2 so that the
    // even lanes hold xc and -yd and the odd lanes xd and yc
    const __m256 neg = _mm256_castsi256_ps(_mm256_set1_epi64x(
        static_cast<long long>(0x8000000000000000ULL)));
    for(int n=0; n<NOUT; ++n)
    {
      const __m256 flip = _mm256_xor_ps(acc[n], neg);
      acc[n] = _mm256_add_ps(_mm256_unpacklo_ps(flip, acc2[n]),
          _mm256_unpackhi_ps(flip, acc2[n]));
    }
  }

  //======================================================//
  // Polyphase Filter Bank Helper Function Implementation //
  //======================================================//
  // Nearest filter and input offset of 8 phases (less bankStart)
  __attribute__((__target__("avx512f"), __always_inline__))
  inline void polyIdx512(const __m512d phase, const __m512d nfiltReg,
      const __m512d scaleReg, __m256i& filtIdx, __m256i& dataIdx)
  {
    const __m512d one = _mm512_set1_pd(1.0);
    // the largest double below 0.5: floor(x+half) is round(x) for every
    // x >= 0 (floor(x+0.5) would round 0.49999999999999994 up to 1)
    const __m512d half = _mm512_set1_pd(0.5-0x1p-54);
    // whole samples, then the nearest filter: the position in the bank in
    // filters (0 to nfilters) plus half, with one rounding in the FMA, where
    // the default versions round the position before round() (the two can
    // only differ for a position within rounding error of halfway between
    // two filters)
    __m512d whole = _mm512_roundscale_pd(phase,
        _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    __m512d filt = _mm512_roundscale_pd(_mm512_fmadd_pd(
        _mm512_sub_pd(phase, whole), nfiltReg, half),
        _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    // filter nfilters is filter 0 of the next sample
    const __mmask8 wrap = _mm512_cmp_pd_mask(filt, nfiltReg, _CMP_EQ_OQ);
    filt = _mm512_mask_sub_pd(filt, wrap, filt, nfiltReg);
    whole = _mm512_mask_add_pd(whole, wrap, whole, one);
    filtIdx = _mm512_cvttpd_epi32(_mm512_mul_pd(filt, scaleReg));
    dataIdx = _mm512_cvttpd_epi32(whole);
  }

  // Nearest filter and input offset of 4 phases (less bankStart)
  __attribute__((__target__("avx2,fma"), __always_inline__))
  inline void polyIdxAvx2(const __m256d phase, const __m256d nfiltReg,
      const __m256d scaleReg, __m128i& filtIdx, __m128i& dataIdx)
  {
    // as polyIdx512, with compares into all-ones lanes in place of masks
    const __m256d one = _mm256_set1_pd(1.0);
    const __m256d half = _mm256_set1_pd(0.5-0x1p-54);
    __m256d whole = _mm256_round_pd(phase,
        _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    __m256d filt = _mm256_round_pd(_mm256_fmadd_pd(
        _mm256_sub_pd(phase, whole), nfiltReg, half),
        _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    // filter nfilters is filter 0 of the next sample
    const __m256d wrap = _mm256_cmp_pd(filt, nfiltReg, _CMP_EQ_OQ);
    filt = _mm256_andnot_pd(wrap, filt);
    whole = _mm256_add_pd(whole, _mm256_and_pd(wrap, one));
    filtIdx = _mm256_cvttpd_epi32(_mm256_mul_pd(filt, scaleReg));
    dataIdx = _mm256_cvttpd_epi32(whole);
  }

  // Nearest filter and input offset of 4 phases (less bankStart)
  __attribute__((__target__("avx"), __always_inline__))
  inline void polyIdxAvx(const __m256d phase, const __m256d nfiltReg,
      const __m256d scaleReg, __m128i& filtIdx, __m128i& dataIdx)
  {
    // as polyIdxAvx2, with the position rounded before the add of half, as
    // in the default versions
    const __m256d one = _mm256_set1_pd(1.0);
    const __m256d half = _mm256_set1_pd(0.5-0x1p-54);
    __m256d whole = _mm256_round_pd(phase,
        _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    __m256d filt = _mm256_round_pd(_mm256_add_pd(_mm256_mul_pd(
        _mm256_sub_pd(phase, whole), nfiltReg), half),
        _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    // filter nfilters is filter 0 of the next sample
    const __m256d wrap = _mm256_cmp_pd(filt, nfiltReg, _CMP_EQ_OQ);
    filt = _mm256_andnot_pd(wrap, filt);
    whole = _mm256_add_pd(whole, _mm256_and_pd(wrap, one));
    filtIdx = _mm256_cvttpd_epi32(_mm256_mul_pd(filt, scaleReg));
    dataIdx = _mm256_cvttpd_epi32(whole);
  }

  //================================//
  // Filter Function Implementation //
  //================================//
  // real x real filter operation
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void filter(float const * const in, const int len, const int stride,
      float const * const filt, const int flen, float * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastR512(in, len, 1, filt, fl, out);
      return;
    }
    // other strides: the taps along the lanes, 16 outputs at a time, each
    // register of taps loaded once for all 16
    const int nf = fl>>4; // full registers of taps
    const int tr = fl&15; // taps left over
    const __mmask16 mt = mask16(tr);
    __m512 acc[16];
    // offset of the input of accumulator m, which computes output filtOut16(m)
    // of the group
    std::ptrdiff_t off[16];
    for(int m=0; m<16; ++m)
    {
      off[m] = static_cast<std::ptrdiff_t>(filtOut16(m))*stride;
    }
    for(int i=0; i<len; i+=16)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<16)
      {
        for(int m=0; m<16; ++m)
        {
          off[m] = static_cast<std::ptrdiff_t>(
              std::min(filtOut16(m), cnt-1))*stride;
        }
      }
      float const * const pgroup = in + static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<16; ++m) acc[m] = _mm512_setzero_ps();
      int tapIdx = 0;
      for(int c=0; c<nf; ++c, tapIdx+=16)
      {
        const __m512 tapReg = _mm512_loadu_ps(&filt[tapIdx]);
        for(int m=0; m<16; ++m)
        {
          acc[m] = _mm512_fmadd_ps(_mm512_loadu_ps(pgroup+off[m]+tapIdx),
              tapReg, acc[m]);
        }
      }
      if(tr)
      {
        const __m512 tapReg = _mm512_maskz_loadu_ps(mt, &filt[tapIdx]);
        for(int m=0; m<16; ++m)
        {
          acc[m] = _mm512_fmadd_ps(
              _mm512_maskz_loadu_ps(mt, pgroup+off[m]+tapIdx), tapReg, acc[m]);
        }
      }
      const __m512 res = filtReduce16x512(acc);
      if(cnt>=16) _mm512_storeu_ps(&out[i], res);
      else _mm512_mask_storeu_ps(&out[i], mask16(cnt), res);
    }
    return;
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void filter(float const * const in, const int len, const int stride,
      float const * const filt, const int flen, float * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastRAvx2(in, len, 1, filt, fl, out);
      return;
    }
    // other strides: the taps along the lanes, 8 outputs at a time, each
    // register of taps loaded once for all 8
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    const __m256i mt = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[tr]));
    __m256 acc[8];
    // offset of the input of accumulator m, which computes output filtOut8(m)
    // of the group
    std::ptrdiff_t off[8];
    for(int m=0; m<8; ++m)
    {
      off[m] = static_cast<std::ptrdiff_t>(filtOut8(m))*stride;
    }
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<8)
      {
        for(int m=0; m<8; ++m)
        {
          off[m] = static_cast<std::ptrdiff_t>(
              std::min(filtOut8(m), cnt-1))*stride;
        }
      }
      float const * const pgroup = in + static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m) acc[m] = _mm256_setzero_ps();
      int tapIdx = 0;
      for(int c=0; c<nf; ++c, tapIdx+=8)
      {
        const __m256 tapReg = _mm256_loadu_ps(&filt[tapIdx]);
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_fmadd_ps(_mm256_loadu_ps(pgroup+off[m]+tapIdx),
              tapReg, acc[m]);
        }
      }
      if(tr)
      {
        const __m256 tapReg = _mm256_maskload_ps(&filt[tapIdx], mt);
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_fmadd_ps(_mm256_maskload_ps(pgroup+off[m]+tapIdx, mt),
              tapReg, acc[m]);
        }
      }
      const __m256 res = filtReduce8x256(acc);
      if(cnt>=8) _mm256_storeu_ps(&out[i], res);
      else _mm256_maskstore_ps(&out[i], _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[cnt])), res);
    }
    return;
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void filter(float const * const in, const int len, const int stride,
      float const * const filt, const int flen, float * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastRAvx(in, len, 1, filt, fl, out);
      return;
    }
    // other strides: the taps along the lanes, 8 outputs at a time, each
    // register of taps loaded once for all 8
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    const __m256i mt = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[tr]));
    __m256 acc[8];
    // offset of the input of accumulator m, which computes output filtOut8(m)
    // of the group
    std::ptrdiff_t off[8];
    for(int m=0; m<8; ++m)
    {
      off[m] = static_cast<std::ptrdiff_t>(filtOut8(m))*stride;
    }
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<8)
      {
        for(int m=0; m<8; ++m)
        {
          off[m] = static_cast<std::ptrdiff_t>(
              std::min(filtOut8(m), cnt-1))*stride;
        }
      }
      float const * const pgroup = in + static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m) acc[m] = _mm256_setzero_ps();
      int tapIdx = 0;
      for(int c=0; c<nf; ++c, tapIdx+=8)
      {
        const __m256 tapReg = _mm256_loadu_ps(&filt[tapIdx]);
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_add_ps(
              _mm256_mul_ps(_mm256_loadu_ps(pgroup+off[m]+tapIdx), tapReg),
              acc[m]);
        }
      }
      if(tr)
      {
        const __m256 tapReg = _mm256_maskload_ps(&filt[tapIdx], mt);
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_add_ps(
              _mm256_mul_ps(_mm256_maskload_ps(pgroup+off[m]+tapIdx, mt),
              tapReg), acc[m]);
        }
      }
      const __m256 res = filtReduce8x256(acc);
      if(cnt>=8) _mm256_storeu_ps(&out[i], res);
      else _mm256_maskstore_ps(&out[i], _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[cnt])), res);
    }
    return;
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void filter(float const * const in, const int len, const int stride,
      float const * const filt, const int flen, float * const out)
  {
    int offset = 0; // current offset in input buffer for next dot-product
    float val;      // output value to avoid overwriting input when out=in
    for(int i=0; i<len; ++i)
    {
      val = 0.0f;
      for(int j=0; j<flen; ++j)
      {
        val += in[offset+j]*filt[j];
      }
      offset += stride;
      out[i] = val;
    }
    return;
  }
  
  // complex x complex filter operation
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void filter(complex<float> const * const in, const int len,
      const int stride, complex<float> const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pin = reinterpret_cast<float const *>(in);
    float const * const pfilt = reinterpret_cast<float const *>(filt);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastCC512(pin, len, pfilt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 8 outputs at a time; acc1
    // collects in times the real parts of the taps and acc2 in times the
    // imaginary parts, each duplicated once for all 8 ([c0,c0,c1,c1,...] and
    // [d0,d0,d1,d1,...]), and at the end the swapped parts of acc2 are
    // subtracted from and added to acc1 (re = ac-bd, im = bc+ad)
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    const __mmask16 mt = mask16(2*tr);
    const __m512 one = _mm512_set1_ps(1.0f);
    __m512 acc1[8], acc2[8];
    // offset (in floats) of the input of accumulator m, which computes output
    // filtOut8c(m) of the group
    std::ptrdiff_t off[8];
    for(int m=0; m<8; ++m)
    {
      off[m] = 2*static_cast<std::ptrdiff_t>(filtOut8c(m))*stride;
    }
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<8)
      {
        for(int m=0; m<8; ++m)
        {
          off[m] = 2*static_cast<std::ptrdiff_t>(
              std::min(filtOut8c(m), cnt-1))*stride;
        }
      }
      float const * const pgroup = pin +
          2*static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m)
      {
        acc1[m] = _mm512_setzero_ps();
        acc2[m] = _mm512_setzero_ps();
      }
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=8)
      {
        const __m512 tapReg = _mm512_loadu_ps(pfilt+2*tapIdx);
        const __m512 tapRe = _mm512_moveldup_ps(tapReg);
        const __m512 tapIm = _mm512_movehdup_ps(tapReg);
        for(int m=0; m<8; ++m)
        {
          const __m512 dataReg = _mm512_loadu_ps(pgroup+off[m]+2*tapIdx);
          acc1[m] = _mm512_fmadd_ps(dataReg, tapRe, acc1[m]);
          acc2[m] = _mm512_fmadd_ps(dataReg, tapIm, acc2[m]);
        }
      }
      if(tr)
      {
        const __m512 tapReg = _mm512_maskz_loadu_ps(mt, pfilt+2*tapIdx);
        const __m512 tapRe = _mm512_moveldup_ps(tapReg);
        const __m512 tapIm = _mm512_movehdup_ps(tapReg);
        for(int m=0; m<8; ++m)
        {
          const __m512 dataReg = _mm512_maskz_loadu_ps(mt,
              pgroup+off[m]+2*tapIdx);
          acc1[m] = _mm512_fmadd_ps(dataReg, tapRe, acc1[m]);
          acc2[m] = _mm512_fmadd_ps(dataReg, tapIm, acc2[m]);
        }
      }
      for(int m=0; m<8; ++m)
      {
        acc1[m] = _mm512_fmaddsub_ps(acc1[m], one,
            _mm512_permute_ps(acc2[m], 0xb1));
      }
      const __m512 res = filtReduce8c512(acc1);
      if(cnt>=8) _mm512_storeu_ps(pout+2*i, res);
      else _mm512_mask_storeu_ps(pout+2*i, mask16(2*cnt), res);
    }
    return;
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void filter(complex<float> const * const in, const int len,
      const int stride, complex<float> const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pin = reinterpret_cast<float const *>(in);
    float const * const pfilt = reinterpret_cast<float const *>(filt);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastCCAvx2(pin, len, pfilt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 4 outputs at a time; acc1
    // collects in times the real parts of the taps and acc2 in times the
    // imaginary parts, each duplicated once for all 4 ([c0,c0,c1,c1,...] and
    // [d0,d0,d1,d1,...]), and at the end the swapped parts of acc2 are
    // subtracted from and added to acc1 (re = ac-bd, im = bc+ad)
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    const __m256i mt = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[2*tr]));
    __m256 acc1[4], acc2[4];
    // offset (in floats) of the input of accumulator m, which computes output
    // filtOut4c(m) of the group
    std::ptrdiff_t off[4];
    for(int m=0; m<4; ++m)
    {
      off[m] = 2*static_cast<std::ptrdiff_t>(filtOut4c(m))*stride;
    }
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<4)
      {
        for(int m=0; m<4; ++m)
        {
          off[m] = 2*static_cast<std::ptrdiff_t>(
              std::min(filtOut4c(m), cnt-1))*stride;
        }
      }
      float const * const pgroup = pin +
          2*static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<4; ++m)
      {
        acc1[m] = _mm256_setzero_ps();
        acc2[m] = _mm256_setzero_ps();
      }
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=4)
      {
        const __m256 tapReg = _mm256_loadu_ps(pfilt+2*tapIdx);
        const __m256 tapRe = _mm256_moveldup_ps(tapReg);
        const __m256 tapIm = _mm256_movehdup_ps(tapReg);
        for(int m=0; m<4; ++m)
        {
          const __m256 dataReg = _mm256_loadu_ps(pgroup+off[m]+2*tapIdx);
          acc1[m] = _mm256_fmadd_ps(dataReg, tapRe, acc1[m]);
          acc2[m] = _mm256_fmadd_ps(dataReg, tapIm, acc2[m]);
        }
      }
      if(tr)
      {
        const __m256 tapReg = _mm256_maskload_ps(pfilt+2*tapIdx, mt);
        const __m256 tapRe = _mm256_moveldup_ps(tapReg);
        const __m256 tapIm = _mm256_movehdup_ps(tapReg);
        for(int m=0; m<4; ++m)
        {
          const __m256 dataReg = _mm256_maskload_ps(pgroup+off[m]+2*tapIdx, mt);
          acc1[m] = _mm256_fmadd_ps(dataReg, tapRe, acc1[m]);
          acc2[m] = _mm256_fmadd_ps(dataReg, tapIm, acc2[m]);
        }
      }
      for(int m=0; m<4; ++m)
      {
        acc1[m] = _mm256_addsub_ps(acc1[m], _mm256_permute_ps(acc2[m], 0xb1));
      }
      const __m256 res = filtReduce4c256(acc1);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void filter(complex<float> const * const in, const int len,
      const int stride, complex<float> const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pin = reinterpret_cast<float const *>(in);
    float const * const pfilt = reinterpret_cast<float const *>(filt);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastCCAvx(pin, len, pfilt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 4 outputs at a time; acc1
    // collects in times the real parts of the taps and acc2 in times the
    // imaginary parts, each duplicated once for all 4 ([c0,c0,c1,c1,...] and
    // [d0,d0,d1,d1,...]), and at the end the swapped parts of acc2 are
    // subtracted from and added to acc1 (re = ac-bd, im = bc+ad)
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    const __m256i mt = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[2*tr]));
    __m256 acc1[4], acc2[4];
    // offset (in floats) of the input of accumulator m, which computes output
    // filtOut4c(m) of the group
    std::ptrdiff_t off[4];
    for(int m=0; m<4; ++m)
    {
      off[m] = 2*static_cast<std::ptrdiff_t>(filtOut4c(m))*stride;
    }
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<4)
      {
        for(int m=0; m<4; ++m)
        {
          off[m] = 2*static_cast<std::ptrdiff_t>(
              std::min(filtOut4c(m), cnt-1))*stride;
        }
      }
      float const * const pgroup = pin +
          2*static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<4; ++m)
      {
        acc1[m] = _mm256_setzero_ps();
        acc2[m] = _mm256_setzero_ps();
      }
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=4)
      {
        const __m256 tapReg = _mm256_loadu_ps(pfilt+2*tapIdx);
        const __m256 tapRe = _mm256_moveldup_ps(tapReg);
        const __m256 tapIm = _mm256_movehdup_ps(tapReg);
        for(int m=0; m<4; ++m)
        {
          const __m256 dataReg = _mm256_loadu_ps(pgroup+off[m]+2*tapIdx);
          acc1[m] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapRe), acc1[m]);
          acc2[m] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapIm), acc2[m]);
        }
      }
      if(tr)
      {
        const __m256 tapReg = _mm256_maskload_ps(pfilt+2*tapIdx, mt);
        const __m256 tapRe = _mm256_moveldup_ps(tapReg);
        const __m256 tapIm = _mm256_movehdup_ps(tapReg);
        for(int m=0; m<4; ++m)
        {
          const __m256 dataReg = _mm256_maskload_ps(pgroup+off[m]+2*tapIdx, mt);
          acc1[m] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapRe), acc1[m]);
          acc2[m] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapIm), acc2[m]);
        }
      }
      for(int m=0; m<4; ++m)
      {
        acc1[m] = _mm256_addsub_ps(acc1[m], _mm256_permute_ps(acc2[m], 0xb1));
      }
      const __m256 res = filtReduce4c256(acc1);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void filter(complex<float> const * const in, const int len,
      const int stride, complex<float> const * const filt, const int flen,
      complex<float> * const out)
  {
    int offset = 0; // current offset in input buffer for next dot-product
    float re, im;
    for(int i=0; i<len; ++i)
    {
      re = 0.0f;
      im = 0.0f;
      for(int j=0; j<flen; ++j)
      {
        re += in[offset+j].real()*filt[j].real()-in[offset+j].imag()*
            filt[j].imag();
        im += in[offset+j].real()*filt[j].imag()+in[offset+j].imag()*
            filt[j].real();
      }
      offset += stride;
      out[i].real(re);
      out[i].imag(im);
    }
    return;
  }
  
  // complex x real filter operation
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void filter(complex<float> const * const in, const int len,
      const int stride, float const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pin = reinterpret_cast<float const *>(in);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast to the
    // real and imaginary parts alike
    if(stride==1)
    {
      filtBcastR512(pin, 2*len, 2, filt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 8 outputs at a time, each
    // register of taps duplicated once for all 8 ([h0,h0,h1,h1,...])
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    const __mmask16 mt = mask16(2*tr);
    // indices to copy each tap to both parts of a complex element
    const __m512i dup = _mm512_setr_epi32(0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7);
    __m512 acc[8];
    // offset (in floats) of the input of accumulator m, which computes output
    // filtOut8c(m) of the group
    std::ptrdiff_t off[8];
    for(int m=0; m<8; ++m)
    {
      off[m] = 2*static_cast<std::ptrdiff_t>(filtOut8c(m))*stride;
    }
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<8)
      {
        for(int m=0; m<8; ++m)
        {
          off[m] = 2*static_cast<std::ptrdiff_t>(
              std::min(filtOut8c(m), cnt-1))*stride;
        }
      }
      float const * const pgroup = pin +
          2*static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m) acc[m] = _mm512_setzero_ps();
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=8)
      {
        const __m512 tapReg = _mm512_permutexvar_ps(dup,
            _mm512_castps256_ps512(_mm256_loadu_ps(&filt[tapIdx])));
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm512_fmadd_ps(_mm512_loadu_ps(pgroup+off[m]+2*tapIdx),
              tapReg, acc[m]);
        }
      }
      if(tr)
      {
        const __m512 tapReg = _mm512_permutexvar_ps(dup,
            _mm512_maskz_loadu_ps(mask16(tr), &filt[tapIdx]));
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm512_fmadd_ps(
              _mm512_maskz_loadu_ps(mt, pgroup+off[m]+2*tapIdx), tapReg,
              acc[m]);
        }
      }
      const __m512 res = filtReduce8c512(acc);
      if(cnt>=8) _mm512_storeu_ps(pout+2*i, res);
      else _mm512_mask_storeu_ps(pout+2*i, mask16(2*cnt), res);
    }
    return;
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void filter(complex<float> const * const in, const int len,
      const int stride, float const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pin = reinterpret_cast<float const *>(in);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast to the
    // real and imaginary parts alike
    if(stride==1)
    {
      filtBcastRAvx2(pin, 2*len, 2, filt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 8 outputs at a time (two
    // groups of 4 for filtReduce4c256), each register of taps duplicated once
    // for all 8 ([h0,h0,h1,h1,...])
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    const __m256i mt = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[2*tr]));
    const __m128i mh = _mm_load_si128(
        reinterpret_cast<__m128i const *>(masks[tr]));
    __m256 acc[8];
    // offset (in floats) of the input of accumulator m, which computes output
    // filtOut4c(m&3) of the first (m < 4) or second half of the group
    std::ptrdiff_t off[8];
    for(int m=0; m<8; ++m)
    {
      off[m] = 2*static_cast<std::ptrdiff_t>(filtOut4c(m&3)+(m&4))*stride;
    }
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<8)
      {
        for(int m=0; m<8; ++m)
        {
          off[m] = 2*static_cast<std::ptrdiff_t>(
              std::min(filtOut4c(m&3)+(m&4), cnt-1))*stride;
        }
      }
      float const * const pgroup = pin +
          2*static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m) acc[m] = _mm256_setzero_ps();
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=4)
      {
        const __m256 tapReg = filtDupAvx2(_mm_loadu_ps(&filt[tapIdx]));
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_fmadd_ps(_mm256_loadu_ps(pgroup+off[m]+2*tapIdx),
              tapReg, acc[m]);
        }
      }
      if(tr)
      {
        const __m256 tapReg = filtDupAvx2(_mm_maskload_ps(&filt[tapIdx], mh));
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_fmadd_ps(
              _mm256_maskload_ps(pgroup+off[m]+2*tapIdx, mt), tapReg, acc[m]);
        }
      }
      const __m256 res0 = filtReduce4c256(acc);
      const __m256 res1 = filtReduce4c256(acc+4);
      if(cnt>=8)
      {
        _mm256_storeu_ps(pout+2*i, res0);
        _mm256_storeu_ps(pout+2*i+8, res1);
      }
      else
      {
        _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
            reinterpret_cast<__m256i const *>(masks[2*std::min(cnt, 4)])),
            res0);
        _mm256_maskstore_ps(pout+2*i+8, _mm256_load_si256(
            reinterpret_cast<__m256i const *>(masks[2*std::max(cnt-4, 0)])),
            res1);
      }
    }
    return;
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void filter(complex<float> const * const in, const int len,
      const int stride, float const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pin = reinterpret_cast<float const *>(in);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast to the
    // real and imaginary parts alike
    if(stride==1)
    {
      filtBcastRAvx(pin, 2*len, 2, filt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 8 outputs at a time (two
    // groups of 4 for filtReduce4c256), each register of taps duplicated once
    // for all 8 ([h0,h0,h1,h1,...])
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    const __m256i mt = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[2*tr]));
    const __m128i mh = _mm_load_si128(
        reinterpret_cast<__m128i const *>(masks[tr]));
    __m256 acc[8];
    // offset (in floats) of the input of accumulator m, which computes output
    // filtOut4c(m&3) of the first (m < 4) or second half of the group
    std::ptrdiff_t off[8];
    for(int m=0; m<8; ++m)
    {
      off[m] = 2*static_cast<std::ptrdiff_t>(filtOut4c(m&3)+(m&4))*stride;
    }
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<8)
      {
        for(int m=0; m<8; ++m)
        {
          off[m] = 2*static_cast<std::ptrdiff_t>(
              std::min(filtOut4c(m&3)+(m&4), cnt-1))*stride;
        }
      }
      float const * const pgroup = pin +
          2*static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m) acc[m] = _mm256_setzero_ps();
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=4)
      {
        const __m256 tapReg = filtDupAvx(_mm_loadu_ps(&filt[tapIdx]));
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_add_ps(
              _mm256_mul_ps(_mm256_loadu_ps(pgroup+off[m]+2*tapIdx), tapReg),
              acc[m]);
        }
      }
      if(tr)
      {
        const __m256 tapReg = filtDupAvx(_mm_maskload_ps(&filt[tapIdx], mh));
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_add_ps(
              _mm256_mul_ps(_mm256_maskload_ps(pgroup+off[m]+2*tapIdx, mt),
              tapReg), acc[m]);
        }
      }
      const __m256 res0 = filtReduce4c256(acc);
      const __m256 res1 = filtReduce4c256(acc+4);
      if(cnt>=8)
      {
        _mm256_storeu_ps(pout+2*i, res0);
        _mm256_storeu_ps(pout+2*i+8, res1);
      }
      else
      {
        _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
            reinterpret_cast<__m256i const *>(masks[2*std::min(cnt, 4)])),
            res0);
        _mm256_maskstore_ps(pout+2*i+8, _mm256_load_si256(
            reinterpret_cast<__m256i const *>(masks[2*std::max(cnt-4, 0)])),
            res1);
      }
    }
    return;
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void filter(complex<float> const * const in, const int len,
      const int stride, float const * const filt, const int flen,
      complex<float> * const out)
  {
    int offset = 0; // current offset in input buffer for next dot-product
    float re, im;
    for(int i=0; i<len; ++i)
    {
      re = 0.0f;
      im = 0.0f;
      for(int j=0; j<flen; ++j)
      {
        re += in[offset+j].real()*filt[j];
        im += in[offset+j].imag()*filt[j];
      }
      offset += stride;
      out[i].real(re);
      out[i].imag(im);
    }
    return;
  }
  
  // real x complex filter operation
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void filter(float const * const in, const int len, const int stride,
      complex<float> const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pfilt = reinterpret_cast<float const *>(filt);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastRC512(in, len, pfilt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 8 outputs at a time, each
    // input value duplicated to both parts of a complex element
    // ([x0,x0,x1,x1,...]) and multiplied by a register of taps loaded once for
    // all 8
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    const __mmask16 mt = mask16(tr);
    const __mmask16 mg = mask16(2*tr);
    // indices to copy each input value to both parts of a complex element
    const __m512i dup = _mm512_setr_epi32(0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7);
    __m512 acc[8];
    // offset of the input of accumulator m, which computes output filtOut8c(m)
    // of the group
    std::ptrdiff_t off[8];
    for(int m=0; m<8; ++m)
    {
      off[m] = static_cast<std::ptrdiff_t>(filtOut8c(m))*stride;
    }
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<8)
      {
        for(int m=0; m<8; ++m)
        {
          off[m] = static_cast<std::ptrdiff_t>(
              std::min(filtOut8c(m), cnt-1))*stride;
        }
      }
      float const * const pgroup = in + static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m) acc[m] = _mm512_setzero_ps();
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=8)
      {
        const __m512 tapReg = _mm512_loadu_ps(pfilt+2*tapIdx);
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm512_fmadd_ps(
              _mm512_permutexvar_ps(dup,
              _mm512_castps256_ps512(_mm256_loadu_ps(pgroup+off[m]+tapIdx))),
              tapReg, acc[m]);
        }
      }
      if(tr)
      {
        const __m512 tapReg = _mm512_maskz_loadu_ps(mg, pfilt+2*tapIdx);
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm512_fmadd_ps(_mm512_permutexvar_ps(dup,
              _mm512_maskz_loadu_ps(mt, pgroup+off[m]+tapIdx)), tapReg, acc[m]);
        }
      }
      const __m512 res = filtReduce8c512(acc);
      if(cnt>=8) _mm512_storeu_ps(pout+2*i, res);
      else _mm512_mask_storeu_ps(pout+2*i, mask16(2*cnt), res);
    }
    return;
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void filter(float const * const in, const int len, const int stride,
      complex<float> const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pfilt = reinterpret_cast<float const *>(filt);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastRCAvx2(in, len, pfilt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 8 outputs at a time (two
    // groups of 4 for filtReduce4c256), each input value duplicated to both
    // parts of a complex element ([x0,x0,x1,x1,...]) and multiplied by a
    // register of taps loaded once for all 8
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    const __m128i mt = _mm_load_si128(
        reinterpret_cast<__m128i const *>(masks[tr]));
    const __m256i mg = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[2*tr]));
    __m256 acc[8];
    // offset of the input of accumulator m, which computes output
    // filtOut4c(m&3) of the first (m < 4) or second half of the group
    std::ptrdiff_t off[8];
    for(int m=0; m<8; ++m)
    {
      off[m] = static_cast<std::ptrdiff_t>(filtOut4c(m&3)+(m&4))*stride;
    }
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // last group: the accumulators past the end repeat the last output
      if(cnt<8)
      {
        for(int m=0; m<8; ++m)
        {
          off[m] = static_cast<std::ptrdiff_t>(
              std::min(filtOut4c(m&3)+(m&4), cnt-1))*stride;
        }
      }
      float const * const pgroup = in + static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m) acc[m] = _mm256_setzero_ps();
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=4)
      {
        const __m256 tapReg = _mm256_loadu_ps(pfilt+2*tapIdx);
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_fmadd_ps(
              filtDupAvx2(_mm_loadu_ps(pgroup+off[m]+tapIdx)), tapReg, acc[m]);
        }
      }
      if(tr)
      {
        const __m256 tapReg = _mm256_maskload_ps(pfilt+2*tapIdx, mg);
        for(int m=0; m<8; ++m)
        {
          acc[m] = _mm256_fmadd_ps(
              filtDupAvx2(_mm_maskload_ps(pgroup+off[m]+tapIdx, mt)), tapReg,
              acc[m]);
        }
      }
      const __m256 res0 = filtReduce4c256(acc);
      const __m256 res1 = filtReduce4c256(acc+4);
      if(cnt>=8)
      {
        _mm256_storeu_ps(pout+2*i, res0);
        _mm256_storeu_ps(pout+2*i+8, res1);
      }
      else
      {
        _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
            reinterpret_cast<__m256i const *>(masks[2*std::min(cnt, 4)])),
            res0);
        _mm256_maskstore_ps(pout+2*i+8, _mm256_load_si256(
            reinterpret_cast<__m256i const *>(masks[2*std::max(cnt-4, 0)])),
            res1);
      }
    }
    return;
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void filter(float const * const in, const int len, const int stride,
      complex<float> const * const filt, const int flen,
      complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    float const * const pfilt = reinterpret_cast<float const *>(filt);
    float * const pout = reinterpret_cast<float *>(out);
    // stride 1: the outputs along the lanes and each tap broadcast
    if(stride==1)
    {
      filtBcastRCAvx(in, len, pfilt, fl, pout);
      return;
    }
    // other strides: the taps along the lanes, 4 outputs at a time with an
    // accumulator for the real part of each and one for the imaginary part
    // (filtReduce8x256 sums them into [re0, im0, re1, im1, ...]); each
    // register of taps is split into real and imaginary parts once for all 4
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    const __m256i mt = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[tr]));
    const __m256i mg0 = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[std::min(2*tr, 8)]));
    const __m256i mg1 = _mm256_load_si256(
        reinterpret_cast<__m256i const *>(masks[std::max(2*tr-8, 0)]));
    __m256 acc[8];
    // offset of the input of output o of the group, whose real part goes to
    // accumulator filtAcc8(2*o) and imaginary part to filtAcc8(2*o+1)
    std::ptrdiff_t off[4];
    for(int o=0; o<4; ++o) off[o] = static_cast<std::ptrdiff_t>(o)*stride;
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // last group: the outputs past the end repeat the last one
      if(cnt<4)
      {
        for(int o=0; o<4; ++o)
        {
          off[o] = static_cast<std::ptrdiff_t>(std::min(o, cnt-1))*stride;
        }
      }
      float const * const pgroup = in + static_cast<std::ptrdiff_t>(i)*stride;
      for(int m=0; m<8; ++m) acc[m] = _mm256_setzero_ps();
      int tapIdx = 0;
      for(int k=0; k<nf; ++k, tapIdx+=8)
      {
        // [c0 d0 c1 d1 | c4 d4 c5 d5] and [c2 d2 c3 d3 | c6 d6 c7 d7], whose
        // even and odd lanes are the real and imaginary parts in order
        const __m256 taps0 = _mm256_loadu_ps(pfilt+2*tapIdx);
        const __m256 taps1 = _mm256_loadu_ps(pfilt+2*tapIdx+8);
        const __m256 lo = _mm256_permute2f128_ps(taps0, taps1, 0x20);
        const __m256 hi = _mm256_permute2f128_ps(taps0, taps1, 0x31);
        const __m256 tapRe = _mm256_shuffle_ps(lo, hi, 0x88);
        const __m256 tapIm = _mm256_shuffle_ps(lo, hi, 0xdd);
        for(int o=0; o<4; ++o)
        {
          const __m256 dataReg = _mm256_loadu_ps(pgroup+off[o]+tapIdx);
          acc[filtAcc8(2*o)] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapRe),
              acc[filtAcc8(2*o)]);
          acc[filtAcc8(2*o+1)] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapIm),
              acc[filtAcc8(2*o+1)]);
        }
      }
      if(tr)
      {
        const __m256 taps0 = _mm256_maskload_ps(pfilt+2*tapIdx, mg0);
        const __m256 taps1 = _mm256_maskload_ps(pfilt+2*tapIdx+8, mg1);
        const __m256 lo = _mm256_permute2f128_ps(taps0, taps1, 0x20);
        const __m256 hi = _mm256_permute2f128_ps(taps0, taps1, 0x31);
        const __m256 tapRe = _mm256_shuffle_ps(lo, hi, 0x88);
        const __m256 tapIm = _mm256_shuffle_ps(lo, hi, 0xdd);
        for(int o=0; o<4; ++o)
        {
          const __m256 dataReg = _mm256_maskload_ps(pgroup+off[o]+tapIdx, mt);
          acc[filtAcc8(2*o)] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapRe),
              acc[filtAcc8(2*o)]);
          acc[filtAcc8(2*o+1)] = _mm256_add_ps(_mm256_mul_ps(dataReg, tapIm),
              acc[filtAcc8(2*o+1)]);
        }
      }
      const __m256 res = filtReduce8x256(acc);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void filter(float const * const in, const int len, const int stride,
      complex<float> const * const filt, const int flen,
      complex<float> * const out)
  {
    int offset = 0; // current offset in input buffer for next dot-product
    float re, im;
    for(int i=0; i<len; ++i)
    {
      re = 0.0f;
      im = 0.0f;
      for(int j=0; j<flen; ++j)
      {
        re += in[offset+j]*filt[j].real();
        im += in[offset+j]*filt[j].imag();
      }
      offset += stride;
      out[i].real(re);
      out[i].imag(im);
    }
    return;
  }


  // real x real filter operation with varying filters
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, float const * const filts, int const * const findices,
      const int flen, float * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>4; // full registers of taps
    const int tr = fl&15; // taps left over
    // 8 outputs at a time, each a dot-product with the taps along the lanes
    // (computed 4 at a time, so that their FMA chains overlap), whose lanes
    // are summed together by filtReduce8x512
    __m512 acc[8];
    float const * pdata[8];
    float const * ptaps[8];
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=8)
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+o;
          pdata[o] = in+indices[k];
          ptaps[o] = filts+findices[k];
        }
      }
      else
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[o] = in+indices[k];
          ptaps[o] = filts+findices[k];
        }
      }
      filtDotRR512<4>(pdata, ptaps, nf, tr, acc);
      filtDotRR512<4>(pdata+4, ptaps+4, nf, tr, acc+4);
      const __m256 res = filtReduce8x512(acc);
      if(cnt>=8) _mm256_storeu_ps(&out[i], res);
      else _mm512_mask_storeu_ps(&out[i], mask16(cnt),
          _mm512_castps256_ps512(res));
    }
    return;
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, float const * const filts, int const * const findices,
      const int flen, float * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    // 8 outputs at a time, each a dot-product with the taps along the lanes
    // (computed 4 at a time, so that their FMA chains overlap), whose lanes
    // are summed together by filtReduce8x256
    __m256 acc[8];
    float const * pdata[8];
    float const * ptaps[8];
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=8)
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+o;
          pdata[filtAcc8(o)] = in+indices[k];
          ptaps[filtAcc8(o)] = filts+findices[k];
        }
      }
      else
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc8(o)] = in+indices[k];
          ptaps[filtAcc8(o)] = filts+findices[k];
        }
      }
      filtDotRRAvx2<4>(pdata, ptaps, nf, tr, acc);
      filtDotRRAvx2<4>(pdata+4, ptaps+4, nf, tr, acc+4);
      const __m256 res = filtReduce8x256(acc);
      if(cnt>=8) _mm256_storeu_ps(&out[i], res);
      else _mm256_maskstore_ps(&out[i], _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[cnt])), res);
    }
    return;
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, float const * const filts, int const * const findices,
      const int flen, float * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    // 8 outputs at a time, each a dot-product with the taps along the lanes
    // (computed 4 at a time, so that their FMA chains overlap), whose lanes
    // are summed together by filtReduce8x256
    __m256 acc[8];
    float const * pdata[8];
    float const * ptaps[8];
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=8)
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+o;
          pdata[filtAcc8(o)] = in+indices[k];
          ptaps[filtAcc8(o)] = filts+findices[k];
        }
      }
      else
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc8(o)] = in+indices[k];
          ptaps[filtAcc8(o)] = filts+findices[k];
        }
      }
      filtDotRRAvx<4>(pdata, ptaps, nf, tr, acc);
      filtDotRRAvx<4>(pdata+4, ptaps+4, nf, tr, acc+4);
      const __m256 res = filtReduce8x256(acc);
      if(cnt>=8) _mm256_storeu_ps(&out[i], res);
      else _mm256_maskstore_ps(&out[i], _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[cnt])), res);
    }
    return;
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, float const * const filts, int const * const findices,
      const int flen, float * const out)
  {
    float val;
    for(int i=0; i<len; ++i)
    {
      val = 0.0f;
      for(int j=0; j<flen; ++j)
      {
        val += in[indices[i]+j]*filts[findices[i]+j];
      }
      out[i] = val;
    }
    return;
  }
  
  // complex x complex filter operation with varying filters
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len,
      complex<float> const * const filts, int const * const findices,
      const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    float const * const pin = reinterpret_cast<float const *>(in);
    float const * const pfilts = reinterpret_cast<float const *>(filts);
    float * const pout = reinterpret_cast<float *>(out);
    // 8 outputs at a time, each a dot-product with the taps along the lanes
    // (computed 4 at a time, so that their FMA chains overlap), whose even
    // and odd lanes are summed together by filtReduce8c512
    __m512 acc[8];
    float const * pdata[8];
    float const * ptaps[8];
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=8)
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+o;
          pdata[filtAcc8c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc8c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      else
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc8c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc8c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      filtDotCC512<4>(pdata, ptaps, nf, tr, acc);
      filtDotCC512<4>(pdata+4, ptaps+4, nf, tr, acc+4);
      const __m512 res = filtReduce8c512(acc);
      if(cnt>=8) _mm512_storeu_ps(pout+2*i, res);
      else _mm512_mask_storeu_ps(pout+2*i, mask16(2*cnt), res);
    }
    return;
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len,
      complex<float> const * const filts, int const * const findices,
      const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    float const * const pin = reinterpret_cast<float const *>(in);
    float const * const pfilts = reinterpret_cast<float const *>(filts);
    float * const pout = reinterpret_cast<float *>(out);
    // 4 outputs at a time, each a dot-product with the taps along the lanes
    // (computed together, so that their FMA chains overlap), whose even and
    // odd lanes are summed together by filtReduce4c256
    __m256 acc[4];
    float const * pdata[4];
    float const * ptaps[4];
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=4)
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+o;
          pdata[filtAcc4c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc4c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      else
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc4c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc4c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      filtDotCCAvx2<4>(pdata, ptaps, nf, tr, acc);
      const __m256 res = filtReduce4c256(acc);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len,
      complex<float> const * const filts, int const * const findices,
      const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    float const * const pin = reinterpret_cast<float const *>(in);
    float const * const pfilts = reinterpret_cast<float const *>(filts);
    float * const pout = reinterpret_cast<float *>(out);
    // 4 outputs at a time, each a dot-product with the taps along the lanes
    // (computed together, so that their FMA chains overlap), whose even and
    // odd lanes are summed together by filtReduce4c256
    __m256 acc[4];
    float const * pdata[4];
    float const * ptaps[4];
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=4)
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+o;
          pdata[filtAcc4c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc4c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      else
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc4c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc4c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      filtDotCCAvx<4>(pdata, ptaps, nf, tr, acc);
      const __m256 res = filtReduce4c256(acc);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len,
      complex<float> const * const filts, int const * const findices,
      const int flen, complex<float> * const out)
  {
    float re, im;
    for(int i=0; i<len; ++i)
    {
      re = 0.0f;
      im = 0.0f;
      for(int j=0; j<flen; ++j)
      {
        re += in[indices[i]+j].real()*filts[findices[i]+j].real()-
            in[indices[i]+j].imag()*filts[findices[i]+j].imag();
        im += in[indices[i]+j].real()*filts[findices[i]+j].imag()+
            in[indices[i]+j].imag()*filts[findices[i]+j].real();
      }
      out[i].real(re);
      out[i].imag(im);
    }
    return;
  }
  
  // complex x real filter operation with varying filters
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len, float const * const filts,
      int const * const findices, const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    float const * const pin = reinterpret_cast<float const *>(in);
    float * const pout = reinterpret_cast<float *>(out);
    // 8 outputs at a time, each a dot-product with the taps along the lanes
    // (computed 4 at a time, so that their FMA chains overlap), whose even
    // and odd lanes are summed together by filtReduce8c512
    __m512 acc[8];
    float const * pdata[8];
    float const * ptaps[8];
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=8)
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+o;
          pdata[filtAcc8c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc8c(o)] = filts+findices[k];
        }
      }
      else
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc8c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc8c(o)] = filts+findices[k];
        }
      }
      filtDotCR512<4>(pdata, ptaps, nf, tr, acc);
      filtDotCR512<4>(pdata+4, ptaps+4, nf, tr, acc+4);
      const __m512 res = filtReduce8c512(acc);
      if(cnt>=8) _mm512_storeu_ps(pout+2*i, res);
      else _mm512_mask_storeu_ps(pout+2*i, mask16(2*cnt), res);
    }
    return;
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len, float const * const filts,
      int const * const findices, const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    float const * const pin = reinterpret_cast<float const *>(in);
    float * const pout = reinterpret_cast<float *>(out);
    // 4 outputs at a time, each a dot-product with the taps along the lanes
    // (computed together, so that their FMA chains overlap), whose even and
    // odd lanes are summed together by filtReduce4c256
    __m256 acc[4];
    float const * pdata[4];
    float const * ptaps[4];
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=4)
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+o;
          pdata[filtAcc4c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc4c(o)] = filts+findices[k];
        }
      }
      else
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc4c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc4c(o)] = filts+findices[k];
        }
      }
      filtDotCRAvx2<4>(pdata, ptaps, nf, tr, acc);
      const __m256 res = filtReduce4c256(acc);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len, float const * const filts,
      int const * const findices, const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    float const * const pin = reinterpret_cast<float const *>(in);
    float * const pout = reinterpret_cast<float *>(out);
    // 4 outputs at a time, each a dot-product with the taps along the lanes
    // (computed together, so that their FMA chains overlap), whose even and
    // odd lanes are summed together by filtReduce4c256
    __m256 acc[4];
    float const * pdata[4];
    float const * ptaps[4];
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=4)
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+o;
          pdata[filtAcc4c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc4c(o)] = filts+findices[k];
        }
      }
      else
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc4c(o)] = pin+2*static_cast<std::ptrdiff_t>(indices[k]);
          ptaps[filtAcc4c(o)] = filts+findices[k];
        }
      }
      filtDotCRAvx<4>(pdata, ptaps, nf, tr, acc);
      const __m256 res = filtReduce4c256(acc);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void dynamicFilter(complex<float> const * const in,
      int const * const indices, const int len, float const * const filts,
      int const * const findices, const int flen, complex<float> * const out)
  {
    float re, im;
    for(int i=0; i<len; ++i)
    {
      re = 0.0f;
      im = 0.0f;
      for(int j=0; j<flen; ++j)
      {
        re += in[indices[i]+j].real()*filts[findices[i]+j];
        im += in[indices[i]+j].imag()*filts[findices[i]+j];
      }
      out[i].real(re);
      out[i].imag(im);
    }
    return;
  }
  
  // real x complex filter operation with varying filters
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, complex<float> const * const filts,
      int const * const findices, const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>3; // full registers of taps
    const int tr = fl&7;  // taps left over
    float const * const pfilts = reinterpret_cast<float const *>(filts);
    float * const pout = reinterpret_cast<float *>(out);
    // 8 outputs at a time, each a dot-product with the taps along the lanes
    // (computed 4 at a time, so that their FMA chains overlap), whose even
    // and odd lanes are summed together by filtReduce8c512
    __m512 acc[8];
    float const * pdata[8];
    float const * ptaps[8];
    for(int i=0; i<len; i+=8)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=8)
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+o;
          pdata[filtAcc8c(o)] = in+indices[k];
          ptaps[filtAcc8c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      else
      {
        for(int o=0; o<8; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc8c(o)] = in+indices[k];
          ptaps[filtAcc8c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      // complex taps times real data
      filtDotCR512<4>(ptaps, pdata, nf, tr, acc);
      filtDotCR512<4>(ptaps+4, pdata+4, nf, tr, acc+4);
      const __m512 res = filtReduce8c512(acc);
      if(cnt>=8) _mm512_storeu_ps(pout+2*i, res);
      else _mm512_mask_storeu_ps(pout+2*i, mask16(2*cnt), res);
    }
    return;
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, complex<float> const * const filts,
      int const * const findices, const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    float const * const pfilts = reinterpret_cast<float const *>(filts);
    float * const pout = reinterpret_cast<float *>(out);
    // 4 outputs at a time, each a dot-product with the taps along the lanes
    // (computed together, so that their FMA chains overlap), whose even and
    // odd lanes are summed together by filtReduce4c256
    __m256 acc[4];
    float const * pdata[4];
    float const * ptaps[4];
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=4)
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+o;
          pdata[filtAcc4c(o)] = in+indices[k];
          ptaps[filtAcc4c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      else
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc4c(o)] = in+indices[k];
          ptaps[filtAcc4c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      // complex taps times real data
      filtDotCRAvx2<4>(ptaps, pdata, nf, tr, acc);
      const __m256 res = filtReduce4c256(acc);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, complex<float> const * const filts,
      int const * const findices, const int flen, complex<float> * const out)
  {
    if(len<=0) return;
    const int fl = std::max(flen, 0);
    const int nf = fl>>2; // full registers of taps
    const int tr = fl&3;  // taps left over
    float const * const pfilts = reinterpret_cast<float const *>(filts);
    float * const pout = reinterpret_cast<float *>(out);
    // 4 outputs at a time, each a dot-product with the taps along the lanes
    // (computed together, so that their FMA chains overlap), whose even and
    // odd lanes are summed together by filtReduce4c256
    __m256 acc[4];
    float const * pdata[4];
    float const * ptaps[4];
    for(int i=0; i<len; i+=4)
    {
      const int cnt = len-i;
      // input and taps of each output o, for its accumulator; full groups
      // read the indices in order, the last one repeats the last output for
      // the accumulators past the end
      if(cnt>=4)
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+o;
          pdata[filtAcc4c(o)] = in+indices[k];
          ptaps[filtAcc4c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      else
      {
        for(int o=0; o<4; ++o)
        {
          const int k = i+std::min(o, cnt-1);
          pdata[filtAcc4c(o)] = in+indices[k];
          ptaps[filtAcc4c(o)] =
              pfilts+2*static_cast<std::ptrdiff_t>(findices[k]);
        }
      }
      // complex taps times real data
      filtDotCRAvx<4>(ptaps, pdata, nf, tr, acc);
      const __m256 res = filtReduce4c256(acc);
      if(cnt>=4) _mm256_storeu_ps(pout+2*i, res);
      else _mm256_maskstore_ps(pout+2*i, _mm256_load_si256(
          reinterpret_cast<__m256i const *>(masks[2*cnt])), res);
    }
    return;
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void dynamicFilter(float const * const in, int const * const indices,
      const int len, complex<float> const * const filts,
      int const * const findices, const int flen, complex<float> * const out)
  {
    float re, im;
    for(int i=0; i<len; ++i)
    {
      re = 0.0f;
      im = 0.0f;
      for(int j=0; j<flen; ++j)
      {
        re += in[indices[i]+j]*filts[findices[i]+j].real();
        im += in[indices[i]+j]*filts[findices[i]+j].imag();
      }
      out[i].real(re);
      out[i].imag(im);
    }
    return;
  }

  //================================================//
  // Polyphase Filter Bank Function Implementations //
  //================================================//
  // filter index lookup from a buffer of phases
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline void polyphaseLookup(double const * const phases, const int len,
      const double bankStart, const int nfilters, const int scale,
      int * const fidx, int * const didx)
  {
    // 16 phases per pass in 2 registers of 8 doubles, whose indices
    // polyIdx512 converts to 8 ints each.  A pass loads its phases before it
    // stores the indices, which only reach the front of the phases it has
    // loaded, so either output may be on top of the input
    const __m512d start = _mm512_set1_pd(bankStart);
    const __m512d nfiltReg = _mm512_set1_pd(nfilters);
    const __m512d scaleReg = _mm512_set1_pd(scale);
    __m256i filt1, filt2, data1, data2;
    int i = 0;
    for(; i<len-15; i+=16) // process 16 phases
    {
      polyIdx512(_mm512_sub_pd(_mm512_loadu_pd(&phases[i]), start), nfiltReg,
          scaleReg, filt1, data1);
      polyIdx512(_mm512_sub_pd(_mm512_loadu_pd(&phases[i+8]), start), nfiltReg,
          scaleReg, filt2, data2);
      _mm256_storeu_si256(reinterpret_cast<__m256i *>(&fidx[i]), filt1);
      _mm256_storeu_si256(reinterpret_cast<__m256i *>(&fidx[i+8]), filt2);
      _mm256_storeu_si256(reinterpret_cast<__m256i *>(&didx[i]), data1);
      _mm256_storeu_si256(reinterpret_cast<__m256i *>(&didx[i+8]), data2);
    }
    // the last 1-15 phases, with masks (a zero mask reads and writes
    // nothing); the 8 indices of each register are stored from the low half
    // of a 512-bit register, since masked 256-bit stores need AVX512VL
    if(i<len)
    {
      const __mmask16 m1 = mask16(std::min(len-i, 8));
      const __mmask16 m2 = mask16(std::max(len-i-8, 0));
      polyIdx512(_mm512_sub_pd(_mm512_maskz_loadu_pd(
          static_cast<__mmask8>(m1), &phases[i]), start), nfiltReg, scaleReg,
          filt1, data1);
      polyIdx512(_mm512_sub_pd(_mm512_maskz_loadu_pd(
          static_cast<__mmask8>(m2), &phases[i+8]), start), nfiltReg, scaleReg,
          filt2, data2);
      _mm512_mask_storeu_epi32(&fidx[i], m1, _mm512_castsi256_si512(filt1));
      _mm512_mask_storeu_epi32(&fidx[i+8], m2,
          _mm512_castsi256_si512(filt2));
      _mm512_mask_storeu_epi32(&didx[i], m1, _mm512_castsi256_si512(data1));
      _mm512_mask_storeu_epi32(&didx[i+8], m2,
          _mm512_castsi256_si512(data2));
    }
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline void polyphaseLookup(double const * const phases, const int len,
      const double bankStart, const int nfilters, const int scale,
      int * const fidx, int * const didx)
  {
    // as the AVX512 version, with 8 phases per pass in 2 registers of 4
    // doubles, whose indices polyIdxAvx2 converts to 4 ints each
    const __m256d start = _mm256_set1_pd(bankStart);
    const __m256d nfiltReg = _mm256_set1_pd(nfilters);
    const __m256d scaleReg = _mm256_set1_pd(scale);
    __m128i filt1, filt2, data1, data2;
    int i = 0;
    for(; i<len-7; i+=8) // process 8 phases
    {
      polyIdxAvx2(_mm256_sub_pd(_mm256_loadu_pd(&phases[i]), start), nfiltReg,
          scaleReg, filt1, data1);
      polyIdxAvx2(_mm256_sub_pd(_mm256_loadu_pd(&phases[i+4]), start), nfiltReg,
          scaleReg, filt2, data2);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&fidx[i]), filt1);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&fidx[i+4]), filt2);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&didx[i]), data1);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&didx[i+4]), data2);
    }
    // the last 1-7 phases: masks[2*k] selects k doubles (64-bit lanes) and
    // the low half of masks[k] k ints, and a zero mask reads and writes
    // nothing
    if(i<len)
    {
      const int n = len-i;
      const __m256i ld1 = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[std::min(n, 4)<<1]));
      const __m256i ld2 = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[std::max(n-4, 0)<<1]));
      const __m128i st1 = _mm_load_si128(reinterpret_cast<__m128i const *>(
          masks[std::min(n, 4)]));
      const __m128i st2 = _mm_load_si128(reinterpret_cast<__m128i const *>(
          masks[std::max(n-4, 0)]));
      polyIdxAvx2(_mm256_sub_pd(_mm256_maskload_pd(&phases[i], ld1), start),
          nfiltReg, scaleReg, filt1, data1);
      polyIdxAvx2(_mm256_sub_pd(_mm256_maskload_pd(&phases[i+4], ld2), start),
          nfiltReg, scaleReg, filt2, data2);
      _mm_maskstore_ps(reinterpret_cast<float *>(&fidx[i]), st1,
          _mm_castsi128_ps(filt1));
      _mm_maskstore_ps(reinterpret_cast<float *>(&fidx[i+4]), st2,
          _mm_castsi128_ps(filt2));
      _mm_maskstore_ps(reinterpret_cast<float *>(&didx[i]), st1,
          _mm_castsi128_ps(data1));
      _mm_maskstore_ps(reinterpret_cast<float *>(&didx[i+4]), st2,
          _mm_castsi128_ps(data2));
    }
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline void polyphaseLookup(double const * const phases, const int len,
      const double bankStart, const int nfilters, const int scale,
      int * const fidx, int * const didx)
  {
    // as the AVX2 version, with polyIdxAvx (no FMA)
    const __m256d start = _mm256_set1_pd(bankStart);
    const __m256d nfiltReg = _mm256_set1_pd(nfilters);
    const __m256d scaleReg = _mm256_set1_pd(scale);
    __m128i filt1, filt2, data1, data2;
    int i = 0;
    for(; i<len-7; i+=8) // process 8 phases
    {
      polyIdxAvx(_mm256_sub_pd(_mm256_loadu_pd(&phases[i]), start), nfiltReg,
          scaleReg, filt1, data1);
      polyIdxAvx(_mm256_sub_pd(_mm256_loadu_pd(&phases[i+4]), start), nfiltReg,
          scaleReg, filt2, data2);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&fidx[i]), filt1);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&fidx[i+4]), filt2);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&didx[i]), data1);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&didx[i+4]), data2);
    }
    // the last 1-7 phases (see the AVX2 version)
    if(i<len)
    {
      const int n = len-i;
      const __m256i ld1 = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[std::min(n, 4)<<1]));
      const __m256i ld2 = _mm256_load_si256(reinterpret_cast<__m256i const *>(
          masks[std::max(n-4, 0)<<1]));
      const __m128i st1 = _mm_load_si128(reinterpret_cast<__m128i const *>(
          masks[std::min(n, 4)]));
      const __m128i st2 = _mm_load_si128(reinterpret_cast<__m128i const *>(
          masks[std::max(n-4, 0)]));
      polyIdxAvx(_mm256_sub_pd(_mm256_maskload_pd(&phases[i], ld1), start),
          nfiltReg, scaleReg, filt1, data1);
      polyIdxAvx(_mm256_sub_pd(_mm256_maskload_pd(&phases[i+4], ld2), start),
          nfiltReg, scaleReg, filt2, data2);
      _mm_maskstore_ps(reinterpret_cast<float *>(&fidx[i]), st1,
          _mm_castsi128_ps(filt1));
      _mm_maskstore_ps(reinterpret_cast<float *>(&fidx[i+4]), st2,
          _mm_castsi128_ps(filt2));
      _mm_maskstore_ps(reinterpret_cast<float *>(&didx[i]), st1,
          _mm_castsi128_ps(data1));
      _mm_maskstore_ps(reinterpret_cast<float *>(&didx[i+4]), st2,
          _mm_castsi128_ps(data2));
    }
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline void polyphaseLookup(double const * const phases, const int len,
      const double bankStart, const int nfilters, const int scale,
      int * const fidx, int * const didx)
  {
    double whole, frac;
    int filt, adj;
    for(int i=0; i<len; ++i)
    {
      // adjust phase for first filter in bank and convert to range [0:1]
      frac = phases[i]-bankStart;
      whole = floor(frac);  // whole sample offset
      frac -= whole; // fractional offset in filter bank in range [0:1]
      // lookup nearest filter
      filt = int(round(frac*nfilters));
      // if index equal to nfilters, wrap back around to 0 and advance the
      // whole sample offset by 1 sample (compute adjustment)
      adj = std::max(filt-nfilters+1, 0);  // 1 if filt==nfilters, 0 otherwise
      fidx[i] = (filt-adj*nfilters)*scale; // convert to starting index in bank
      didx[i] = int(whole)+adj;
    }
  }

  // filter index lookup from a set of uniformly distributed phases
  #if !defined(DISABLE_AVX512) // AVX512 
  __attribute__((__target__("avx512f")))
  inline double polyphaseLookup(const double phStart, const double phIncr,
      const int len, const double bankStart, const int nfilters,
      const int scale, int * const fidx, int * const didx)
  {
    if(len<=0) return phStart; // no phases: the next one is phStart
    // as the version with a buffer of phases, with the phases computed from
    // their indices, relative to the first filter: phStart-bankStart plus
    // i*phIncr with one FMA, i as a double counted up by 16 for each pass
    // rather than converted from i (as in fmmod)
    const __m512d start = _mm512_set1_pd(phStart-bankStart);
    const __m512d incr = _mm512_set1_pd(phIncr);
    const __m512d nfiltReg = _mm512_set1_pd(nfilters);
    const __m512d scaleReg = _mm512_set1_pd(scale);
    const __m512d step = _mm512_set1_pd(16.0);
    __m512d idx1 = _mm512_setr_pd(0, 1, 2, 3, 4, 5, 6, 7);
    __m512d idx2 = _mm512_setr_pd(8, 9, 10, 11, 12, 13, 14, 15);
    __m256i filt1, filt2, data1, data2;
    int i = 0;
    for(; i<len-15; i+=16) // process 16 phases
    {
      polyIdx512(_mm512_fmadd_pd(idx1, incr, start), nfiltReg, scaleReg,
          filt1, data1);
      polyIdx512(_mm512_fmadd_pd(idx2, incr, start), nfiltReg, scaleReg,
          filt2, data2);
      idx1 = _mm512_add_pd(idx1, step);
      idx2 = _mm512_add_pd(idx2, step);
      _mm256_storeu_si256(reinterpret_cast<__m256i *>(&fidx[i]), filt1);
      _mm256_storeu_si256(reinterpret_cast<__m256i *>(&fidx[i+8]), filt2);
      _mm256_storeu_si256(reinterpret_cast<__m256i *>(&didx[i]), data1);
      _mm256_storeu_si256(reinterpret_cast<__m256i *>(&didx[i+8]), data2);
    }
    // the last 1-15 phases, with masked stores (see the version with a
    // buffer of phases)
    if(i<len)
    {
      const __mmask16 m1 = mask16(std::min(len-i, 8));
      const __mmask16 m2 = mask16(std::max(len-i-8, 0));
      polyIdx512(_mm512_fmadd_pd(idx1, incr, start), nfiltReg, scaleReg,
          filt1, data1);
      polyIdx512(_mm512_fmadd_pd(idx2, incr, start), nfiltReg, scaleReg,
          filt2, data2);
      _mm512_mask_storeu_epi32(&fidx[i], m1, _mm512_castsi256_si512(filt1));
      _mm512_mask_storeu_epi32(&fidx[i+8], m2,
          _mm512_castsi256_si512(filt2));
      _mm512_mask_storeu_epi32(&didx[i], m1, _mm512_castsi256_si512(data1));
      _mm512_mask_storeu_epi32(&didx[i+8], m2,
          _mm512_castsi256_si512(data2));
    }
    return phStart+len*phIncr; // phase of the next sample, for the next call
  }
  #endif // end AVX512
  #if !defined(DISABLE_AVX2) // AVX2 
  __attribute__((__target__("avx2,fma")))
  inline double polyphaseLookup(const double phStart, const double phIncr,
      const int len, const double bankStart, const int nfilters,
      const int scale, int * const fidx, int * const didx)
  {
    if(len<=0) return phStart; // no phases: the next one is phStart
    // as the AVX512 version, with 8 phases per pass in 2 registers of 4
    // doubles
    const __m256d start = _mm256_set1_pd(phStart-bankStart);
    const __m256d incr = _mm256_set1_pd(phIncr);
    const __m256d nfiltReg = _mm256_set1_pd(nfilters);
    const __m256d scaleReg = _mm256_set1_pd(scale);
    const __m256d step = _mm256_set1_pd(8.0);
    __m256d idx1 = _mm256_setr_pd(0, 1, 2, 3);
    __m256d idx2 = _mm256_setr_pd(4, 5, 6, 7);
    __m128i filt1, filt2, data1, data2;
    int i = 0;
    for(; i<len-7; i+=8) // process 8 phases
    {
      polyIdxAvx2(_mm256_fmadd_pd(idx1, incr, start), nfiltReg, scaleReg,
          filt1, data1);
      polyIdxAvx2(_mm256_fmadd_pd(idx2, incr, start), nfiltReg, scaleReg,
          filt2, data2);
      idx1 = _mm256_add_pd(idx1, step);
      idx2 = _mm256_add_pd(idx2, step);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&fidx[i]), filt1);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&fidx[i+4]), filt2);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&didx[i]), data1);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&didx[i+4]), data2);
    }
    // the last 1-7 phases: the low half of masks[k] selects k ints, and a
    // zero mask writes nothing
    if(i<len)
    {
      const int n = len-i;
      const __m128i st1 = _mm_load_si128(reinterpret_cast<__m128i const *>(
          masks[std::min(n, 4)]));
      const __m128i st2 = _mm_load_si128(reinterpret_cast<__m128i const *>(
          masks[std::max(n-4, 0)]));
      polyIdxAvx2(_mm256_fmadd_pd(idx1, incr, start), nfiltReg, scaleReg,
          filt1, data1);
      polyIdxAvx2(_mm256_fmadd_pd(idx2, incr, start), nfiltReg, scaleReg,
          filt2, data2);
      _mm_maskstore_ps(reinterpret_cast<float *>(&fidx[i]), st1,
          _mm_castsi128_ps(filt1));
      _mm_maskstore_ps(reinterpret_cast<float *>(&fidx[i+4]), st2,
          _mm_castsi128_ps(filt2));
      _mm_maskstore_ps(reinterpret_cast<float *>(&didx[i]), st1,
          _mm_castsi128_ps(data1));
      _mm_maskstore_ps(reinterpret_cast<float *>(&didx[i+4]), st2,
          _mm_castsi128_ps(data2));
    }
    return phStart+len*phIncr; // phase of the next sample, for the next call
  }
  #endif // end AVX2
  #if !defined(DISABLE_AVX) // AVX 
  __attribute__((__target__("avx")))
  inline double polyphaseLookup(const double phStart, const double phIncr,
      const int len, const double bankStart, const int nfilters,
      const int scale, int * const fidx, int * const didx)
  {
    if(len<=0) return phStart; // no phases: the next one is phStart
    // as the AVX2 version, with a multiply and an add in place of the
    // FMA (and polyIdxAvx)
    const __m256d start = _mm256_set1_pd(phStart-bankStart);
    const __m256d incr = _mm256_set1_pd(phIncr);
    const __m256d nfiltReg = _mm256_set1_pd(nfilters);
    const __m256d scaleReg = _mm256_set1_pd(scale);
    const __m256d step = _mm256_set1_pd(8.0);
    __m256d idx1 = _mm256_setr_pd(0, 1, 2, 3);
    __m256d idx2 = _mm256_setr_pd(4, 5, 6, 7);
    __m128i filt1, filt2, data1, data2;
    int i = 0;
    for(; i<len-7; i+=8) // process 8 phases
    {
      polyIdxAvx(_mm256_add_pd(_mm256_mul_pd(idx1, incr), start), nfiltReg,
          scaleReg, filt1, data1);
      polyIdxAvx(_mm256_add_pd(_mm256_mul_pd(idx2, incr), start), nfiltReg,
          scaleReg, filt2, data2);
      idx1 = _mm256_add_pd(idx1, step);
      idx2 = _mm256_add_pd(idx2, step);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&fidx[i]), filt1);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&fidx[i+4]), filt2);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&didx[i]), data1);
      _mm_storeu_si128(reinterpret_cast<__m128i *>(&didx[i+4]), data2);
    }
    // the last 1-7 phases (see the AVX2 version)
    if(i<len)
    {
      const int n = len-i;
      const __m128i st1 = _mm_load_si128(reinterpret_cast<__m128i const *>(
          masks[std::min(n, 4)]));
      const __m128i st2 = _mm_load_si128(reinterpret_cast<__m128i const *>(
          masks[std::max(n-4, 0)]));
      polyIdxAvx(_mm256_add_pd(_mm256_mul_pd(idx1, incr), start), nfiltReg,
          scaleReg, filt1, data1);
      polyIdxAvx(_mm256_add_pd(_mm256_mul_pd(idx2, incr), start), nfiltReg,
          scaleReg, filt2, data2);
      _mm_maskstore_ps(reinterpret_cast<float *>(&fidx[i]), st1,
          _mm_castsi128_ps(filt1));
      _mm_maskstore_ps(reinterpret_cast<float *>(&fidx[i+4]), st2,
          _mm_castsi128_ps(filt2));
      _mm_maskstore_ps(reinterpret_cast<float *>(&didx[i]), st1,
          _mm_castsi128_ps(data1));
      _mm_maskstore_ps(reinterpret_cast<float *>(&didx[i+4]), st2,
          _mm_castsi128_ps(data2));
    }
    return phStart+len*phIncr; // phase of the next sample, for the next call
  }
  #endif // end AVX 
  __attribute__((__target__("default"))) // default
  inline double polyphaseLookup(const double phStart, const double phIncr,
      const int len, const double bankStart, const int nfilters,
      const int scale, int * const fidx, int * const didx)
  {
    if(len<=0) return phStart; // no phases: the next one is phStart
    double whole, frac;
    int filt, adj;
    // each phase is computed from i (without the rounding that adding
    // phIncr each time builds up), relative to the first filter in the bank
    const double ph0 = phStart-bankStart;
    for(int i=0; i<len; ++i)
    {
      // adjust phase for first filter in bank and convert to range [0:1]
      frac = ph0+i*phIncr;
      whole = floor(frac);  // whole sample offset
      frac -= whole; // fractional offset in filter bank in range [0:1]
      // lookup nearest filter
      filt = int(round(frac*nfilters));
      // if index equal to nfilters, wrap back around to 0 and advance the
      // whole sample offset by 1 sample (compute adjustment)
      adj = std::max(filt-nfilters+1, 0);  // 1 if filt==nfilters, 0 otherwise
      fidx[i] = (filt-adj*nfilters)*scale; // convert to starting index in bank
      didx[i] = int(whole)+adj;
    }
    return phStart+len*phIncr; // phase of the next sample, for the next call
  }

} // namespace EVM
#endif // EVM_FILTER_H
