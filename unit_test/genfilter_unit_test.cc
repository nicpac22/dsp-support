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
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 *
 * Unlike most of my other software, this was vibe-coded.  Use with caution.
 */
//==============================================================================
// Name: genfilter_unit_test.cc
//
// Purpose: Correctness unit test for genfilter.h
//
// Created: 2026/12/17
//
// Description:
//  Checks every GenFilter function against references computed independently
//  in long double, over grids of tap counts (odd and even), windows, sample
//  rates and cutoffs, rolloff factors and interpolation phases (-1 to 1).
//  Each test reports PASS or FAIL; on failure the first few wrong values are
//  printed with the parameters of the filter they come from.
//
//  The references are written from the definitions rather than from the
//  header's code:
//    - windows from Harris's published coefficients, checked in turn against
//      the peak sidelobe and equivalent noise bandwidth the header lists,
//    - lowpass taps as a windowed sinc, bandpass taps as that times
//      2*cos(2*pi*fc*t) (e^(j*2*pi*fc*t) for single sided complex filters),
//      highpass taps as the lowpass taps with alternating signs,
//    - SRRC taps as the inverse Fourier transform of the square root of the
//      raised cosine spectrum, integrated numerically, so the reference has
//      no 0/0 where the closed form does (t = Ts/(4*beta)); the sample rates
//      (and the interpolation bandwidth 1/7 with beta = 0.35) put taps on
//      that point or a rounding error away from it,
//    - interpolation filters from the documented delay rule, checked in turn
//      by interpolating test tones with the documented dot-product index
//      d = k-(taps-1-n).
//  Each filter is compared tap by tap, within 2e-7 of the largest tap of the
//  reference filter.  Frequency responses check that the cutoffs land where
//  the docs say (-6 dB for the windowed sinc filters, -3 dB for SRRC).
//
//  Every layout of the interpolation filters (time-reversed, taps repeated,
//  both) is compared, and invalid arguments must throw std::logic_error
//  itself, not a std::length_error from a vector allocation.
//
//  Exit status is 0 if every test passed, 1 otherwise.
//
//  Compile:
//    g++ -std=c++17 -O2 -I../include/ -o genfilter_unit_test genfilter_unit_test.cc
//    icpx -std=c++17 -O2 -I../include/ -o genfilter_unit_test genfilter_unit_test.cc
//==============================================================================
#include <algorithm>
#include <complex>
#include <vector>
#include <string>
#include <sstream>
#include <iostream>
#include <stdexcept>
#include <cmath>
#include <cstdio>
#include "genfilter.h"

using GenFilter::WinType;
typedef long double ldbl;
typedef std::complex<ldbl> cldbl;

static const ldbl PI_L = 3.141592653589793238462643383279502884L;
static const int MAX_REPORT = 5;  // wrong values printed per test
static int gTests = 0, gFailed = 0;

static const WinType ALL_WINDOWS[] = {GenFilter::NONE, GenFilter::HAMM,
    GenFilter::HANN, GenFilter::BH61, GenFilter::BH67, GenFilter::BH74,
    GenFilter::BH92};

//==============================================================================
// Test bookkeeping
//
// One Check per test line: compare() takes a filter and its reference and
// measures each tap's error against the largest reference tap, require()
// takes a property that must hold.  done() prints the PASS/FAIL line.
//==============================================================================
class Check
{
public:
  // name = test name printed on the result line
  // tolerance = largest allowed error relative to the largest reference tap
  //     (0 for tests made only of require() calls)
  Check(const char* name, double tolerance)
    : _name(name), _tol(tolerance), _filters(0), _values(0), _worst(0),
      _bad(0), _shown(0)
  {
    ++gTests;
  }

  // compares one filter with its reference
  //    desc = the filter's parameters, printed with a wrong value
  //    got = filter taps under test
  //    want = reference taps, same length
  template <typename T, typename R>
  void compare(const std::string& desc, const std::vector<T>& got,
      const std::vector<R>& want)
  {
    ++_filters;
    if(got.size() != want.size())
    {
      fail(desc + ": " + std::to_string(got.size()) + " taps, expected " +
          std::to_string(want.size()));
      return;
    }
    ldbl scale = 0;
    for(size_t k=0; k<want.size(); ++k) scale = std::max(scale, mag(want[k]));
    if(scale == 0) scale = 1;
    for(size_t k=0; k<got.size(); ++k)
    {
      ++_values;
      const ldbl err = mag(toCl(got[k]) - toCl(want[k]))/scale;
      if(!(err <= _tol))
      {
        char buf[256];
        snprintf(buf, sizeof buf, "%s: tap %zu = %s, expected %s (err %.2e)",
            desc.c_str(), k, str(got[k]).c_str(), str(want[k]).c_str(),
            double(err));
        fail(buf);
      }
      if(err == err) _worst = std::max(_worst, double(err));
    }
  }

  // records a property that must hold
  //    ok = whether it holds
  //    desc = what was checked, printed when it fails
  void require(bool ok, const std::string& desc)
  {
    ++_values;
    if(!ok) fail(desc);
  }

  // prints the result line
  //    extra = text added inside the brackets
  void done(const std::string& extra = "")
  {
    const bool pass = (_bad == 0);
    if(!pass) ++gFailed;
    printf("  %-34s %s  [", _name, pass ? "PASS" : "FAIL");
    if(_filters) printf("%ld filters, %ld taps, tol %.0e, worst %.2e",
        _filters, _values, _tol, _worst);
    else printf("%ld checks", _values);
    if(!extra.empty()) printf(", %s", extra.c_str());
    if(_bad) printf(", %d wrong", _bad);
    printf("]\n");
    for(size_t k=0; k<_msgs.size(); ++k) printf("      %s\n", _msgs[k].c_str());
    if(_bad > _shown) printf("      ... %d more\n", _bad-_shown);
  }

private:
  void fail(const std::string& msg)
  {
    ++_bad;
    if(_shown < MAX_REPORT)
    {
      ++_shown;
      _msgs.push_back(msg);
    }
  }
  static cldbl toCl(ldbl val) { return cldbl(val, 0); }
  static cldbl toCl(double val) { return cldbl(val, 0); }
  static cldbl toCl(float val) { return cldbl(val, 0); }
  template <typename T>
  static cldbl toCl(const std::complex<T>& val)
  {
    return cldbl(val.real(), val.imag());
  }
  template <typename T>
  static ldbl mag(const T& val) { return std::abs(toCl(val)); }
  static ldbl mag(const cldbl& val) { return std::abs(val); }
  template <typename T>
  static std::string str(const T& val)
  {
    char buf[64];
    const cldbl cval = toCl(val);
    if(cval.imag() == 0) snprintf(buf, sizeof buf, "%.9g", double(cval.real()));
    else snprintf(buf, sizeof buf, "(%.9g,%.9g)", double(cval.real()),
        double(cval.imag()));
    return buf;
  }

  const char* _name;
  double _tol;
  long _filters, _values;
  double _worst;
  int _bad, _shown;
  std::vector<std::string> _msgs;
};

// printf into a std::string, for filter descriptions
template <typename... Args>
static std::string fmt(const char* format, Args... args)
{
  char buf[256];
  snprintf(buf, sizeof buf, format, args...);
  return buf;
}

// whether calling func throws std::logic_error (a std::length_error, which
// derives from it, means the function reached a vector allocation with a bad
// size instead of rejecting the argument itself, and does not count)
//    func = callable to run
template <typename Func>
static bool throwsLogic(Func func)
{
  try
  {
    func();
  }
  catch(const std::length_error&)
  {
    return false;
  }
  catch(const std::logic_error&)
  {
    return true;
  }
  catch(...)
  {
    return false;
  }
  return false;
}

//==============================================================================
// References
//==============================================================================

// window value u cycles from its center (u from -0.5 to 0.5), from Harris's
// published coefficients ("On the use of windows for harmonic analysis with
// the discrete Fourier transform", 1978): a0 + a1*cos(2*pi*u) + ...
//    win = window type
//    u = offset from the window's center in cycles of its length
//    winRef = window value
static ldbl winRef(WinType win, ldbl u)
{
  static const ldbl coef[][4] = {
    {1, 0, 0, 0},                           // NONE
    {0.54L, 0.46L, 0, 0},                   // HAMM
    {0.5L, 0.5L, 0, 0},                     // HANN
    {0.44959L, 0.49364L, 0.05677L, 0},      // BH61, 3-term -61 dB
    {0.42323L, 0.49755L, 0.07922L, 0},      // BH67, 3-term -67 dB
    {0.40217L, 0.49703L, 0.09892L, 0.00188L},  // BH74, 4-term -74 dB
    {0.35875L, 0.48829L, 0.14128L, 0.01168L}}; // BH92, 4-term -92 dB
  int row = 0;
  switch(win)
  {
    case GenFilter::NONE: row = 0; break;
    case GenFilter::HAMM: row = 1; break;
    case GenFilter::HANN: row = 2; break;
    case GenFilter::BH61: row = 3; break;
    case GenFilter::BH67: row = 4; break;
    case GenFilter::BH74: row = 5; break;
    case GenFilter::BH92: row = 6; break;
    default: throw std::logic_error("winRef: not a window");
  }
  ldbl val = 0;
  for(int k=0; k<4; ++k) val += coef[row][k]*cosl(2*PI_L*k*u);
  return val;
}

// sin(pi*x)/(pi*x)
static ldbl sincRef(ldbl x)
{
  return (x == 0) ? 1 : sinl(PI_L*x)/(PI_L*x);
}

// square root raised cosine pulse at t symbol periods: the inverse Fourier
// transform of the square root of the raised cosine spectrum (symbol period
// 1), which is 1 up to (1-beta)/2 cycles per symbol and then
// cos(pi/(2*beta)*(|f|-(1-beta)/2)) down to 0 at (1+beta)/2.  The flat part is
// integrated in closed form and the rolloff numerically (composite 8-point
// Gauss-Legendre, with panels short enough that cos(2*pi*f*t) turns at most a
// quarter cycle in each), so unlike the closed form it has no 0/0 at
// t = 1/(4*beta).  Its value at t = 0 is 1-beta+4*beta/pi.
//    t = time in symbol periods
//    beta = rolloff factor, 0 to 1
//    srrcRef = pulse value
static ldbl srrcRef(ldbl t, ldbl beta)
{
  // positive nodes and their weights on [-1, 1]
  static const ldbl node[4] = {
      0.183434642495649804939476142360184L,
      0.525532409916328985817739049189246L,
      0.796666477413626739591553936475831L,
      0.960289856497536231683560868569473L};
  static const ldbl weight[4] = {
      0.362683783378361982965150449277196L,
      0.313706645877887287337962201986601L,
      0.222381034453374470544355994426241L,
      0.101228536290376259152531354309962L};
  const ldbl flatEdge = (1-beta)/2;
  ldbl val = (t == 0) ? 2*flatEdge : sinl(2*PI_L*flatEdge*t)/(PI_L*t);
  if(beta > 0)
  {
    const int panels = 4 + int(ceill(4*fabsl(t)*beta));
    const ldbl halfWidth = beta/panels/2;
    ldbl sum = 0;
    for(int pan=0; pan<panels; ++pan)
    {
      const ldbl mid = flatEdge + (2*pan+1)*halfWidth;
      for(int k=0; k<8; ++k)
      {
        const ldbl freq = mid + ((k < 4) ? -node[k] : node[k-4])*halfWidth;
        sum += weight[k%4]*cosl(PI_L/(2*beta)*(freq-flatEdge))*
            cosl(2*PI_L*freq*t);
      }
    }
    val += 2*sum*halfWidth;
  }
  return val;
}

// time of tap i from the center of a filter of len taps, in samples
static ldbl tapTime(int i, int len)
{
  return i - (len-1)/2.0L;
}

// sign that moves tap i of a len tap lowpass filter up to the nyquist rate:
// +1 at t=0 for odd lengths, alternating; for even lengths +1 for the tap
// just after t=0
static int nyqSign(int i, int len)
{
  return ((i - len/2) % 2 == 0) ? 1 : -1;
}

// windowed sinc lowpass reference, 2*fc*sampInterval*sinc(2*fc*t)*w(t/(len-1))
//    len = number of taps
//    cutoff = cutoff frequency in Hz
//    sampInterval = sampling interval in seconds
//    win = window type
static std::vector<ldbl> lpfRef(int len, ldbl cutoff, ldbl sampInterval,
    WinType win)
{
  std::vector<ldbl> taps(len);
  for(int i=0; i<len; ++i)
  {
    const ldbl t = tapTime(i, len);
    const ldbl u = (len > 1) ? t/(len-1) : 0;
    taps[i] = 2*cutoff*sampInterval*sincRef(2*cutoff*sampInterval*t)*
        winRef(win, u);
  }
  return taps;
}

// SRRC lowpass reference at t/Ts = t*sampInterval*2*cutoff
//    len = number of taps
//    cutoff = 1/2 the 3 dB bandwidth (1/2 the baud rate) in Hz
//    sampInterval = sampling interval in seconds
//    beta = rolloff factor
static std::vector<ldbl> srrcLpfRef(int len, ldbl cutoff, ldbl sampInterval,
    ldbl beta)
{
  std::vector<ldbl> taps(len);
  for(int i=0; i<len; ++i)
  {
    taps[i] = srrcRef(tapTime(i, len)*sampInterval*2*cutoff, beta);
  }
  return taps;
}

// moves lowpass reference taps to a center frequency: times 2*cos(2*pi*fc*t)
//    lowpass = lowpass taps, centered on (len-1)/2
//    center = center frequency in Hz
//    sampInterval = sampling interval in seconds
static std::vector<ldbl> modCos(const std::vector<ldbl>& lowpass, ldbl center,
    ldbl sampInterval)
{
  const int len = int(lowpass.size());
  std::vector<ldbl> taps(len);
  for(int i=0; i<len; ++i)
  {
    taps[i] = 2*cosl(2*PI_L*center*sampInterval*tapTime(i, len))*lowpass[i];
  }
  return taps;
}

// moves lowpass reference taps to a center frequency: times
// e^(j*2*pi*fc*t)
//    lowpass = lowpass taps, centered on (len-1)/2
//    center = center frequency in Hz
//    sampInterval = sampling interval in seconds
static std::vector<cldbl> modExp(const std::vector<ldbl>& lowpass,
    ldbl center, ldbl sampInterval)
{
  const int len = int(lowpass.size());
  std::vector<cldbl> taps(len);
  for(int i=0; i<len; ++i)
  {
    const ldbl ph = 2*PI_L*center*sampInterval*tapTime(i, len);
    taps[i] = cldbl(cosl(ph), sinl(ph))*lowpass[i];
  }
  return taps;
}

// moves lowpass reference taps up to the nyquist rate (alternating signs)
//    lowpass = lowpass taps
static std::vector<ldbl> modNyq(const std::vector<ldbl>& lowpass)
{
  const int len = int(lowpass.size());
  std::vector<ldbl> taps(len);
  for(int i=0; i<len; ++i) taps[i] = nyqSign(i, len)*lowpass[i];
  return taps;
}

// a real reference as complex taps with zero imaginary parts
static std::vector<cldbl> toComplex(const std::vector<ldbl>& taps)
{
  return std::vector<cldbl>(taps.begin(), taps.end());
}

// documented sample delay of an interpolation filter: (len-1)/2 +
// floor(phase+0.5) for odd lengths, len/2 + floor(phase) for even lengths
//    len = number of taps
//    phase = interpolation phase in cycles
static int interpDelayRef(int len, ldbl phase)
{
  if(len%2) return (len-1)/2 + int(floorl(phase+0.5L));
  return len/2 + int(floorl(phase));
}

// time of tap i of an interpolation filter in samples (before reversing)
static ldbl interpTime(int i, int len, ldbl phase)
{
  return i - interpDelayRef(len, phase) + phase;
}

// windowed sinc interpolation reference, bw*sinc(bw*t)*w(t/len) at
// t = i - delay + phase (before reversing)
//    len = number of taps
//    phase = interpolation phase in cycles
//    bw = bandwidth as a fraction of the sampling rate
//    win = window type
static std::vector<ldbl> interpRef(int len, ldbl phase, ldbl bw,
    WinType win)
{
  std::vector<ldbl> taps(len);
  for(int i=0; i<len; ++i)
  {
    const ldbl t = interpTime(i, len, phase);
    taps[i] = bw*sincRef(bw*t)*winRef(win, t/len);
  }
  return taps;
}

// puts reference taps in a filter layout: time-reversed and/or each tap
// repeated
//    taps = reference taps
//    reverse = whether to reverse them
//    repeat = whether to put 2 copies of each tap consecutively
template <typename T>
static std::vector<T> layout(const std::vector<T>& taps, bool reverse,
    bool repeat)
{
  std::vector<T> out(taps);
  if(reverse) std::reverse(out.begin(), out.end());
  if(repeat)
  {
    std::vector<T> twice(2*out.size());
    for(size_t k=0; k<out.size(); ++k) twice[2*k] = twice[2*k+1] = out[k];
    out.swap(twice);
  }
  return out;
}

// magnitude of a filter's frequency response
//    taps = filter taps
//    freq = frequency in cycles per sample
template <typename T>
static double respMag(const std::vector<T>& taps, ldbl freq)
{
  cldbl sum = 0;
  for(size_t k=0; k<taps.size(); ++k)
  {
    const ldbl ph = -2*PI_L*freq*ldbl(k);
    sum += cldbl(cosl(ph), sinl(ph))*cldbl(std::real(taps[k]),
        std::imag(taps[k]));
  }
  return double(std::abs(sum));
}

// largest response magnitude over a band of frequencies
//    taps = filter taps
//    lo, hi = band edges in cycles per sample
template <typename T>
static double maxResp(const std::vector<T>& taps, ldbl lo, ldbl hi)
{
  double worst = 0;
  const int steps = 400;
  for(int k=0; k<=steps; ++k)
  {
    worst = std::max(worst, respMag(taps, lo + (hi-lo)*k/steps));
  }
  return worst;
}

static double toDb(double val)
{
  return 20*log10(std::max(val, 1e-300));
}

//==============================================================================
// Window tests
//==============================================================================
static void testWindows()
{
  printf("\nwindows\n");
  const int lens[] = {1, 2, 3, 4, 5, 7, 8, 16, 31, 32, 33, 64, 100, 127, 128,
      255, 256, 1000};
  {
    // createWindow, both overloads: w((i-(len-1)/2)/(len-1)), 1 for 1 tap;
    // the float overload is the double one rounded.  The error is relative to
    // the largest tap, which for 2 taps is the window's edge value (the
    // cosine terms nearly cancel there)
    Check dbl("createWindow (double)", 1e-12);
    Check flt("createWindow (float)", 0);
    for(WinType win : ALL_WINDOWS)
    {
      for(int len : lens)
      {
        std::vector<double> wd;
        std::vector<float> wf;
        GenFilter::createWindow(wd, len, win);
        GenFilter::createWindow(wf, len, win);
        std::vector<ldbl> ref(len);
        for(int i=0; i<len; ++i)
        {
          ref[i] = winRef(win, (len > 1) ? tapTime(i, len)/(len-1) : 0);
        }
        const std::string desc = fmt("%s len %d",
            GenFilter::win2str(win).c_str(), len);
        dbl.compare(desc, wd, ref);
        std::vector<float> rounded(wd.begin(), wd.end());
        flt.compare(desc, wf, rounded);
      }
    }
    dbl.done();
    flt.done();
  }
  {
    // windowTap over its whole range
    Check chk("windowTap", 1e-14);
    for(WinType win : ALL_WINDOWS)
    {
      std::vector<double> got;
      std::vector<ldbl> ref;
      for(int k=-200; k<=200; ++k)
      {
        got.push_back(GenFilter::windowTap(k/400.0, win));
        ref.push_back(winRef(win, k/400.0L));
      }
      chk.compare(GenFilter::win2str(win), got, ref);
    }
    chk.done();
  }
  {
    // the header's table: peak sidelobe (dB) and equivalent noise bandwidth
    // (bins) of each window, measured on createWindow's taps (256 for the
    // sidelobes, 1024 for the ENBW, which comes out len/(len-1) times the
    // table's value).  The limits allow for the table's rounding (Hann is
    // -31.5 dB, Hamming -42.7); a wrong coefficient moves these by more.
    struct WinSpec { WinType win; double sidelobe, enbw; };
    const WinSpec specs[] = {{GenFilter::HANN, -31.0, 1.50},
        {GenFilter::HAMM, -42.0, 1.36}, {GenFilter::BH61, -61.0, 1.61},
        {GenFilter::BH67, -67.0, 1.71}, {GenFilter::BH74, -73.5, 1.79},
        {GenFilter::BH92, -91.5, 2.00}};
    Check chk("window sidelobes and ENBW", 0);
    const int len = 256, enbwLen = 1024;
    std::string worst;
    for(const WinSpec& spec : specs)
    {
      std::vector<double> win;
      GenFilter::createWindow(win, enbwLen, spec.win);
      double sum = 0, sumSq = 0;
      for(double val : win)
      {
        sum += val;
        sumSq += val*val;
      }
      const double enbw = enbwLen*sumSq/(sum*sum);
      GenFilter::createWindow(win, len, spec.win);
      sum = 0;
      for(double val : win) sum += val;
      // walk past the main lobe to its first null, then take the largest
      // value up to 64 bins
      const double step = 0.02/len;
      double freq = step, prev = respMag(win, 0), cur = respMag(win, freq);
      while(cur < prev)
      {
        prev = cur;
        freq += step;
        cur = respMag(win, freq);
      }
      double peak = 0;
      for(; freq < 64.0/len; freq += step)
      {
        peak = std::max(peak, respMag(win, freq));
      }
      const double sidelobe = toDb(peak/sum);
      chk.require(sidelobe <= spec.sidelobe, fmt("%s peak sidelobe %.1f dB, "
          "limit %.1f", GenFilter::win2str(spec.win).c_str(), sidelobe,
          spec.sidelobe));
      chk.require(fabs(enbw - spec.enbw) <= 0.01, fmt("%s ENBW %.3f bins, "
          "table %.2f", GenFilter::win2str(spec.win).c_str(), enbw,
          spec.enbw));
      worst += fmt("%s%s %.1f", worst.empty() ? "" : " ",
          GenFilter::win2str(spec.win).c_str(), sidelobe);
    }
    chk.done(worst + " dB");
  }
  {
    // window types that aren't windows must throw
    Check chk("window type errors", 0);
    // -2 is in the enumeration's range (-8 to 7) but isn't one of its values
    const WinType bad[] = {GenFilter::SRRC, GenFilter::UNKNOWN,
        static_cast<WinType>(-2)};
    for(WinType win : bad)
    {
      std::vector<double> wd;
      std::vector<float> wf;
      chk.require(throwsLogic([&]{ GenFilter::createWindow(wd, 8, win); }),
          fmt("createWindow(double) type %d", int(win)));
      chk.require(throwsLogic([&]{ GenFilter::createWindow(wf, 8, win); }),
          fmt("createWindow(float) type %d", int(win)));
      chk.require(throwsLogic([&]{ GenFilter::windowTap(0.1, win); }),
          fmt("windowTap type %d", int(win)));
    }
    chk.done();
  }
  {
    // str2win: case insensitive, by the first 4 letters; win2str: the 4
    // letter names, UNKNOWN for anything else
    Check chk("str2win / win2str", 0);
    const WinType all[] = {GenFilter::NONE, GenFilter::SRRC, GenFilter::HAMM,
        GenFilter::HANN, GenFilter::BH61, GenFilter::BH67, GenFilter::BH74,
        GenFilter::BH92};
    for(WinType win : all)
    {
      const std::string name = GenFilter::win2str(win);
      std::string lower = name;
      for(char& ch : lower) ch = char(tolower(ch));
      chk.require(GenFilter::str2win(name) == win, name + " round trip");
      chk.require(GenFilter::str2win(lower) == win, lower);
      chk.require(GenFilter::str2win(lower + "ing") == win, lower + "ing");
    }
    struct Named { const char* text; WinType win; };
    const Named named[] = {{"Hanning", GenFilter::HANN},
        {"hamming", GenFilter::HAMM}, {"Bh92x", GenFilter::BH92},
        {"hann\xe9", GenFilter::HANN}, {"\xe9hann", GenFilter::UNKNOWN},
        {"", GenFilter::UNKNOWN}, {"han", GenFilter::UNKNOWN},
        {"foo", GenFilter::UNKNOWN}, {" hann", GenFilter::UNKNOWN}};
    for(const Named& item : named)
    {
      const WinType got = GenFilter::str2win(item.text);
      chk.require(got == item.win, fmt("str2win(\"%s\") = %d, expected %d",
          item.text, int(got), int(item.win)));
    }
    chk.require(GenFilter::win2str(GenFilter::UNKNOWN) == "UNKNOWN",
        "win2str(UNKNOWN)");
    chk.require(GenFilter::win2str(static_cast<WinType>(-2)) == "UNKNOWN",
        "win2str(-2)");
    chk.done();
  }
}

//==============================================================================
// Windowed sinc lowpass, bandpass and highpass tests
//==============================================================================
static const int FILT_LENS[] = {2, 3, 4, 7, 8, 31, 32, 33, 64, 101, 128,
    255};
static const ldbl TAP_TOL = 2e-7;   // float taps against long double

static void testSincFilters()
{
  printf("\ncreateLPF / createBPF / createHPF  (windowed sinc)\n");
  struct Rate { double fs, cutoff; };
  const Rate lowpass[] = {{1, 0.05}, {1, 0.2}, {1, 0.25}, {1, 0.5},
      {48000, 3000}, {1e6, 123456.7}, {3e6, 1e6/3}, {7.68e6, 1.92e6}};
  {
    // taps, both overloads, and the returned delay ((len-1)/2 samples)
    Check chk("createLPF", TAP_TOL);
    Check cpx("createLPF complex", TAP_TOL);
    Check dly("createLPF delay", 0);
    for(const Rate& rate : lowpass)
    {
      for(WinType win : ALL_WINDOWS)
      {
        for(int len : FILT_LENS)
        {
          const double sampInterval = 1/rate.fs;
          std::vector<float> taps;
          std::vector<std::complex<float> > ctaps;
          const double delay = GenFilter::createLPF(len, rate.cutoff,
              sampInterval, win, taps);
          const double cdelay = GenFilter::createLPF(len, rate.cutoff,
              sampInterval, win, ctaps);
          const std::vector<ldbl> ref = lpfRef(len, rate.cutoff, sampInterval,
              win);
          const std::string desc = fmt("fs %g fc %g %s len %d", rate.fs,
              rate.cutoff, GenFilter::win2str(win).c_str(), len);
          chk.compare(desc, taps, ref);
          cpx.compare(desc, ctaps, toComplex(ref));
          const double want = (len-1)/2.0*sampInterval;
          dly.require(fabs(delay-want) <= 1e-15*want && delay == cdelay,
              fmt("%s: delay %g, expected %g", desc.c_str(), delay, want));
        }
      }
    }
    chk.done();
    cpx.done();
    dly.done();
  }
  struct Band { double fs, cutoff1, cutoff2; };
  const Band bands[] = {{1, 0.1, 0.3}, {1, 0, 0.2}, {1, 0.3, 0.5},
      {1, 0.01, 0.02}, {48000, 3000, 9000}, {1e6, 1e5, 1.7e5},
      {3e6, 1e6/3, 1e6}};
  {
    // real taps: the lowpass at half the bandwidth times 2*cos(2*pi*fc*t);
    // complex: e^(j*2*pi*fc*t) single sided, the real taps double sided
    Check chk("createBPF", TAP_TOL);
    Check one("createBPF complex single sided", TAP_TOL);
    Check two("createBPF complex double sided", TAP_TOL);
    std::vector<Band> cbands(bands, bands + sizeof(bands)/sizeof(bands[0]));
    cbands.push_back({1, -0.3, -0.1});
    cbands.push_back({1, -0.5, 0.5});
    cbands.push_back({1e6, -2e5, 1e5});
    for(const Band& band : cbands)
    {
      for(WinType win : ALL_WINDOWS)
      {
        for(int len : FILT_LENS)
        {
          const double sampInterval = 1/band.fs;
          const ldbl center = (ldbl(band.cutoff1) + band.cutoff2)/2;
          const std::vector<ldbl> lowpass = lpfRef(len,
              (ldbl(band.cutoff2) - band.cutoff1)/2, sampInterval, win);
          const std::string desc = fmt("fs %g %g-%g %s len %d", band.fs,
              band.cutoff1, band.cutoff2, GenFilter::win2str(win).c_str(),
              len);
          if(band.cutoff1 >= 0)
          {
            std::vector<float> taps;
            GenFilter::createBPF(len, band.cutoff1, band.cutoff2, sampInterval,
                win, taps);
            chk.compare(desc, taps, modCos(lowpass, center, sampInterval));
          }
          std::vector<std::complex<float> > ctaps;
          GenFilter::createBPF(len, band.cutoff1, band.cutoff2, sampInterval,
              win, ctaps, true);
          one.compare(desc, ctaps, modExp(lowpass, center, sampInterval));
          GenFilter::createBPF(len, band.cutoff1, band.cutoff2, sampInterval,
              win, ctaps, false);
          two.compare(desc, ctaps, toComplex(modCos(lowpass, center,
              sampInterval)));
        }
      }
    }
    chk.done();
    one.done();
    two.done();
  }
  {
    // the lowpass at fs/2-fc with alternating signs (even lengths come out
    // antisymmetric, as documented)
    Check chk("createHPF", TAP_TOL);
    Check cpx("createHPF complex", TAP_TOL);
    const Rate highpass[] = {{1, 0}, {1, 0.05}, {1, 0.2}, {1, 0.3},
        {1, 0.45}, {48000, 12000}, {1e6, 3e5}};
    for(const Rate& rate : highpass)
    {
      for(WinType win : ALL_WINDOWS)
      {
        for(int len : FILT_LENS)
        {
          const double sampInterval = 1/rate.fs;
          std::vector<float> taps;
          std::vector<std::complex<float> > ctaps;
          GenFilter::createHPF(len, rate.cutoff, sampInterval, win, taps);
          GenFilter::createHPF(len, rate.cutoff, sampInterval, win, ctaps);
          const std::vector<ldbl> ref = modNyq(lpfRef(len,
              1/(2*ldbl(sampInterval)) - rate.cutoff, sampInterval, win));
          const std::string desc = fmt("fs %g fc %g %s len %d", rate.fs,
              rate.cutoff, GenFilter::win2str(win).c_str(), len);
          chk.compare(desc, taps, ref);
          cpx.compare(desc, ctaps, toComplex(ref));
        }
      }
    }
    chk.done();
    cpx.done();
  }
  {
    // responses of long filters: -6 dB at the cutoffs, 0 dB in the passband
    // and the window's attenuation past the transition band, which is the
    // main lobe width (2 bins each side for Hann, 4 for BH92) around each
    // cutoff
    Check chk("windowed sinc responses", 0);
    struct Win { WinType win; int halfLobe; double stopDb; };
    const Win wins[] = {{GenFilter::HANN, 2, -43}, {GenFilter::BH92, 4, -90}};
    for(const Win& item : wins)
    {
      for(int len : {127, 128})
      {
        const double edge = item.halfLobe/double(len);
        const std::string name = fmt("%s len %d",
            GenFilter::win2str(item.win).c_str(), len);
        std::vector<float> lpf, bpf, hpf;
        std::vector<std::complex<float> > cbpf;
        GenFilter::createLPF(len, 2000, 1/10000.0, item.win, lpf);
        GenFilter::createBPF(len, 1000, 3000, 1/10000.0, item.win, bpf);
        GenFilter::createBPF(len, 1000, 3000, 1/10000.0, item.win, cbpf,
            true);
        GenFilter::createHPF(len, 3000, 1/10000.0, item.win, hpf);
        // cutoffs at -6 dB (0.5)
        const double cut[] = {respMag(lpf, 0.2), respMag(bpf, 0.1),
            respMag(bpf, 0.3), respMag(cbpf, 0.1), respMag(cbpf, 0.3),
            respMag(hpf, 0.3)};
        for(double val : cut)
        {
          chk.require(fabs(val-0.5) <= 0.01, fmt("%s: |H| %.4f at a cutoff, "
              "expected 0.5", name.c_str(), val));
        }
        // passbands at 0 dB
        const double pass[] = {respMag(lpf, 0), respMag(bpf, 0.2),
            respMag(cbpf, 0.2), respMag(hpf, 0.5),
            respMag(hpf, 0.4)};
        for(double val : pass)
        {
          chk.require(fabs(val-1) <= 0.01, fmt("%s: |H| %.4f in a passband, "
              "expected 1", name.c_str(), val));
        }
        // stopbands
        const double stop[] = {maxResp(lpf, 0.2 + edge, 0.5),
            maxResp(bpf, 0, 0.1 - edge), maxResp(bpf, 0.3 + edge, 0.5),
            maxResp(cbpf, -0.5, 0.1 - edge), maxResp(cbpf, 0.3 + edge, 0.5),
            maxResp(hpf, 0, 0.3 - edge)};
        for(double val : stop)
        {
          chk.require(toDb(val) <= item.stopDb, fmt("%s: stopband %.1f dB, "
              "limit %.0f", name.c_str(), toDb(val), item.stopDb));
        }
      }
    }
    chk.done();
  }
  {
    // invalid cutoffs must throw
    Check chk("windowed sinc errors", 0);
    std::vector<float> taps;
    std::vector<std::complex<float> > ctaps;
    const WinType win = GenFilter::HANN;
    chk.require(throwsLogic([&]{ GenFilter::createLPF(31, 0.6, 1, win,
        taps); }), "createLPF fc > fs/2");
    chk.require(throwsLogic([&]{ GenFilter::createLPF(31, -0.1, 1, win,
        taps); }), "createLPF fc < 0");
    chk.require(throwsLogic([&]{ GenFilter::createLPF(31, 0.6, 1, win,
        ctaps); }), "createLPF complex fc > fs/2");
    chk.require(throwsLogic([&]{ GenFilter::createHPF(31, 0.6, 1, win,
        taps); }), "createHPF fc > fs/2");
    chk.require(throwsLogic([&]{ GenFilter::createHPF(31, -0.1, 1, win,
        ctaps); }), "createHPF complex fc < 0");
    const double badReal[][2] = {{0.2, 0.2}, {0.3, 0.2}, {-0.1, 0.2},
        {0.1, 0.6}};
    for(const auto& cut : badReal)
    {
      chk.require(throwsLogic([&]{ GenFilter::createBPF(31, cut[0], cut[1], 1,
          win, taps); }), fmt("createBPF %g-%g", cut[0], cut[1]));
    }
    const double badCpx[][2] = {{0.2, 0.2}, {0.3, 0.2}, {-0.6, 0.2},
        {0.1, 0.6}};
    for(const auto& cut : badCpx)
    {
      chk.require(throwsLogic([&]{ GenFilter::createBPF(31, cut[0], cut[1], 1,
          win, ctaps, true); }), fmt("createBPF complex %g-%g", cut[0],
          cut[1]));
    }
    chk.done();
  }
}

//==============================================================================
// SRRC tests
//==============================================================================
static void testSrrc()
{
  printf("\ncreateLSRRC / createBSRRC / createHSRRC  (square root raised "
      "cosine)\n");
  const double bauds[] = {1e3, 2400, 9600, 1e6, 1.2288e6, 3.84e6, 25e6};
  const double spss[] = {2, 3, 3.7, 4, 5, 6, 8, 10, 16};
  const double betas[] = {0, 0.125, 0.22, 0.25, 0.35, 0.5, 1};
  const int span = 6;   // symbols on each side of t=0
  {
    // these rates put t = Ts/(4*beta) on a tap for many of the rolloffs,
    // where the closed form is 0/0
    Check chk("createLSRRC", TAP_TOL);
    Check cpx("createLSRRC complex", TAP_TOL);
    Check dly("createLSRRC delay", 0);
    for(double baud : bauds)
    {
      for(double sps : spss)
      {
        for(double beta : betas)
        {
          for(int odd=0; odd<2; ++odd)
          {
            const int len = int(2*span*sps) + odd;
            const double sampInterval = 1/(baud*sps);
            const double cutoff = baud/2;
            std::vector<float> taps;
            std::vector<std::complex<float> > ctaps;
            const double delay = GenFilter::createLSRRC(len, cutoff,
                sampInterval, beta, taps);
            GenFilter::createLSRRC(len, cutoff, sampInterval, beta, ctaps);
            const std::vector<ldbl> ref = srrcLpfRef(len, cutoff, sampInterval,
                beta);
            const std::string desc = fmt("baud %g sps %g beta %g len %d",
                baud, sps, beta, len);
            chk.compare(desc, taps, ref);
            cpx.compare(desc, ctaps, toComplex(ref));
            const double want = (len-1)/2.0*sampInterval;
            dly.require(fabs(delay-want) <= 1e-15*want, fmt("%s: delay %g, "
                "expected %g", desc.c_str(), delay, want));
          }
        }
      }
    }
    chk.done();
    cpx.done();
    dly.done();
  }
  {
    // bandpass: the lowpass at half the bandwidth (t/Ts = t*(c2-c1)) times
    // 2*cos(2*pi*fc*t) or e^(j*2*pi*fc*t); highpass: the lowpass at fs/2-fc
    // with alternating signs
    Check chk("createBSRRC", TAP_TOL);
    Check one("createBSRRC complex single sided", TAP_TOL);
    Check two("createBSRRC complex double sided", TAP_TOL);
    Check hpf("createHSRRC", TAP_TOL);
    Check chp("createHSRRC complex", TAP_TOL);
    struct Band { double fs, cutoff1, cutoff2; };
    const Band bands[] = {{1, 0.1, 0.3}, {1, 0.2, 0.45}, {9600, 1200, 3600},
        {1e6, 1e5, 3.5e5}, {1, -0.3, -0.05}, {1, -0.25, 0.25}};
    const int lens[] = {24, 25, 48, 49, 97};
    for(const Band& band : bands)
    {
      for(double beta : betas)
      {
        for(int len : lens)
        {
          const double sampInterval = 1/band.fs;
          const ldbl center = (ldbl(band.cutoff1) + band.cutoff2)/2;
          const std::vector<ldbl> lowpass = srrcLpfRef(len,
              (ldbl(band.cutoff2) - band.cutoff1)/2, sampInterval, beta);
          const std::string desc = fmt("fs %g %g-%g beta %g len %d", band.fs,
              band.cutoff1, band.cutoff2, beta, len);
          std::vector<float> taps;
          std::vector<std::complex<float> > ctaps;
          if(band.cutoff1 >= 0)
          {
            GenFilter::createBSRRC(len, band.cutoff1, band.cutoff2,
                sampInterval, beta, taps);
            chk.compare(desc, taps, modCos(lowpass, center, sampInterval));
            // highpass at the band's upper edge
            const std::vector<ldbl> ref = modNyq(srrcLpfRef(len,
                1/(2*ldbl(sampInterval)) - band.cutoff2, sampInterval, beta));
            GenFilter::createHSRRC(len, band.cutoff2, sampInterval, beta,
                taps);
            GenFilter::createHSRRC(len, band.cutoff2, sampInterval, beta,
                ctaps);
            hpf.compare(desc, taps, ref);
            chp.compare(desc, ctaps, toComplex(ref));
          }
          GenFilter::createBSRRC(len, band.cutoff1, band.cutoff2, sampInterval,
              beta, ctaps, true);
          one.compare(desc, ctaps, modExp(lowpass, center, sampInterval));
          GenFilter::createBSRRC(len, band.cutoff1, band.cutoff2, sampInterval,
              beta, ctaps, false);
          two.compare(desc, ctaps, toComplex(modCos(lowpass, center,
              sampInterval)));
        }
      }
    }
    chk.done();
    one.done();
    two.done();
    hpf.done();
    chp.done();
  }
  {
    // taps a relative distance delta from t = Ts/(4*beta), on both sides:
    // too close, the closed form loses all accuracy to its 0/0, so the
    // functions take its limit there, which they must not do too far away.
    // createLSRRC puts the tap 4 samples from t=0 (cutoff =
    // edge*(1+delta)/8 at sampInterval = 1), createInterpSRRC at
    // t = n + phase = edge*(1+delta) (bw = 1).
    Check chk("SRRC near t = Ts/(4*beta)", TAP_TOL);
    const double deltas[] = {1e-4, 1e-6, 1e-7, 2e-8, 1e-8, 5e-9, 1e-9, 1e-10,
        1e-12, 1e-14};
    for(double beta : {0.125, 0.25, 0.35, 0.5, 1.0})
    {
      for(double delta : deltas)
      {
        for(int side=-1; side<=1; side+=2)
        {
          const ldbl edge = 1/(4*ldbl(beta));
          const ldbl near = edge*(1 + side*ldbl(delta));
          const double cutoff = double(near/8);
          std::vector<float> taps;
          GenFilter::createLSRRC(41, cutoff, 1, beta, taps);
          const std::string desc = fmt("beta %g delta %g", beta,
              side*delta);
          chk.compare("createLSRRC " + desc, taps, srrcLpfRef(41, cutoff,
              1, beta));
          const int whole = int(floorl(near + 0.5L));
          const double phase = double(near - whole);
          GenFilter::createInterpSRRC(15, phase, 1.0, beta, false, false,
              taps);
          std::vector<ldbl> ref(15);
          for(int i=0; i<15; ++i)
          {
            ref[i] = srrcRef(interpTime(i, 15, phase), beta);
          }
          chk.compare("createInterpSRRC " + desc, taps, ref);
        }
      }
    }
    chk.done();
  }
  {
    // the cutoff is the -3 dB point: |H| = sps*sqrt(1/2) at baud/2 and sps
    // at 0 (a 32 symbol filter, 8 samples per symbol)
    Check chk("SRRC responses", 0);
    for(double beta : {0.22, 0.35, 0.5})
    {
      const int sps = 8, len = 32*sps + 1;
      std::vector<float> lpf, bpf, hpf;
      std::vector<std::complex<float> > cbpf;
      GenFilter::createLSRRC(len, 0.5, 1.0/sps, beta, lpf);
      GenFilter::createBSRRC(len, 1.0, 2.0, 1.0/sps, beta, bpf);
      GenFilter::createBSRRC(len, 1.0, 2.0, 1.0/sps, beta, cbpf, true);
      GenFilter::createHSRRC(len, 3.5, 1.0/sps, beta, hpf);
      // in cycles per sample: lowpass edge 1/16, band 1/8 to 2/8 (center
      // 3/16), highpass edge 3.5/8
      const double cut[] = {respMag(lpf, 1.0/16), respMag(bpf, 1.0/8),
          respMag(bpf, 2.0/8), respMag(cbpf, 1.0/8), respMag(cbpf, 2.0/8),
          respMag(hpf, 3.5/8)};
      for(double val : cut)
      {
        chk.require(fabs(val/sps - sqrt(0.5)) <= 0.005, fmt("beta %g: "
            "|H|/sps %.4f at a cutoff, expected 0.7071", beta, val/sps));
      }
      const double pass[] = {respMag(lpf, 0), respMag(bpf, 3.0/16),
          respMag(cbpf, 3.0/16), respMag(hpf, 0.5)};
      for(double val : pass)
      {
        chk.require(fabs(val/sps - 1) <= 0.005, fmt("beta %g: |H|/sps %.4f "
            "in a passband, expected 1", beta, val/sps));
      }
    }
    chk.done();
  }
  {
    // invalid cutoffs and rolloff factors must throw
    Check chk("SRRC errors", 0);
    std::vector<float> taps;
    std::vector<std::complex<float> > ctaps;
    chk.require(throwsLogic([&]{ GenFilter::createLSRRC(31, 0.6, 1, 0.3,
        taps); }), "createLSRRC fc > fs/2");
    chk.require(throwsLogic([&]{ GenFilter::createLSRRC(31, -0.1, 1, 0.3,
        ctaps); }), "createLSRRC complex fc < 0");
    chk.require(throwsLogic([&]{ GenFilter::createHSRRC(31, 0.6, 1, 0.3,
        taps); }), "createHSRRC fc > fs/2");
    chk.require(throwsLogic([&]{ GenFilter::createBSRRC(31, 0.3, 0.2, 1, 0.3,
        taps); }), "createBSRRC cutoff2 < cutoff1");
    chk.require(throwsLogic([&]{ GenFilter::createBSRRC(31, -0.1, 0.2, 1,
        0.3, taps); }), "createBSRRC cutoff1 < 0");
    chk.require(throwsLogic([&]{ GenFilter::createBSRRC(31, 0.2, 0.2, 1, 0.3,
        ctaps, true); }), "createBSRRC complex cutoff2 == cutoff1");
    chk.require(throwsLogic([&]{ GenFilter::createBSRRC(31, -0.6, 0.2, 1,
        0.3, ctaps, true); }), "createBSRRC complex cutoff1 < -fs/2");
    for(double beta : {-0.1, 1.1})
    {
      chk.require(throwsLogic([&]{ GenFilter::createLSRRC(31, 0.2, 1, beta,
          taps); }), fmt("createLSRRC beta %g", beta));
      chk.require(throwsLogic([&]{ GenFilter::createBSRRC(31, 0.1, 0.2, 1,
          beta, taps); }), fmt("createBSRRC beta %g", beta));
      chk.require(throwsLogic([&]{ GenFilter::createBSRRC(31, 0.1, 0.2, 1,
          beta, ctaps, false); }), fmt("createBSRRC complex beta %g", beta));
      chk.require(throwsLogic([&]{ GenFilter::createHSRRC(31, 0.2, 1, beta,
          ctaps); }), fmt("createHSRRC complex beta %g", beta));
    }
    chk.done();
  }
}

//==============================================================================
// Interpolation filter tests
//==============================================================================
static const int INTERP_LENS[] = {2, 3, 4, 5, 7, 8, 15, 16, 31, 32, 33, 64};
static const double INTERP_PHASES[] = {-1, -0.99, -0.75, -0.5000001, -0.5,
    -0.4999999, -0.25, -1e-9, 0, 1e-9, 0.25, 0.4999999, 0.5, 0.75, 0.999999,
    1};

// test signal for the interpolation tests: a sum of tones (real) or complex
// exponentials at the given frequencies, evaluated at time t samples
struct ToneSum
{
  std::vector<double> freqs;   // cycles per sample
  std::vector<double> amps;
  std::vector<double> phases;  // radians
  bool cplx;

  std::complex<double> at(double t) const
  {
    std::complex<double> sum = 0;
    for(size_t k=0; k<freqs.size(); ++k)
    {
      const double ph = 2*M_PI*freqs[k]*t + phases[k];
      sum += amps[k]*(cplx ? std::complex<double>(cos(ph), sin(ph))
          : std::complex<double>(cos(ph), 0));
    }
    return sum;
  }
};

// interpolates sig at k + phase with reversed taps from a filter whose
// sample delay is delay, using the documented index d = k-(taps-1-delay)
//    sig = test signal (sampled at integers)
//    taps = reversed filter taps (one copy of each)
//    delay = sample delay the filter function returned
//    sample = integer sample index k
template <typename T>
static std::complex<double> interpolate(const ToneSum& sig,
    const std::vector<T>& taps, int delay, int sample)
{
  const int len = int(taps.size());
  const int start = sample - (len-1-delay);
  std::complex<double> sum = 0;
  for(int j=0; j<len; ++j)
  {
    sum += sig.at(start+j)*std::complex<double>(std::real(taps[j]),
        std::imag(taps[j]));
  }
  return sum;
}

static void testInterp()
{
  printf("\ncreateInterpFilt / createInterpBPF / createInterpSRRC\n");
  {
    // the returned delay and the taps in all 4 layouts
    Check chk("createInterpFilt", TAP_TOL);
    Check dly("createInterpFilt delay", 0);
    for(WinType win : ALL_WINDOWS)
    {
      for(int len : INTERP_LENS)
      {
        for(double bw : {1.0, 0.9, 0.5})
        {
          for(double phase : INTERP_PHASES)
          {
            const std::vector<ldbl> ref = interpRef(len, phase, bw, win);
            for(int lay=0; lay<4; ++lay)
            {
              const bool reverse = lay & 1, repeat = lay & 2;
              std::vector<float> taps;
              const int delay = GenFilter::createInterpFilt(len, phase, bw,
                  win, reverse, repeat, taps);
              const std::string desc = fmt("%s len %d bw %g phase %.9g "
                  "reverse %d repeat %d", GenFilter::win2str(win).c_str(),
                  len, bw, phase, int(reverse), int(repeat));
              chk.compare(desc, taps, layout(ref, reverse, repeat));
              const int want = interpDelayRef(len, phase);
              dly.require(delay == want, fmt("%s: delay %d, expected %d",
                  desc.c_str(), delay, want));
            }
          }
        }
      }
    }
    chk.done();
    dly.done();
  }
  {
    // interpolating tones up to 0.2 cycles per sample at k+phase with the
    // documented index.  bw = 1 at an integer phase gives a unit impulse, so
    // those samples must come out exactly.
    Check chk("createInterpFilt interpolation", 0);
    const ToneSum sig = {{0.031, 0.117, 0.2}, {0.5, 0.3, 0.2},
        {0.4, -1.3, 2.2}, false};
    double worst = 0;
    for(WinType win : {GenFilter::BH74, GenFilter::BH92})
    {
      for(int len : {32, 33, 64})
      {
        for(double phase : INTERP_PHASES)
        {
          std::vector<float> taps;
          const int delay = GenFilter::createInterpFilt(len, phase, 1.0, win,
              true, false, taps);
          for(int sample : {100, 101, 137})
          {
            const double got = interpolate(sig, taps, delay, sample).real();
            const double want = sig.at(sample + phase).real();
            const bool whole = (phase == floor(phase));
            const double err = fabs(got-want);
            worst = std::max(worst, err);
            chk.require(whole ? (got == sig.at(sample+phase).real())
                : (err <= 2e-3), fmt("%s len %d phase %.9g sample %d: %.9g, "
                "expected %.9g", GenFilter::win2str(win).c_str(), len, phase,
                sample, got, want));
          }
        }
      }
    }
    chk.done(fmt("worst %.2e", worst));
  }
  {
    // real: the lowpass interpolation filter at bw = (c2-c1)*sampInterval times
    // 2*cos(2*pi*fc*t), all 4 layouts; complex: e^(j*2*pi*fc*t) single
    // sided, the real taps double sided, plain and reversed
    Check chk("createInterpBPF", TAP_TOL);
    Check one("createInterpBPF complex single", TAP_TOL);
    Check two("createInterpBPF complex double", TAP_TOL);
    Check dly("createInterpBPF delay", 0);
    struct Band { double fs, cutoff1, cutoff2; };
    const Band bands[] = {{1, 0.1, 0.3}, {1, 0, 0.5}, {1, 0.25, 0.45},
        {48000, 3000, 9000}, {1e6, -2e5, 1e5}, {1, -0.5, -0.1}};
    for(const Band& band : bands)
    {
      for(WinType win : ALL_WINDOWS)
      {
        for(int len : INTERP_LENS)
        {
          for(double phase : INTERP_PHASES)
          {
            const double sampInterval = 1/band.fs;
            const ldbl center = (ldbl(band.cutoff1) + band.cutoff2)/2;
            const std::vector<ldbl> lowpass = interpRef(len, phase,
                (ldbl(band.cutoff2) - band.cutoff1)*sampInterval, win);
            // modulation at the taps' interpolation times
            std::vector<ldbl> realRef(len);
            std::vector<cldbl> cpxRef(len);
            for(int i=0; i<len; ++i)
            {
              const ldbl ph = 2*PI_L*center*sampInterval*interpTime(i, len,
                  phase);
              realRef[i] = 2*cosl(ph)*lowpass[i];
              cpxRef[i] = cldbl(cosl(ph), sinl(ph))*lowpass[i];
            }
            const int want = interpDelayRef(len, phase);
            const std::string base = fmt("fs %g %g-%g %s len %d phase %.9g",
                band.fs, band.cutoff1, band.cutoff2,
                GenFilter::win2str(win).c_str(), len, phase);
            for(int lay=0; lay<4; ++lay)
            {
              const bool reverse = lay & 1, repeat = lay & 2;
              const std::string desc = base + fmt(" reverse %d repeat %d",
                  int(reverse), int(repeat));
              if(band.cutoff1 >= 0)
              {
                std::vector<float> taps;
                const int delay = GenFilter::createInterpBPF(len, phase,
                    band.cutoff1, band.cutoff2, sampInterval, win, reverse,
                    repeat, taps);
                chk.compare(desc, taps, layout(realRef, reverse, repeat));
                dly.require(delay == want, fmt("%s: delay %d, expected %d",
                    desc.c_str(), delay, want));
              }
              if(repeat) continue;   // no repeat layout for complex taps
              std::vector<std::complex<float> > ctaps;
              const int delay = GenFilter::createInterpBPF(len, phase,
                  band.cutoff1, band.cutoff2, sampInterval, win, reverse, ctaps,
                  true);
              one.compare(desc, ctaps, layout(cpxRef, reverse, false));
              GenFilter::createInterpBPF(len, phase, band.cutoff1,
                  band.cutoff2, sampInterval, win, reverse, ctaps, false);
              two.compare(desc, ctaps, layout(toComplex(realRef), reverse,
                  false));
              dly.require(delay == want, fmt("%s complex: delay %d, "
                  "expected %d", desc.c_str(), delay, want));
            }
          }
        }
      }
    }
    chk.done();
    one.done();
    two.done();
    dly.done();
  }
  {
    // interpolating a real tone in the band (real filter) and complex tones
    // across the band (single sided complex filter), band 0.1 to 0.3 cycles
    // per sample
    Check chk("createInterpBPF interpolation", 0);
    const ToneSum real = {{0.17, 0.2, 0.23}, {0.5, 0.3, 0.2},
        {0.4, -1.3, 2.2}, false};
    const ToneSum cpx = {{0.17, 0.195, 0.23}, {0.5, 0.3, 0.2},
        {0.4, -1.3, 2.2}, true};
    double worst = 0;
    for(int len : {64, 65})
    {
      for(double phase : INTERP_PHASES)
      {
        std::vector<float> taps;
        std::vector<std::complex<float> > ctaps;
        const int delay = GenFilter::createInterpBPF(len, phase, 0.1, 0.3,
            1.0, GenFilter::BH92, true, false, taps);
        const int cdelay = GenFilter::createInterpBPF(len, phase, 0.1, 0.3,
            1.0, GenFilter::BH92, true, ctaps, true);
        for(int sample : {100, 101, 137})
        {
          const double err = std::abs(interpolate(real, taps, delay, sample)
              - real.at(sample + phase));
          const double cplxErr = std::abs(interpolate(cpx, ctaps, cdelay,
              sample) - cpx.at(sample + phase));
          worst = std::max(worst, std::max(err, cplxErr));
          chk.require(err <= 2e-3 && cplxErr <= 2e-3, fmt("len %d phase %.9g "
              "sample %d: error %.2e real, %.2e complex", len, phase, sample,
              err, cplxErr));
        }
      }
    }
    chk.done(fmt("worst %.2e", worst));
  }
  {
    // the SRRC pulse at t*bw, all 4 layouts (with bw = 1/7 and beta = 0.35,
    // t*bw lands a rounding error away from the closed form's 0/0 at
    // 1/(4*beta))
    Check chk("createInterpSRRC", TAP_TOL);
    Check dly("createInterpSRRC delay", 0);
    for(int len : INTERP_LENS)
    {
      for(double bw : {1.0, 0.5, 0.25, 0.2, 1/7.0})
      {
        for(double beta : {0.0, 0.125, 0.25, 0.35, 0.5, 1.0})
        {
          for(double phase : INTERP_PHASES)
          {
            std::vector<ldbl> ref(len);
            for(int i=0; i<len; ++i)
            {
              ref[i] = srrcRef(interpTime(i, len, phase)*bw, beta);
            }
            for(int lay=0; lay<4; ++lay)
            {
              const bool reverse = lay & 1, repeat = lay & 2;
              std::vector<float> taps;
              const int delay = GenFilter::createInterpSRRC(len, phase, bw,
                  beta, reverse, repeat, taps);
              const std::string desc = fmt("len %d bw %g beta %g phase %.9g "
                  "reverse %d repeat %d", len, bw, beta, phase, int(reverse),
                  int(repeat));
              chk.compare(desc, taps, layout(ref, reverse, repeat));
              const int want = interpDelayRef(len, phase);
              dly.require(delay == want, fmt("%s: delay %d, expected %d",
                  desc.c_str(), delay, want));
            }
          }
        }
      }
    }
    chk.done();
    dly.done();
  }
  {
    // a rolloff outside 0 to 1 is clamped to it, with a warning on cerr
    Check chk("createInterpSRRC rolloff clamp", 0);
    const double clamp[][2] = {{-0.5, 0.0}, {1.5, 1.0}};
    for(const auto& pair : clamp)
    {
      std::vector<float> taps, want;
      std::ostringstream warning;
      std::streambuf* saved = std::cerr.rdbuf(warning.rdbuf());
      GenFilter::createInterpSRRC(16, 0.3, 0.5, pair[0], true, false, taps);
      std::cerr.rdbuf(saved);
      GenFilter::createInterpSRRC(16, 0.3, 0.5, pair[1], true, false, want);
      chk.require(taps == want, fmt("beta %g: taps differ from beta %g",
          pair[0], pair[1]));
      chk.require(warning.str().find("WARNING") != std::string::npos,
          fmt("beta %g: no warning on cerr", pair[0]));
    }
    chk.done();
  }
  {
    // fewer than 2 taps or bad cutoffs must throw std::logic_error before
    // anything is allocated
    Check chk("interpolation errors", 0);
    std::vector<float> taps;
    std::vector<std::complex<float> > ctaps;
    for(int len : {1, 0, -5})
    {
      chk.require(throwsLogic([&]{ GenFilter::createInterpFilt(len, 0.3, 1.0,
          GenFilter::HANN, false, false, taps); }),
          fmt("createInterpFilt len %d", len));
      chk.require(throwsLogic([&]{ GenFilter::createInterpSRRC(len, 0.3, 1.0,
          0.3, false, false, taps); }), fmt("createInterpSRRC len %d", len));
      chk.require(throwsLogic([&]{ GenFilter::createInterpBPF(len, 0.3, 0.1,
          0.2, 1.0, GenFilter::HANN, false, false, taps); }),
          fmt("createInterpBPF len %d", len));
    }
    const double badReal[][2] = {{0.2, 0.2}, {0.3, 0.2}, {-0.1, 0.2},
        {0.1, 0.6}};
    for(const auto& cut : badReal)
    {
      chk.require(throwsLogic([&]{ GenFilter::createInterpBPF(16, 0.3, cut[0],
          cut[1], 1.0, GenFilter::HANN, false, false, taps); }),
          fmt("createInterpBPF %g-%g", cut[0], cut[1]));
    }
    const double badCpx[][2] = {{0.2, 0.2}, {0.3, 0.2}, {-0.6, 0.2},
        {0.1, 0.6}};
    for(const auto& cut : badCpx)
    {
      chk.require(throwsLogic([&]{ GenFilter::createInterpBPF(16, 0.3, cut[0],
          cut[1], 1.0, GenFilter::HANN, false, ctaps, true); }),
          fmt("createInterpBPF complex %g-%g", cut[0], cut[1]));
    }
    chk.done();
  }
}

int main()
{
  printf("======================================================================\n");
  printf("GenFilter unit test (genfilter.h)\n");
  printf("======================================================================\n");

  testWindows();
  testSincFilters();
  testSrrc();
  testInterp();

  printf("\n======================================================================\n");
  printf("%d tests, %d passed, %d FAILED\n", gTests, gTests-gFailed, gFailed);
  printf("======================================================================\n");
  return gFailed ? 1 : 0;
}
