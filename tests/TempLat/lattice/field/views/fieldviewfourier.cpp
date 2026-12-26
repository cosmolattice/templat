
/* This file is part of TempLat, available at https://cosmolattice.github.io/templat .
   Copyright 2021-2026 The TempLat authors, see AUTHORS.md.
   Released under the MIT license, see LICENSE.md. */

// File info: Main contributor(s): Wessel Valkenburg, Year: 2019
#include "TempLat/lattice/field/views/fieldviewfourier.h"
#include "TempLat/util/tdd/tdd.h"
#include "TempLat/lattice/field/field.h"
#include "TempLat/util/ndloop.h"

namespace TempLat
{

  template <typename T, size_t NDim> struct FourierViewTester {
    static void Test(TDDAssertion &tdd);
  };

  template <typename T, size_t NDim> inline void FourierViewTester<T, NDim>::Test(TDDAssertion &tdd)
  {
    const device::Idx nGrid = 16, nGhost = 1;

    auto toolBox = MemoryToolBox<NDim>::makeShared(nGrid, nGhost);
    toolBox->setVerbose();

    Field<T, NDim> a("a", toolBox);
    Field<T, NDim> x("x", toolBox);

    constexpr T value = 100. * nGrid * NDim * nGhost;

    a.inFourierSpace() = value;
    x.inFourierSpace() = value;

    // get host views
    auto a_host = a.inFourierSpace().getLocalNDHostView();
    auto x_host = x.inFourierSpace().getLocalNDHostView();

    bool same = true;
    NDLoop<NDim>(a_host, [&](const auto &...idx) { same = same && AlmostEqual(a_host(idx...), x_host(idx...)); });
    tdd.verify(same);

    // setZeroMode writes on the device. A host view taken earlier must neither hide the new value from the next
    // host read, nor bring the old value back when it is pushed. On CPU the host mirror normally aliases the device
    // memory, so there this only bites when compiled with -DTEMPLAT_SEPARATE_HOST_MIRROR.
    {
      const auto &layout = toolBox->mLayouts.getFourierSpaceLayout();
      device::IdxArray<NDim> origin{{}};
      device::IdxArray<NDim> pos{{}};
      const bool owned = device::apply(
          [&](const auto &...idx) { return layout.putMemoryIndexFromSpatialLocationInto(pos, idx...); }, origin);
      const auto zeroModeIs = [&](const T expected) {
        if (!owned) return true;
        auto host = a.inFourierSpace().getLocalNDHostView();
        return device::apply(
            [&](const auto &...idx) {
              return AlmostEqual(host(idx...).real(), expected) && AlmostEqual(host(idx...).imag(), T(0));
            },
            pos);
      };

      a.inFourierSpace() = value;
      tdd.verify(zeroModeIs(value)); // brings the host mirror up to date
      a.inFourierSpace().setZeroMode(complex<T>(2 * value, 0));
      tdd.verify(zeroModeIs(2 * value));

      a.inFourierSpace().setZeroMode(complex<T>(3 * value, 0));
      a.inFourierSpace().getLocalNDHostView();
      a.getMemoryManager()->pushHostView();
      a.getMemoryManager()->flagHostMirrorOutdated(); // force a fresh copy of the device value
      tdd.verify(zeroModeIs(3 * value));
    }

    // The same through an FFT: backends that work on the host (FFTW) start from the host mirror.
    const auto constantIs = [&](Field<T, NDim> &f, const T expected) {
      auto host = f.getLocalNDHostView();
      bool allEqual = true;
      NDLoop<NDim>(host,
                   [&](const auto &...idx) { allEqual = allEqual && std::abs(host(idx...) - expected) < T(1e-4); });
      return allEqual;
    };
    {
      Field<T, NDim> c("c", toolBox);
      c = T(3);
      c.inFourierSpace().getLocalNDHostView();
      c.inFourierSpace().setZeroMode(complex<T>(0, 0));
      c.getMemoryManager()->confirmConfigSpace();
      tdd.verify(constantIs(c, T(0)));
    }

    // A Fourier view that was stored before the field went back to configuration space.
    {
      Field<T, NDim> c("c", toolBox);
      auto &ck = c.inFourierSpace();
      c = T(3);
      ck.setZeroMode(complex<T>(0, 0));
      c.getMemoryManager()->confirmConfigSpace();
      tdd.verify(constantIs(c, T(0)));
    }

    /*device::Idx nGrid = 256, nGhost = 2;

    auto toolBox = MemoryToolBox::makeShared(3, nGrid, nGhost);

    toolBox->setVerbose();

    FieldChainFinal<T> phiBase("phi", toolBox);
    FieldViewFourier<T> phi(phiBase);*/

    /*std::atomic<bool> lastDimPositiveDefinite(true);

    WaveNumber k;

    phi.iterate( [&](IterationCoordinates &pIterCoords) {
        bool localSuccess = pIterCoords[2] >= 0;*/
    /* atomically put the new value in place, but if we had success, it is important
      that we don't overwrite another thread's failure. */
    /*bool expected = true;
    lastDimPositiveDefinite.compare_exchange_weak(expected, localSuccess);
    //        say << offset << " localSuccess: " << localSuccess << " pIterCoords[2]: " << pIterCoords[2] << "\n";
    return localSuccess;
    });

    tdd.verify(lastDimPositiveDefinite == true);*/
  }

} // namespace TempLat

namespace
{
  // 1D MemoryToolBox is rejected at compile time in MPI builds (see memorytoolbox.h static_assert).
#ifndef HAVE_MPI
  TempLat::TDDContainer<TempLat::FourierViewTester<double, 1>> test1;
#endif
  TempLat::TDDContainer<TempLat::FourierViewTester<double, 2>> test2;
  TempLat::TDDContainer<TempLat::FourierViewTester<double, 3>> test3;
  TempLat::TDDContainer<TempLat::FourierViewTester<double, 4>> test4;

#ifdef HAVE_FFTFLOAT
#ifndef HAVE_MPI
  TempLat::TDDContainer<TempLat::FourierViewTester<float, 1>> test1f;
#endif
  TempLat::TDDContainer<TempLat::FourierViewTester<float, 2>> test2f;
  TempLat::TDDContainer<TempLat::FourierViewTester<float, 3>> test3f;
  TempLat::TDDContainer<TempLat::FourierViewTester<float, 4>> test4f;
#endif
} // namespace
