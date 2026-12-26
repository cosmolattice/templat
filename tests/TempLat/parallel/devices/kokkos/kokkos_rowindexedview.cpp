/* This file is part of TempLat, available at https://cosmolattice.github.io/templat .
   Copyright 2021-2026 The TempLat authors, see AUTHORS.md.
   Released under the MIT license, see LICENSE.md. */

// File info: Main contributor(s): Adrien Florio, Year: 2026

#include "TempLat/parallel/devices/kokkos/kokkos_rowindexedview.h"
#include "TempLat/lattice/algebra/operators/operators.h"
#include "TempLat/lattice/field/field.h"
#include "TempLat/parallel/device_iteration.h"
#include "TempLat/parallel/device_memory.h"
#include "TempLat/util/ndloop.h"
#include "TempLat/util/tdd/tdd.h"

#include <array>
#include <string>
#include <tuple>

namespace TempLat
{

  struct RowIndexedViewTester {
    static void Test(TDDAssertion &tdd);
  };

  // Not an unnamed namespace, and functions instead of lambdas around the kernels: nvcc requires both.
  namespace RowIndexedViewTests
  {
    template <typename T, size_t NDim> using View = device::memory::NDViewUnmanaged<T, NDim>;
    template <typename T, size_t NDim> using RowView = device_kokkos::memory::RowIndexedView<View<T, NDim>>;
    template <size_t NDim> using Sizes = std::array<uint64_t, NDim>;

    /** Views for address checks start at a made-up address: nothing accesses them, so they can have any size. */
    constexpr uintptr_t start = uintptr_t(1) << 20;

    /** @param rowLength the distance of two rows in sites, larger than the last extent if the rows are padded. */
    template <typename T, size_t NDim> RowView<T, NDim> makeRowView(const Sizes<NDim> &n, uint64_t rowLength)
    {
      Kokkos::LayoutRight layout = std::apply([](auto... e) { return Kokkos::LayoutRight(e...); }, n);
      if (rowLength != n[NDim - 1]) layout.stride = rowLength;
      return RowView<T, NDim>(View<T, NDim>(reinterpret_cast<T *>(start), layout));
    }

    template <typename Index, typename V, size_t NDim> uintptr_t addressAt(const V &view, const Sizes<NDim> &site)
    {
      return std::apply(
          [&](auto... i) { return reinterpret_cast<uintptr_t>(view.address(static_cast<Index>(i)...)); }, site);
    }

    /** Whether the addresses equal the ones computed in 64 bits, for the indices kernels use: Idx, and int for shifted
     *  reads. Every site if there are few, else the first and last sites and the middle of each direction. */
    template <typename T, size_t NDim> bool addressesAgree(const Sizes<NDim> &n, uint64_t rowLength = 0)
    {
      if (rowLength == 0) rowLength = n[NDim - 1];
      const auto view = makeRowView<T, NDim>(n, rowLength);
      auto agrees = [&](const Sizes<NDim> &site) {
        uint64_t offset = 0;
        for (size_t d = 0; d < NDim; ++d)
          offset = offset * (d + 1 < NDim ? n[d] : rowLength) + site[d];
        const uintptr_t expected = start + offset * sizeof(T);
        return addressAt<device::Idx>(view, site) == expected && addressAt<int>(view, site) == expected;
      };

      uint64_t total = 1;
      for (uint64_t e : n)
        total *= e;
      const bool all = total <= 100000;

      Sizes<NDim> nChoices, site;
      nChoices.fill(5);
      if (all) nChoices = n;
      uint64_t combinations = 1;
      for (uint64_t c : nChoices)
        combinations *= c;

      bool result = true;
      for (uint64_t c = 0; c < combinations; ++c) {
        uint64_t rest = c;
        for (size_t d = NDim; d-- > 0; rest /= nChoices[d]) {
          const uint64_t choice = rest % nChoices[d];
          const uint64_t some[5] = {0, std::min<uint64_t>(1, n[d] - 1), n[d] / 2, n[d] - std::min<uint64_t>(2, n[d]),
                                    n[d] - 1};
          site[d] = all ? choice : some[choice];
        }
        result = result && agrees(site);
      }
      return result;
    }

    /** The error message for these extents, empty if they are accepted. */
    template <typename T, size_t NDim> std::string errorFor(const Sizes<NDim> &n)
    {
      try {
        makeRowView<T, NDim>(n, n[NDim - 1]);
        return "";
      } catch (const device_kokkos::memory::RowIndexOverflow &e) {
        return e.what();
      }
    }

    inline bool contains(const std::string &message, const std::string &text)
    {
      return message.find(text) != std::string::npos;
    }
    inline bool recommendsTheFlag(const std::string &message)
    {
      return contains(message, "Reconfigure with -DTEMPLAT_64BIT_FIELD_INDEX=ON");
    }
    inline bool saysTheFlagDoesNotHelp(const std::string &message)
    {
      return contains(message, "-DTEMPLAT_64BIT_FIELD_INDEX=ON does not help") && !recommendsTheFlag(message);
    }

    /** A different number for every site of a lattice with extents up to 64. */
    template <typename... IDX> DEVICE_INLINE_FUNCTION int siteNumber(const IDX &...i)
    {
      int number = 0;
      ((number = 64 * number + static_cast<int>(i)), ...);
      return number;
    }

    template <typename T, size_t NDim> auto allocate(const Sizes<NDim> &n)
    {
      return std::apply([](auto... e) { return device::memory::NDView<T, NDim>("RowIndexedViewTest", e...); }, n);
    }

    /** Writes and reads memory through a RowIndexedView in kernels, in every build, and compares on the host. */
    template <typename T, size_t NDim> void testInKernel(TDDAssertion &tdd, const Sizes<NDim> &n)
    {
      auto memory = allocate<T, NDim>(n), copy = allocate<T, NDim>(n);
      const RowView<T, NDim> view{View<T, NDim>(memory)};

      device::IdxArray<NDim> first{}, end{};
      for (size_t d = 0; d < NDim; ++d)
        end[d] = n[d];
      device::iteration::foreach (
          "RowIndexedViewWrite", first, end, DEVICE_LAMBDA(const device::IdxArray<NDim> &idx) {
            device::apply([&](const auto &...i) { view(i...) = siteNumber(i...); }, idx);
          });
      device::iteration::foreach (
          "RowIndexedViewRead", first, end, DEVICE_LAMBDA(const device::IdxArray<NDim> &idx) {
            device::apply([&](const auto &...i) { copy(i...) = view(i...); }, idx);
          });

      auto memoryHost = device::memory::createMirrorView(memory);
      auto copyHost = device::memory::createMirrorView(copy);
      device::memory::copyDeviceToHost(memory, memoryHost.data());
      device::memory::copyDeviceToHost(copy, copyHost.data());
      bool written = true, read = true;
      NDLoop<NDim>(memoryHost, [&](const auto &...i) {
        written = written && memoryHost(i...) == siteNumber(i...);
        read = read && copyHost(i...) == siteNumber(i...);
      });
      tdd.verify(written);
      tdd.verify(read);
    }

    /** Kernels must reach the same site through a field as the host does through the Kokkos view. */
    template <typename T, size_t NDim> void testField(TDDAssertion &tdd, const device::IdxArray<NDim> &nGrid)
    {
      constexpr device::Idx nGhost = 1;
      auto toolBox = MemoryToolBox<NDim>::makeShared(nGrid, nGhost);
      Field<T, NDim> f("f", toolBox), twice("twice", toolBox);

      device::iteration::foreach (
          "RowIndexedViewField", f.getLayout(), DEVICE_LAMBDA(const device::IdxArray<NDim> &idx) {
            device::apply([&](const auto &...i) { f.getSet(i...) = siteNumber(i...); }, idx);
          });
      twice = 2 * f;

      const auto fHost = f.getLocalNDHostView();
      const auto twiceHost = twice.getLocalNDHostView();
      bool written = true, read = true;
      NDLoop<NDim>(fHost, [&](const auto &...i) {
        written = written && fHost(i...) == siteNumber(i + nGhost...);
        read = read && twiceHost(i...) == 2 * siteNumber(i + nGhost...);
      });
      tdd.verify(written);
      tdd.verify(read);
    }
  } // namespace RowIndexedViewTests

  void RowIndexedViewTester::Test(TDDAssertion &tdd)
  {
    using namespace RowIndexedViewTests;

    // Same size as the view: every kernel keeps the launch it has with the view.
    tdd.verify(sizeof(RowView<double, 2>) == sizeof(View<double, 2>));
    tdd.verify(sizeof(RowView<double, 3>) == sizeof(View<double, 3>));
    tdd.verify(sizeof(RowView<double, 4>) == sizeof(View<double, 4>));
    tdd.verify(sizeof(RowView<float, 5>) == sizeof(View<float, 5>));

    // Which builds use it
#if defined(KOKKOS_ENABLE_CUDA) && !defined(TEMPLAT_64BIT_FIELD_INDEX) && !defined(KOKKOS_ENABLE_DEBUG_BOUNDS_CHECK)
    tdd.verify(std::is_same_v<device::memory::FieldAccess<double, 3>, RowView<double, 3>>);
#else
    tdd.verify(std::is_same_v<device::memory::FieldAccess<double, 3>, View<double, 3>>);
#endif
    tdd.verify(std::is_same_v<device::memory::FieldAccess<double, 1>, View<double, 1>>);

    // Small lattices, every site, all extents different
    tdd.verify(addressesAgree<double, 2>({7, 11}));
    tdd.verify(addressesAgree<double, 3>({7, 11, 5}));
    tdd.verify(addressesAgree<float, 3>({7, 11, 5}));
    tdd.verify(addressesAgree<double, 4>({7, 3, 11, 5}));
    tdd.verify(addressesAgree<float, 5>({7, 3, 2, 11, 5}));

    // More than 2^32 sites, up to the limits: 2^32 rows, rows below 4 GiB
    tdd.verify(addressesAgree<double, 3>({2050, 2052, 2054}));
    tdd.verify(addressesAgree<float, 4>({300, 301, 302, 303}));
    tdd.verify(addressesAgree<double, 5>({100, 101, 102, 103, 104}));
    tdd.verify(addressesAgree<double, 2>({4294967296, 3}));
    tdd.verify(addressesAgree<double, 3>({65536, 65536, 66}));
    tdd.verify(addressesAgree<float, 3>({1, 4294967296, 3}));
    tdd.verify(addressesAgree<double, 2>({10, 536870911}));
    tdd.verify(addressesAgree<float, 2>({10, 1073741823}));

    // Padded rows, as Kokkos can allocate them
    tdd.verify(addressesAgree<double, 2>({130, 127}, 128));
    tdd.verify(addressesAgree<double, 3>({13, 7, 127}, 128));

    // Beyond the limits
    tdd.verify(recommendsTheFlag(errorFor<double, 3>({65536, 65537, 3})));
    tdd.verify(recommendsTheFlag(errorFor<float, 4>({4096, 4096, 257, 3})));
    tdd.verify(recommendsTheFlag(errorFor<double, 2>({10, 536870912})));
    tdd.verify(recommendsTheFlag(errorFor<float, 2>({10, 1073741824})));
    tdd.verify(recommendsTheFlag(errorFor<double, 2>({10, 1073741827}))); // the bytes per row are small modulo 2^32
    tdd.verify(recommendsTheFlag(errorFor<float, 2>({3, 2147483648})));
    tdd.verify(saysTheFlagDoesNotHelp(errorFor<float, 2>({3, 2147483649})));
    tdd.verify(saysTheFlagDoesNotHelp(errorFor<double, 2>({4294967297, 3})));
    tdd.verify(contains(errorFor<float, 3>({65538, 65538, 3}), "65538 x 65538 x 3 sites"));
    tdd.verify(errorFor<double, 3>({0, 5, 3}).empty());
    say << errorFor<float, 3>({65538, 65538, 3}) << "\n" << errorFor<double, 2>({4294967297, 3});

    testInKernel<double, 2>(tdd, {7, 11});
    testInKernel<double, 3>(tdd, {7, 11, 5});
    testInKernel<float, 3>(tdd, {7, 11, 5});
    testInKernel<double, 4>(tdd, {7, 3, 11, 5});
    testInKernel<double, 5>(tdd, {7, 3, 2, 11, 5});

    testField<double, 2>(tdd, {8, 16});
    testField<double, 3>(tdd, {8, 16, 32});
    testField<float, 3>(tdd, {8, 16, 32});
    testField<double, 4>(tdd, {8, 16, 32, 12});
  }

} // namespace TempLat

namespace
{
  TempLat::TDDContainer<TempLat::RowIndexedViewTester> test;
}
