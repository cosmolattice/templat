#ifndef TEMPLAT_PARALLEL_KOKKOS_ROWINDEXEDVIEW_H
#define TEMPLAT_PARALLEL_KOKKOS_ROWINDEXEDVIEW_H

/* This file is part of TempLat, available at https://cosmolattice.github.io/templat .
   Copyright 2021-2026 The TempLat authors, see AUTHORS.md.
   Released under the MIT license, see LICENSE.md. */

// File info: Main contributor(s): Adrien Florio, Year: 2026

#include "TempLat/parallel/devices/kokkos/kokkos.h"
#include "TempLat/util/exception.h"

#include <cstdint>
#include <string>
#include <type_traits>

namespace TempLat::device_kokkos::memory
{
  MakeException(RowIndexOverflow);

  /** @brief Access to the memory of a Kokkos view with a cheaper address computation, for CUDA kernels.
   *
   * A row is the line of neighbouring sites along the last direction, the one that is contiguous in memory. The number
   * of the row is computed in 32 bits, the address in 64 bits. This limits a field to 2^32 rows, each smaller than
   * 4 GiB; the constructor throws beyond that. The number of sites is not limited. Indices must not be negative.
   * FieldAccess in kokkos_memory.h selects where this is used, benchmarks/PERFORMANCE.md, section 6, has the
   * measurements.
   *
   * View is the Kokkos view: LayoutRight, NDim >= 2.
   *
   * Unit test: ctest -R test-kokkos_rowindexedview
   */
  template <typename View> class RowIndexedView
  {
  public:
    using value_type = typename View::value_type;
    static constexpr size_t NDim = View::rank();
    static constexpr uint64_t maxRows = uint64_t(1) << 32;
    static constexpr uint64_t maxRowBytes = (uint64_t(1) << 32) - 1;

    RowIndexedView() = default;

    explicit RowIndexedView(const View &view) : mData(view.data())
    {
      static_assert(sizeof(RowIndexedView) == sizeof(View));

      const uint64_t rowBytes = uint64_t(view.stride(NDim - 2)) * sizeof(value_type);
      bool fits = rowBytes <= maxRowBytes;
      uint64_t rows = 1;
      for (size_t d = 0; d + 1 < NDim; ++d) {
        const uint64_t extent = view.extent(d);
        fits = fits && (rows == 0 || extent <= maxRows / rows);
        rows *= extent;
      }
      if (!fits) throw RowIndexOverflow(overflowMessage(view, rows, rowBytes));

      mRowBytes = static_cast<uint32_t>(rowBytes);
      for (size_t d = 1; d + 1 < NDim; ++d)
        mInnerExtents[d - 1] = static_cast<uint32_t>(view.extent(d));
    }

    /** @brief The value at a site. Aborts on a host that cannot access the memory, as the Kokkos view does. */
    template <typename... IDX> DEVICE_FORCEINLINE_FUNCTION value_type &operator()(const IDX &...idx) const
    {
      KOKKOS_IF_ON_HOST((if constexpr (!hostCanAccess)
                             Kokkos::abort("TempLat: a field in device memory was accessed on the host.");))
      return *address(idx...);
    }

    /** @brief The address of a site. Does not access the memory. */
    template <typename... IDX> DEVICE_FORCEINLINE_FUNCTION value_type *address(const IDX &...idx) const
    {
      static_assert(sizeof...(IDX) == NDim);
      const uint32_t i[NDim] = {static_cast<uint32_t>(idx)...};
      uint32_t row = i[0];
      for (size_t d = 1; d + 1 < NDim; ++d)
        row = row * mInnerExtents[d - 1] + i[d];
      return &at(mData, mRowBytes, row, i[NDim - 1]);
    }

  private:
    // Must stay a static function with arguments by value. With it nvcc computes (data + k * sizeof(value_type)) +
    // row * rowBytes, the form that was timed. Written out in address(), also as two separate additions, nvcc adds the
    // two products first: one more 64-bit addition per field read, and 255 instead of 46 registers in the SU(2) kick in
    // 2D. After any change here compare the machine code of some kernels with that of the version before
    // (cuobjdump -sass), and time them if it differs.
    DEVICE_FORCEINLINE_FUNCTION static value_type &at(value_type *data, uint32_t rowBytes, uint32_t row, uint32_t k)
    {
      return *reinterpret_cast<value_type *>(reinterpret_cast<char *>(data) + uint64_t(k) * sizeof(value_type) +
                                             uint64_t(row) * rowBytes);
    }

    static std::string overflowMessage(const View &view, uint64_t rows, uint64_t rowBytes)
    {
      std::string extents;
      bool flagHelps = true; // shifted reads compute the index of a direction in int
      for (size_t d = 0; d < NDim; ++d) {
        extents += (d > 0 ? " x " : "") + std::to_string(view.extent(d));
        flagHelps = flagHelps && view.extent(d) <= uint64_t(1) << 31;
      }
      const std::string advice =
          flagHelps ? "Reconfigure with -DTEMPLAT_64BIT_FIELD_INDEX=ON to use 64-bit indices instead. Most kernels are "
                      "slower with them, and they have limits too, see the CUDA section of the README. "
                    : "-DTEMPLAT_64BIT_FIELD_INDEX=ON does not help here: it allows at most 2^31 sites per direction. "
                      "Use more GPUs or a lattice of another shape. ";
      return "This lattice is too large for the 32-bit row index of TempLat's CUDA kernels. " + advice +
             "On this GPU a field has " + extents + " sites, ghosts included: " + std::to_string(rows) +
             " rows (at most 2^32) of " + std::to_string(rowBytes) + " bytes (less than 2^32).";
    }

    static_assert(NDim >= 2 && std::is_same_v<typename View::array_layout, Kokkos::LayoutRight>);
    static constexpr bool hostCanAccess =
        Kokkos::SpaceAccessibility<Kokkos::DefaultHostExecutionSpace, typename View::memory_space>::accessible;
    static constexpr size_t nInner = NDim > 2 ? NDim - 2 : 1;

    value_type *mData = nullptr;
    uint32_t mRowBytes = 0;
    uint32_t mInnerExtents[nInner] = {}; // of the directions 1 to NDim - 2

    // Fills up to the size of the view: how Kokkos launches a CUDA kernel, and so how nvcc compiles it, depends on the
    // size of the functor. Every kernel keeps the launch it has with 64-bit indices.
    static constexpr size_t usedWords = 1 + (1 + nInner + 1) / 2;
    static_assert(sizeof(View) > usedWords * sizeof(uint64_t));
    uint64_t mPadding[sizeof(View) / sizeof(uint64_t) - usedWords] = {};
  };
} // namespace TempLat::device_kokkos::memory

#endif
