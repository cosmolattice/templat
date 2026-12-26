#ifndef TEMPLAT_LATTICE_FIELD_VIEWS_FIELDVIEWCONFIG_H
#define TEMPLAT_LATTICE_FIELD_VIEWS_FIELDVIEWCONFIG_H

/* This file is part of TempLat, available at https://cosmolattice.github.io/templat .
   Copyright 2021-2026 The TempLat authors, see AUTHORS.md.
   Released under the MIT license, see LICENSE.md. */

// File info: Main contributor(s): Wessel Valkenburg, Franz R. Sattler, Year: 2025

#include "TempLat/lattice/algebra/helpers/confirmspace.h"
#include "TempLat/lattice/algebra/helpers/doeval.h"
#include "TempLat/lattice/algebra/helpers/ghostshunter.h"
#include "TempLat/lattice/field/abstractfield.h"
#include "TempLat/lattice/field/assignment/prepareassignment.h"
#include "TempLat/lattice/field/assignment/assignviews.h"
#include "TempLat/lattice/memory/memorylayouts/layoutstruct.h"

#include "TempLat/lattice/algebra/helpers/preget.h"
#include "TempLat/lattice/algebra/helpers/postget.h"

#include "TempLat/parallel/device.h"
#include "TempLat/parallel/device_memory.h"
#include "TempLat/parallel/device_iteration.h"

namespace TempLat
{
  MakeException(FieldViewConfigWrongSpaceConfirmation);
  MakeException(FieldViewConfigMissingToolBox);

  /** @brief A view on the field which, when interacted with, assures every time again that things are in
   *   configuration space, and possibly the ghost cells are updated when needed.
   *   The final Field class defaults to config space, which means it inherits from this class.
   *
   * Unit test: ctest -R test-fieldviewconfig
   **/
  template <typename T, size_t _NDim> class ConfigView : public AbstractField<T, _NDim>
  {
  public:
    // Put public methods here. These should change very little over time.
    static constexpr size_t NDim = _NDim;

    using AbstractField<T, NDim>::mManager;
    using AbstractField<T, NDim>::toolBox;

    ConfigView(std::string name, device::memory::host_ptr<MemoryToolBox<NDim>> pToolBox, LatticeParameters<T> pLatPar)
        : AbstractField<T, NDim>(name, pToolBox, pLatPar), mDisableFFTBlocking(false)
    {
      initFromToolBox(pToolBox);
    }

    /** @brief The Kokkos view of the field's memory, ghosts included. */
    auto getView() const
    {
      if constexpr (std::is_same_v<device::memory::FieldAccess<T, NDim>, device::memory::NDViewUnmanaged<T, NDim>>)
        return mAccess;
      else
        return mManager->getNDView(memorySizes);
    }

    /** @brief Assigns g. If g reads this field at neighbouring sites, a plane-by-plane sweep keeps those reads
     *  on the old values, see assignViews. */
    template <typename R> void assign(R &&g)
    {
      const GhostReach targetReach = onBeforeAssignment(g);
      assignViews("ConfigViewAssign", device::array<decltype(getView()), 1>{getView()}, g, mLayout, targetReach,
                  toolBox()->mSweepBuffer);

      mManager->setGhostsAreStale();
    }

    inline auto getLocalNDHostView() const { return mManager->getNDHostSubView(memorySizes, localSlicing); }
    inline auto getFullNDHostView() const { return mManager->getNDHostView(memorySizes); }
    inline auto getRawHostView() const { return mManager->getRawHostView(); }

    template <typename R> void operator=(R &&g) { this->assign(std::forward<R>(g)); }

    template <typename R> void operator+=(R &&g) { this->operator=(*this + g); }

    void operator=(const ConfigView<T, NDim> &other) { this->assign(other); }

    template <typename... IDX>
      requires IsVariadicNDIndex<NDim, IDX...>
    DEVICE_INLINE_FUNCTION T &getSet(IDX &&...idx) const
    {
      return mAccess(idx...);
    }

    inline void confirmSpace(const LayoutStruct<NDim> &newLayout, const SpaceStateType &spaceType) const
    {
      switch (spaceType) {
      case SpaceStateType::Fourier:
        if (!mDisableFFTBlocking)
          throw FieldViewConfigWrongSpaceConfirmation(
              "FieldViewConfig explicitly only can be used in configuration space. Do not transform to Fourier space "
              "in place. Or, if you know what you are doing and you are not doing multiple in-place FFT's on your "
              "integration data, you can call Field<T>::setDisableFFTBlocking() to disable this block, and enable "
              "going from configuration to Fourier space.");
        break;
      case SpaceStateType::Configuration:
      default:
        AbstractField<T, NDim>::confirmSpace(newLayout, spaceType);
        break;
      }
    }

    const auto &getLayout() const { return mLayout; }

    void updateGhosts() const { this->mManager->updateGhosts(); }

    std::string toString() const { return mManager->getName() + "(x)"; }

    /** @brief Disable the blocking of going from configuration space to fourier space.
     *  Used by PowerSpectrumBuilder, which uses newly allocate memory which is filled in configuration space,
     *  and then FFT'ed to fourier space.
     */
    void setDisableFFTBlocking() { mDisableFFTBlocking = true; }

    template <typename... IDX>
      requires IsVariadicNDIndex<NDim, IDX...>
    DEVICE_INLINE_FUNCTION auto eval(const IDX &...idx) const
    {
      return mAccess(idx...);
    }

    /** @brief Prepares the right-hand side g for evaluation, see prepareAssignment. */
    template <typename R> GhostReach onBeforeAssignment(R &&g)
    {
      MemoryManager<T, NDim> *target[] = {mManager.get()};
      return prepareAssignment<T, NDim>(g, target, mLayout);
    }

    std::string to_string() const { return mManager->getName() + "(x)"; }

  private:
    void initFromToolBox(device::memory::host_ptr<MemoryToolBox<NDim>> pToolBox)
    {
      if (pToolBox != nullptr)
        mLayout = pToolBox->mLayouts.getConfigSpaceLayout();
      else
        throw FieldViewConfigMissingToolBox("A FieldViewConfig must be constructed with a valid MemoryToolBox.");

      mManager->setGhostsAreStale();
      mManager->confirmConfigSpace(); // allocation happens here

      const auto localSizes = mLayout.getLocalSizes();
      const size_t nGhosts = mLayout.getNGhosts();

      memorySizes = mLayout.getSizesInMemory();
      for (size_t d = 0; d < NDim; ++d) {
        memorySizes[d] += nGhosts + nGhosts; // add padding to the local sizes
        localSlicing[d] = std::make_pair(nGhosts, nGhosts + localSizes[d]);
      }

      mAccess = device::memory::FieldAccess<T, NDim>(mManager->getNDView(memorySizes));
    }

    LayoutStruct<NDim> mLayout;

    // mAccess is the only member device kernels read. Expression nodes copy their operands by value, so every
    // further member enlarges every node; keep host-side state in the memory manager.
    device::memory::FieldAccess<T, NDim> mAccess;

    device::IdxArray<NDim> memorySizes;
    device::array<std::pair<device::Idx, device::Idx>, NDim> localSlicing;

    bool mDisableFFTBlocking;
  };
} // namespace TempLat

#endif
