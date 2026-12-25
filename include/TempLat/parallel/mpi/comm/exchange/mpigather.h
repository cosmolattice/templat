#ifndef TEMPLAT_PARALLEL_MPI_COMM_EXCHANGE_MPIGATHER_H
#define TEMPLAT_PARALLEL_MPI_COMM_EXCHANGE_MPIGATHER_H

/* This file is part of TempLat, available at https://cosmolattice.github.io/templat .
   Copyright 2021-2026 The TempLat authors, see AUTHORS.md.
   Released under the MIT license, see LICENSE.md. */

// File info: Main contributor(s): Wessel Valkenburg, Year: 2019
//                                 Jorge Baeza-BAllesteros, Year: 2021, 2026

#include <vector>
#include <array>

#include "TempLat/parallel/devices/kokkos/kokkos.h"
#include "TempLat/util/exception.h"
#include "TempLat/util/log/saycomplete.h"
#include "TempLat/parallel/mpi/mpitypeconstants.h"
#include "TempLat/parallel/device.h"

namespace TempLat
{
  MakeException(MPIGatherException);

  /** @brief A class which calls MPI_Allreduce, meaning that all
   *   processes submit their value and receive the combined value of
   *   all processes, given an operation to combine the values.
   *
   * Unit test: ctest -R test-mpigather
   **/
  class MPIGather
  {
  public:
    // Put public methods here. These should change very little over time.
    MPIGather(MPI_Comm comm) : mComm(comm) {}

    /** @brief Makes a copy of your value, applies the reduction
     *  in-place on the copied value, returns the resulting value.
     */
    template <typename T>
      requires requires { MPITypeSelect<T>(); }
    std::vector<T> gatherv(const std::vector<T> &sentVec)
    {
      std::vector<T> result;

#ifdef HAVE_MPI

      int commSize, commRank;
      const int root = 0;

      MPI_Comm_size(mComm, &commSize);
      MPI_Comm_rank(mComm, &commRank);

      if (sentVec.size() > INT_MAX)
        throw MPIGatherException("Vector too large for MPI_Gatherv");

      const int theSize = static_cast<int>(sentVec.size());

      std::vector<int> recvcounts(commSize);
      std::vector<int> displs(commSize);

      MPI_Gather(&theSize, 1, MPI_INT, recvcounts.data(), 1, MPI_INT, root, mComm);

      std::vector<T> alldata;

      if(commRank == root){
        int totalsize = 0;

        for(int i = 0; i < commSize; i++){
          displs[i] = totalsize;
          totalsize += recvcounts[i];
        }

        alldata.resize(totalsize);
      }

      MPI_Gatherv(sentVec.data(), theSize, MPITypeSelect<T>(), alldata.data(), recvcounts.data(), displs.data(), MPITypeSelect<T>(), root, mComm);

      if(commRank == root) result = std::move(alldata);

#else

      result = sentVec;

#endif

      return result;
    }

  private:
    /* Put all member variables and private methods here. These may change arbitrarily. */
    MPI_Comm mComm;

  };
} // namespace TempLat

#endif
