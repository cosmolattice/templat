
/* This file is part of TempLat, available at https://cosmolattice.github.io/templat .
   Copyright 2021-2026 The TempLat authors, see AUTHORS.md.
   Released under the MIT license, see LICENSE.md. */

// File info: Main contributor(s): Jorge Baeza-Ballesteros, Year: 2026
#include "TempLat/parallel/mpi/comm/exchange/mpigather.h"
#include "TempLat/util/tdd/tdd.h"

namespace TempLat
{

  struct MPIGatherTester {
    static void Test(TDDAssertion &tdd);
  };

  void MPIGatherTester::Test(TDDAssertion &tdd)
  {

#ifdef HAVE_MPI

    MPIGather me(MPI_COMM_WORLD);

    int commSize, commRank;

    MPI_Comm_size(MPI_COMM_WORLD, &commSize);
    MPI_Comm_rank(MPI_COMM_WORLD, &commRank);

    std::vector<int> sentVec(commRank, commRank);
    auto gatheredVec = me.gatherv(sentVec);

    if (commRank == 0) {
      int sum = 0;
      for (const auto &value : gatheredVec)
        sum += value;
      tdd.verify(sum == commSize * (commSize - 1) * (2 * commSize - 1) / 6);
    } else {
      tdd.verify(gatheredVec.empty());
    }

#else

    tdd.verify(true);

#endif
  }

} // namespace TempLat

namespace
{
  TempLat::TDDContainer<TempLat::MPIGatherTester> test;
}
