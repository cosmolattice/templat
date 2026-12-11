
/* This file is part of TempLat, available at https://cosmolattice.github.io/templat .
   Copyright 2021-2026 The TempLat authors, see AUTHORS.md.
   Released under the MIT license, see LICENSE.md. */

// File info: Main contributor(s): Adrien Florio, Year: 2020
#ifdef HAVE_HDF5
#include "TempLat/lattice/IO/HDF5/filesaverhdf5.h"
#include "TempLat/lattice/IO/HDF5/fileloaderhdf5.h"
#include "TempLat/util/tdd/tdd.h"
#include "TempLat/lattice/field/field.h"
#include "TempLat/lattice/algebra/coordinates/spatialcoordinate.h"
#include "TempLat/lattice/algebra/operators/operators.h"
#include <filesystem>
#include <cstdio>
#include <sstream>

namespace TempLat
{

  struct FileSaverHDF5Tester {
    static void Test(TDDAssertion &tdd);
  };

  namespace
  {
    int commRank()
    {
#ifdef HAVE_MPI
      int rank = 0;
      MPI_Comm_rank(MPI_COMM_WORLD, &rank);
      return rank;
#else
      return 0;
#endif
    }

    int commSize()
    {
#ifdef HAVE_MPI
      int size = 1;
      MPI_Comm_size(MPI_COMM_WORLD, &size);
      return size;
#else
      return 1;
#endif
    }

    void barrierAll()
    {
#ifdef HAVE_MPI
      MPI_Barrier(MPI_COMM_WORLD);
#endif
    }

    /** @brief Logical AND of `ok` over every rank, so that every rank verifies the same verdict. */
    bool allRanks(bool ok)
    {
#ifdef HAVE_MPI
      int mine = ok ? 1 : 0, all = 0;
      MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      return all == 1;
#else
      return ok;
#endif
    }

    std::vector<double> readWholeDouble(const std::string &file, const std::string &name, std::vector<hsize_t> &dims)
    {
      hid_t f = H5Fopen(file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
      hid_t d = H5Dopen2(f, name.c_str(), H5P_DEFAULT);
      hid_t sp = H5Dget_space(d);
      dims.resize(H5Sget_simple_extent_ndims(sp));
      H5Sget_simple_extent_dims(sp, dims.data(), nullptr);
      size_t total = 1;
      for (auto n : dims)
        total *= n;
      std::vector<double> data(total);
      H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data());
      H5Sclose(sp);
      H5Dclose(d);
      H5Fclose(f);
      return data;
    }
  } // namespace

  void FileSaverHDF5Tester::Test(TDDAssertion &tdd)
  {
    // Test 1: basic save/load of field and scalar.
    // The file is FILE_saver.h5, not FILE.h5: ctest runs every test in the same working
    // directory, so sharing a name with hdf5tester.cpp made the two race under ctest -j.
    {
      FileSaverHDF5 fs;

      const device::Idx nGrid = 16, nGhost = 1;
      auto toolBox = MemoryToolBox<3>::makeShared(nGrid, nGhost);

      Field<double, 3> phi("phi", toolBox);
      phi = 42.0;

      fs.create("./FILE_saver.h5");
      fs.save(phi);
      fs.save(0.45, "aDot");
      fs.close();

      std::filesystem::path filePath("./FILE_saver.h5");
      tdd.verify(std::filesystem::exists(filePath));
      tdd.verify(std::filesystem::file_size(filePath) > 0);

      std::string h5dumpOutput;
      {
        std::array<char, 128> buffer;
        std::string command = "h5dump ./FILE_saver.h5 2>&1";
        std::shared_ptr<FILE> pipe(popen(command.c_str(), "r"), pclose);

        while (fgets(buffer.data(), buffer.size(), pipe.get()) != nullptr) {
          h5dumpOutput += buffer.data();
        }
      }

      tdd.verify(h5dumpOutput.find("phi") != std::string::npos);
      tdd.verify(h5dumpOutput.find("aDot") != std::string::npos);
      tdd.verify(h5dumpOutput.find("42") != std::string::npos);
    }

    const std::string testFile = "test_rng_binary.h5";

    // Test 2: Binary RNG state round-trip (uniform-format: 313 uint64_t values)
    {
      // Build a synthetic state string mimicking master's RandomUniform format:
      // 313 space-separated uint64_t values
      std::ostringstream oss;
      for (int i = 0; i < 313; ++i) {
        if (i > 0) oss << " ";
        oss << static_cast<uint64_t>(i * 12345 + 67890);
      }
      std::string originalState = oss.str();

      FileSaverHDF5 saver;
      saver.create(testFile);
      saver.saveRNGStateBinary(originalState, "rng_uniform");
      saver.close();

      FileLoaderHDF5 loader;
      loader.open(testFile);
      std::string loadedState;
      loader.loadRNGStateBinary(loadedState, "rng_uniform", 0);
      loader.close();

      tdd.verify(originalState == loadedState, "Uniform-format binary round-trip preserves exact state string");

      std::remove(testFile.c_str());
    }

    // Test 3: Binary RNG state round-trip (gaussian-format: 316 uint64_t values with cache)
    {
      // Build synthetic state: first line = 313 values, second line = counter hasCache cachedValue
      std::ostringstream oss;
      for (int i = 0; i < 313; ++i) {
        if (i > 0) oss << " ";
        oss << static_cast<uint64_t>(i * 54321 + 11111);
      }
      oss << "\n";
      // gaussianCounter=42, hasCache=1, cachedValue=3.14159
      oss << "42 1 3.14159";
      std::string originalState = oss.str();

      FileSaverHDF5 saver;
      saver.create(testFile);
      saver.saveRNGStateBinary(originalState, "rng_gaussian");
      saver.close();

      FileLoaderHDF5 loader;
      loader.open(testFile);
      std::string loadedState;
      loader.loadRNGStateBinary(loadedState, "rng_gaussian", 0);
      loader.close();

      // The round-trip may not be exact for the double due to precision,
      // but the uint64_t values should match. Verify the first line matches.
      std::istringstream issOrig(originalState);
      std::istringstream issLoaded(loadedState);
      std::string origLine, loadedLine;
      std::getline(issOrig, origLine);
      std::getline(issLoaded, loadedLine);
      tdd.verify(origLine == loadedLine, "Gaussian-format binary round-trip preserves uniform state line");

      std::remove(testFile.c_str());
    }

    // Test 4: sparse limits that describe no dataset are rejected before one is created.
    {
      const device::Idx nGrid = 16, nGhost = 1;
      auto toolBox = MemoryToolBox<3>::makeShared(nGrid, nGhost);
      Field<double, 3> phi("phi", toolBox);
      phi = 1.0;

      // up beyond the lattice. The rod branch this replaced read (up - down) elements starting at
      // the first owned point, i.e. through the ghost cells and out of the allocation, and wrote
      // whatever it found; silent corruption becomes a message.
      {
        FileSaverHDF5 fs;
        fs.setLimits(std::vector<device::Idx>{0, 0, 0}, std::vector<device::Idx>{nGrid + 4, nGrid, nGrid},
                     std::vector<device::Idx>{1, 1, 1}, 3);
        fs.create("./FILE_limits.h5");
        bool threw = false;
        try {
          fs.save(phi);
        } catch (const InvalidSparseLimits &) {
          threw = true;
        }
        fs.close();
        tdd.verify(threw, "An upper save limit beyond the lattice is rejected");
      }

      // An empty range.
      {
        FileSaverHDF5 fs;
        fs.setLimits(std::vector<device::Idx>{8, 0, 0}, std::vector<device::Idx>{8, nGrid, nGrid},
                     std::vector<device::Idx>{1, 1, 1}, 3);
        fs.create("./FILE_limits.h5");
        bool threw = false;
        try {
          fs.save(phi);
        } catch (const InvalidSparseLimits &) {
          threw = true;
        }
        fs.close();
        tdd.verify(threw, "Save limits selecting an empty range are rejected");
      }

      // A negative lower limit.
      {
        FileSaverHDF5 fs;
        fs.setLimits(std::vector<device::Idx>{-1, 0, 0}, std::vector<device::Idx>{nGrid, nGrid, nGrid},
                     std::vector<device::Idx>{1, 1, 1}, 3);
        fs.create("./FILE_limits.h5");
        bool threw = false;
        try {
          fs.save(phi);
        } catch (const InvalidSparseLimits &) {
          threw = true;
        }
        fs.close();
        tdd.verify(threw, "A negative lower save limit is rejected");
      }

      // A step of zero, which would make the dataset extent meaningless.
      {
        FileSaverHDF5 fs;
        fs.setLimits(std::vector<device::Idx>{0, 0, 0}, std::vector<device::Idx>{nGrid, nGrid, nGrid},
                     std::vector<device::Idx>{0, 1, 1}, 3);
        fs.create("./FILE_limits.h5");
        bool threw = false;
        try {
          fs.save(phi);
        } catch (const InvalidSparseLimits &) {
          threw = true;
        }
        fs.close();
        tdd.verify(threw, "A save step below 1 is rejected");
      }

      std::remove("./FILE_limits.h5");
    }

    // Test 5: the staging budget only changes how many writes saveBlock makes, never the file.
    // Each chunk is still one contiguous index box, so the chunk count has to be invisible.
    {
      const device::Idx nGrid = 16, nGhost = 1;
      auto toolBox = MemoryToolBox<3>::makeShared(nGrid, nGhost);
      Field<double, 3> phi("phi", toolBox);
      SpatialCoordinate<3> coords(toolBox);
      phi = coords(1_c) * nGrid * nGrid + coords(2_c) * nGrid + coords(3_c);

      auto save = [&](const std::string &file, size_t budget) {
        FileSaverHDF5 fs;
        if (budget) fs.setStagingBudgetBytes(budget);
        fs.create(file);
        fs.save(phi);
        fs.close();
      };
      save("./FILE_chunk_default.h5", 0);
      save("./FILE_chunk_tiny.h5", 1); // one slice of dimension 0 per write, the minimum

      auto read = [](const std::string &file) {
        std::vector<double> data(16 * 16 * 16);
        hid_t f = H5Fopen(file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        hid_t d = H5Dopen2(f, "/phi(x)", H5P_DEFAULT);
        H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data());
        H5Dclose(d);
        H5Fclose(f);
        return data;
      };
#ifdef HAVE_MPI
      MPI_Barrier(MPI_COMM_WORLD);
#endif
      const auto whole = read("./FILE_chunk_default.h5");
      const auto chunked = read("./FILE_chunk_tiny.h5");
      bool same = true;
      for (size_t i = 0; i < whole.size(); ++i)
        same = same && (whole[i] == chunked[i]);
      tdd.verify(same, "A one-slice staging budget writes exactly the same bytes as the default one");

      bool valuesRight = true;
      for (device::Idx i = 0; i < nGrid; ++i)
        for (device::Idx j = 0; j < nGrid; ++j)
          for (device::Idx k = 0; k < nGrid; ++k)
            valuesRight = valuesRight && (chunked[(i * nGrid + j) * nGrid + k] ==
                                          (double)((i * nGrid + j) * nGrid + k));
      tdd.verify(valuesRight, "The chunked save still holds the right value at every index");
    }

    // Test 6: a sparse window that some ranks own none of, saved with a one-slice staging budget
    // so that the ranks that do own part of it need different numbers of chunks. The writes are
    // collective, so every rank must make the same number of H5Dwrite calls: the empty ranks and
    // the ranks with fewer chunks have to pad. A miscount would deadlock or fail HDF5 here.
    {
      const device::Idx nGrid = 16, nGhost = 1;
      auto toolBox = MemoryToolBox<3>::makeShared(nGrid, nGhost);
      Field<double, 3> phi("phi", toolBox);
      SpatialCoordinate<3> coords(toolBox);
      phi = coords(1_c) * nGrid * nGrid + coords(2_c) * nGrid + coords(3_c);

      // Dimension 0 straddles the usual mid-lattice cut unevenly (5 and 3 samples on either side
      // of 8); dimension 1 covers only the first quarter of the lattice.
      const std::vector<device::Idx> down{3, 0, 1}, up{11, 4, 15}, step{1, 1, 2};
      const std::string file = "./FILE_sparse_collective.h5";
      {
        FileSaverHDF5 fs;
        fs.setLimits(down, up, step, 3);
        fs.setStagingBudgetBytes(1);
        fs.create(file);
        fs.save(phi);
        fs.close();
      }
      barrierAll();

      // Check that the scenario really occurs under this decomposition: some rank owns nothing,
      // or the dimension-0 chunk counts differ between ranks.
      const std::vector<device::Idx> extentsV{8, 4, 7};
      const auto geo = computeSaveBlockGeometry<3>(toolBox->mLayouts.getConfigSpaceStarts(),
                                                   toolBox->mLayouts.getConfigSpaceSizes(), toolBox->mNGridPointsVec,
                                                   true, down, up, step, extentsV);
      long long myChunks = geo.isEmpty() ? 0 : geo.count[0], minChunks = myChunks, maxChunks = myChunks;
#ifdef HAVE_MPI
      MPI_Allreduce(&myChunks, &minChunks, 1, MPI_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);
      MPI_Allreduce(&myChunks, &maxChunks, 1, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
#endif
      if (commSize() > 1)
        tdd.verify(minChunks != maxChunks, "The sparse window gives the ranks different chunk counts");

      std::vector<hsize_t> dims;
      const auto raw = readWholeDouble(file, "/phi(x)", dims);
      bool ok = (dims.size() == 3 && dims[0] == 8 && dims[1] == 4 && dims[2] == 7);
      tdd.verify(ok, "Collective sparse dataset has extent (up-down)/step");
      for (device::Idx i = 0; ok && i < 8; ++i)
        for (device::Idx j = 0; j < 4; ++j)
          for (device::Idx k = 0; k < 7; ++k) {
            const double expected = (double)((3 + i) * nGrid * nGrid + j * nGrid + (1 + 2 * k));
            ok = ok && (raw[(i * 4 + j) * 7 + k] == expected);
          }
      tdd.verify(ok, "Collective sparse save with padded empty writes holds the right value everywhere");

      // The same one-slice budget on a dense save, through the loader.
      {
        FileSaverHDF5 fs;
        fs.setStagingBudgetBytes(1);
        fs.create("./FILE_dense_collective.h5");
        fs.save(phi);
        fs.close();
      }
      Field<double, 3> psi("phi", toolBox);
      psi = -1.0;
      {
        FileLoaderHDF5 fl;
        fl.open("./FILE_dense_collective.h5");
        fl.load(psi);
        fl.close();
      }
      auto view = psi.getLocalNDHostView();
      const auto lstarts = toolBox->mLayouts.getConfigSpaceStarts();
      bool loaded = true;
      for (size_t i = 0; i < view.extent(0); ++i)
        for (size_t j = 0; j < view.extent(1); ++j)
          for (size_t k = 0; k < view.extent(2); ++k) {
            const device::Idx gi = lstarts[0] + i, gj = lstarts[1] + j, gk = lstarts[2] + k;
            loaded = loaded && (view(i, j, k) == (double)((gi * nGrid + gj) * nGrid + gk));
          }
      tdd.verify(allRanks(loaded), "A one-slice-budget collective save round-trips through the loader");

      barrierAll();
      if (commRank() == 0) {
        std::remove(file.c_str());
        std::remove("./FILE_dense_collective.h5");
      }
    }

    // Test 7: per-rank datasets with distinct values, gathered to rank 0 and written once. Row r
    // must hold rank r's value; every rank then reads back every row.
    {
      const int rank = commRank(), nRanks = commSize();
      const std::string file = "./FILE_perrank.h5";

      auto doubleOf = [](int s) { return 1000.0 + 0.25 * s; };
      auto stringOf = [](int s) { return "state of rank " + std::to_string(s) + std::string(s + 1, 'x'); };
      auto rngOf = [](int s) {
        std::ostringstream oss;
        for (int i = 0; i < 313; ++i)
          oss << (i ? " " : "") << (uint64_t)(s * 1000003ull + i);
        return oss.str();
      };

      {
        FileSaverHDF5 fs;
        fs.create(file);
        fs.savePerRank(doubleOf(rank), "accept");
        fs.savePerRank(stringOf(rank), "state");
        fs.saveRNGStateBinary(rngOf(rank), "rng");
        fs.close();
      }
      barrierAll();

      bool ok = true, okString = true, okRng = true, okShape = true;
      {
        FileLoaderHDF5 fl;
        fl.open(file);
        okShape = fl.getDatasetDims("accept") == std::vector<hsize_t>{(hsize_t)nRanks} &&
                  fl.getDatasetDims("state") == std::vector<hsize_t>{(hsize_t)nRanks} &&
                  fl.getDatasetDims("rng") == std::vector<hsize_t>{(hsize_t)nRanks, 313};
        for (int s = 0; s < nRanks; ++s) {
          double v = -1;
          fl.loadPerRank(v, "accept", s);
          ok = ok && (v == doubleOf(s));
          std::string str;
          fl.loadPerRank(str, "state", s);
          okString = okString && (str == stringOf(s));
          std::string rng;
          fl.loadRNGStateBinary(rng, "rng", s);
          okRng = okRng && (rng == rngOf(s));
        }
        fl.close();
      }
      tdd.verify(allRanks(okShape), "savePerRank sizes the dataset to the file communicator");
      tdd.verify(allRanks(ok), "savePerRank(double) puts every rank's value in its own row");
      tdd.verify(allRanks(okString), "savePerRank(string) puts every rank's string in its own row");
      tdd.verify(allRanks(okRng), "saveRNGStateBinary puts every rank's state in its own row");

      // The deprecated (mpiRank, nRanks) overloads still work when the arguments match the
      // communicator...
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
      {
        FileSaverHDF5 fs;
        fs.create(file);
        fs.savePerRank(doubleOf(rank), "accept", rank, nRanks);
        fs.savePerRank(stringOf(rank), "state", rank, nRanks);
        fs.saveRNGStateBinary(rngOf(rank), "rng", rank, nRanks);
        fs.close();
      }
      barrierAll();
      bool okLegacy = true;
      {
        FileLoaderHDF5 fl;
        fl.open(file);
        for (int s = 0; s < nRanks; ++s) {
          double v = -1;
          fl.loadPerRank(v, "accept", s);
          std::string str, rng;
          fl.loadPerRank(str, "state", s);
          fl.loadRNGStateBinary(rng, "rng", s);
          okLegacy = okLegacy && (v == doubleOf(s)) && (str == stringOf(s)) && (rng == rngOf(s));
        }
        fl.close();
      }
      tdd.verify(allRanks(okLegacy), "The deprecated (mpiRank, nRanks) savers round-trip when they match the comm");

      // ...and throw on every rank, rather than hang or misplace rows, when they do not. Only
      // rank 0 lies, and its lie is a valid permutation of slots, so only the check catches it.
      if (nRanks > 1) {
        FileSaverHDF5 fs;
        fs.create(file);
        const int lie = (rank == 0) ? 1 : rank;
        bool threwD = false, threwS = false, threwR = false;
        try {
          fs.savePerRank(doubleOf(rank), "accept_bad", lie, nRanks);
        } catch (const PerRankRankMismatch &) {
          threwD = true;
        }
        try {
          fs.savePerRank(stringOf(rank), "state_bad", lie, nRanks);
        } catch (const PerRankRankMismatch &) {
          threwS = true;
        }
        try {
          fs.saveRNGStateBinary(rngOf(rank), "rng_bad", rank, nRanks + 1);
        } catch (const PerRankRankMismatch &) {
          threwR = true;
        }
        fs.close();
        tdd.verify(allRanks(threwD), "savePerRank(double) with a wrong mpiRank throws on every rank");
        tdd.verify(allRanks(threwS), "savePerRank(string) with a wrong mpiRank throws on every rank");
        tdd.verify(allRanks(threwR), "saveRNGStateBinary with a wrong nRanks throws on every rank");
      }
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

      // A binary state whose length differs between ranks cannot describe one dataset shape.
      if (nRanks > 1) {
        FileSaverHDF5 fs;
        fs.create(file);
        bool threw = false;
        try {
          fs.saveRNGStateBinary(rank == 0 ? "1 2 3" : "1 2", "rng_bad");
        } catch (const PerRankSizeMismatch &) {
          threw = true;
        }
        fs.close();
        tdd.verify(allRanks(threw), "RNG states of different lengths are rejected on every rank");
      }

      barrierAll();
      if (rank == 0) std::remove(file.c_str());
    }

    // Test 8: replicated data (scalars, parameters, strings, whole arrays) is written by rank 0
    // only, and still reads back on every rank.
    {
      const std::string file = "./FILE_replicated.h5";
      std::vector<double> wall{1.5, -2.25, 3.0, 4.75};
      {
        char prog[] = "test";
        char *argv[] = {prog, nullptr};
        ParameterParser par(1, argv);
        par.addFromVector({"alpha=1.5", "label=run7"});

        FileSaverHDF5 fs;
        fs.create(file);
        tdd.verify(fs.isRoot() == (commRank() == 0), "isRoot is rank 0 of the file's communicator");
        fs.save(0.125, "aI");
        fs.saveScalarU64(18446744073709551557ull, "gen");
        fs.save(std::string("replicated string"), "blob");
        fs.save(int(12345), "nmc");
        fs.save(par);
        auto group = fs.createOrOpenGroup("wall_B");
        auto ds = group.createDataset<double>("w", std::vector<hsize_t>{wall.size()});
        ds.write(wall, fs.isRoot());
        ds.close();
        group.close();
        fs.close();
      }
      barrierAll();

      double aI = 0;
      uint64_t gen = 0;
      std::string blob;
      int nmc = 0;
      char prog[] = "test";
      char *argv[] = {prog, nullptr};
      ParameterParser par(1, argv);
      {
        FileLoaderHDF5 fl;
        fl.open(file);
        fl.load(aI, "aI");
        fl.loadScalarU64(gen, "gen");
        fl.load(blob, "blob");
        fl.load(nmc, "nmc");
        fl.load(par);
        fl.close();
      }
      tdd.verify(allRanks(aI == 0.125), "Replicated double reads back");
      tdd.verify(allRanks(gen == 18446744073709551557ull), "Replicated uint64 reads back");
      tdd.verify(allRanks(blob == "replicated string"), "Replicated string reads back");
      tdd.verify(allRanks(nmc == 12345), "Replicated templated scalar reads back");
      const double alpha = par.get<double>("alpha");
      const std::string label = par.get<std::string>("label");
      tdd.verify(allRanks(alpha == 1.5 && label == "run7"), "Parameters read back");

      std::vector<hsize_t> dims;
      const auto w = readWholeDouble(file, "/wall_B/w", dims);
      tdd.verify(allRanks(w == wall), "A replicated array written by isRoot() only reads back whole");

      barrierAll();
      if (commRank() == 0) std::remove(file.c_str());
    }
  }

} // namespace TempLat

namespace
{
  TempLat::TDDContainer<TempLat::FileSaverHDF5Tester> test;
}

#endif
