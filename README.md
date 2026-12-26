# TempLat

[![TempLat Logo](https://raw.githubusercontent.com/cosmolattice/templat/refs/heads/main/docs/logo/logo_red_nobg.svg)](https://cosmolattice.github.io/templat/index.html)

[![Tests](https://img.shields.io/endpoint?url=https://gist.githubusercontent.com/satfra/58c0970a85e0d323a6a8b4afba06f93a/raw/templat-tests.json)](https://github.com/cosmolattice/templat/actions/workflows/ci.yml)
[![Static Badge](https://img.shields.io/badge/website-grey?link=https%3A%2F%2Fcosmolattice.github.io%2Ftemplat%2Findex.html)](https://cosmolattice.github.io/templat/index.html)
[![Static Badge](https://img.shields.io/badge/docs-blue?link=https%3A%2F%2Fcosmolattice.github.io%2Ftemplat%2Fvocabulary.html)](https://cosmolattice.github.io/templat/vocabulary.html)


## Using TempLat in your project

*Minimal requirements:* 
- `CMake` version 3.22 or above (3.26 if HDF5 is built from source with `-DAUTOBUILD_HDF5=ON`)
- `clang`, `g++` or another compiler with support for C++20

To include TempLat in your project, you can directly add it in your `CMakeLists.txt`, which will automatically download and have TempLat built as part of your project:

```cmake
cmake_minimum_required(VERSION 3.22)

project(my_project LANGUAGES CXX)

include(FetchContent)
set(FETCHCONTENT_QUIET ON)
FetchContent_Declare(
  TempLat
  GIT_REPOSITORY https://github.com/cosmolattice/templat.git
  GIT_TAG main)
FetchContent_MakeAvailable(TempLat)

# Add your executable
add_executable(my_executable main.cpp)
# Link your executable against TempLat
target_link_libraries(my_executable PRIVATE TempLat::TempLat)
```
As an example, your `main.cpp` can look like this:
```c++
#include "TempLat/session/sessionguard.h"

int main(int argc, char *argv[])
{
  TempLat::SessionGuard guard(argc, argv);

  sayMPI << "Hello, TempLat!\n";

  return 0;
};
```
And then you can build and run your project as usual with CMake:
```bash
mkdir build
cd build
cmake ..
make -j
./my_executable
```
Which should output
```
(0.000s) MPI Rank 0 - main.cpp:7 -->
Hello, TempLat!
```

To see some more examples of how to use TempLat, check out the [examples](examples/) directory.
A list of all algebra operations and field types is available on the [vocabulary](https://cosmolattice.github.io/templat/vocabulary.html) page.

### The umbrella header

TempLat is header-only and spread over several hundred headers. Rather than tracking down
which header a given class lives in, you can pull in the entire library at once:

```c++
#include <TempLat.h>

int main(int argc, char *argv[])
{
  using namespace TempLat;
  SessionGuard guard(argc, argv);

  auto toolBox = MemoryToolBox<3>::makeShared(128, 1);
  Field<double, 3> phi("phi", toolBox);
  phi = 2 + RandomGaussianFieldConfig<double, 3>("seed", toolBox);

  sayMPI << "<phi> = " << average(phi) << "\n";

  return 0;
};
```

`<TempLat.h>` adapts itself to how TempLat was configured — the MPI, HDF5, ParaFaFT and
KokkosFFT parts switch themselves off when you did not build against those libraries — and it
picks the FFT and device backends for you.

It is a convenience, not a replacement: including everything costs compile time, so translation
units that only touch a small corner of the library are still better off including the individual
headers directly.

### Where things live

All headers sit under `include/TempLat/`:

| Directory     | Contents                                                       |
| ------------- | -------------------------------------------------------------- |
| `lattice/`    | fields, the expression algebra, memory layout, ghost cells, IO |
| `parallel/`   | device abstraction (Kokkos backends) and MPI                   |
| `fft/`        | FFT backend selection and the parallel decomposition           |
| `parameters/` | parameter files and command-line parsing                       |
| `session/`    | `SessionGuard`, which sets up and tears down a run             |
| `util/`       | general-purpose helpers                                        |

Alongside them, `tests/` holds the test suite, `benchmarks/` the performance
tests, `tools/` the documentation generator, and `docs/` the website sources. `examples/` contains a few self-contained example programs.

### Choosing the device

By default, TempLat will attempt to detect what devices are available on a given machine.
In that case, it will first check for GPU support, checking first CUDA and then HIP. 
On the CPU side, it will first check for OpenMP support and then for C++ threads. If none of these are available, it will fall back to a serial implementation.
If you want to force the use of a specific device, you can do so by setting the appropriate flag when configuring the project with CMake.
The available options are `-DCUDA=ON`, `HIP=ON`, `-DOPENMP=ON`, `-DPTHREADS=ON` and `-DNOTHREADING=ON`. To force serial for example, you can do
```bash
cmake -DNOTHREADING=ON ..
```

#### CUDA

Using Nvidia GPUs requires that you have the CUDA toolkit, or the NVIDIA HPC SDK installed on your machine, or loaded as a module on your cluster. To compile for NVIDIA GPUs using CUDA, you can enable the CUDA backend by setting
```bash
cmake -DCUDA=ON ..
```
Specifying the architecture is optional for CUDA, as Kokkos can usually detect it correctly. However, if you want to specify it manually, you can do so by passing the appropriate flag to Kokkos as described in the section [Offline compilation (Kokkos)](#offline-compilation-kokkos) below.

CUDA kernels number the rows of a field, i.e. the lines of sites along the last direction, in 32 bits. On one GPU a field component can therefore have at most 2^32 rows, each smaller than 4 GiB (5.4e8 sites in double precision), ghost cells included. The number of sites is not limited: 1700^3 and 256^4 are fine, and only extreme shapes such as 65536 x 65536 x 1 reach the limit. TempLat throws an error for them. To use such a lattice, configure with
```bash
cmake -DCUDA=ON -DTEMPLAT_64BIT_FIELD_INDEX=ON ..
```
Field indices are then computed in 64 bits, which makes most kernels slower (see [benchmarks/PERFORMANCE.md](benchmarks/PERFORMANCE.md), section 6). This has limits as well, ghost cells included: a direction can have at most 2^31 sites on one GPU, and one-step shifts `shift(f, mu)` nested over all directions, as in `plaqBack` in 2D, give wrong results if the field has more than 2^31 sites in total. `shift<1,1>(f)` is not affected. The setting must be the same in the whole program; CMake applies it to every target that links to TempLat.

#### HIP

Using AMD GPUs requires that you have the ROCm toolkit installed on your machine, or loaded as a module on your cluster.
To compile for AMD GPUs using HIP, you can enable the HIP backend by setting
```bash
export CXX=hipcc
cmake -DHIP=ON ..
```
Specifying the HIP compiler (`hipcc`) is necessary for the correct detection of the HIP toolkit.
Specifying the architecture is optional for HIP, as Kokkos can usually detect it correctly. However, if you want to specify it manually, you can do so by passing the appropriate flag to Kokkos as described in the section [Offline compilation (Kokkos)](#offline-compilation-kokkos) below.

#### cuFFTMp (multi-GPU FFTs via ParaFaFT)

When `PARAFAFT=ON` and `CUDA=ON`, ParaFaFT can additionally use NVIDIA's
[cuFFTMp](https://docs.nvidia.com/hpc-sdk/cufftmp/index.html) backend for
distributed multi-GPU FFTs. To enable it, pass `-DPARAFAFT_CUFFTMP=ON` at
configure time:
```bash
cmake -DMPI=ON -DCUDA=ON -DPARAFAFT=ON -DPARAFAFT_CUFFTMP=ON ..
```
The flag is forwarded unchanged to ParaFaFT. cuFFTMp and NVSHMEM must be
available on the system — they ship with the NVIDIA HPC SDK, or can be
located via the `CUFFTMP_HOME` / `NVSHMEM_HOME` environment variables (or
corresponding CMake cache variables). If ParaFaFT cannot find them the
configure step will fail with a clear error message.

### Offline compilation (Kokkos)

To compile an application to be run on a different architecture, you can directly pass the target architecture to Kokkos. For a list of supported architectures, see [the Kokkos documentation](https://kokkos.org/kokkos-core-wiki/get-started/configuration-guide.html#gpu-architectures). For example, for an RTX 4070, you would pass 
```bash
cmake -DKokkos_ARCH_ADA89 ..
```
If no architecture is specified, Kokkos will attempt to detect the architecture of the machine. However, as compilation for GPU can take up to an hour, it is recommended on a cluster to queue the compilation separately on a node without a GPU, which requires offline compilation as described here.

### Device Providers

TempLat fully abstracts away the management and dispatching to actual devices, which is handled by device providers. The default device provider is Kokkos, which supports a wide range of devices and architectures. Currently, only Kokkos is implemented as a device provider.

### CMake Configuration Options

All custom CMake flags can be passed when configuring the user project, e.g. `cmake -DMPI=ON -DHDF5=ON ../`.

| Flag               | Description                        | Default                                |
| ------------------ | ---------------------------------- | -------------------------------------- |
| `PARAFAFT`         | ParaFaft support for parallel FFTs | `OFF`                                  |
| `MPI`              | MPI support                        | `OFF`                                  |
| `HDF5`             | HDF5 support                       | `OFF`                                  |
| `TEMPLAT_TEST`     | Enable TempLat's tests             | `OFF`                                  |
| `DEVICE_PROVIDER`  | Backend for parallelization        | `Kokkos`                               |
| `CUDA`             | CUDA support for NVIDIA GPUs       | `OFF`                                  |
| `HIP`              | HIP support for AMD GPUs           | `OFF`                                  |
| `OPENMP`           | OpenMP CPU parallelization         | `OFF`                                  |
| `PTHREADS`         | C++ threads CPU parallelization    | `OFF`                                  |
| `NOTHREADING`      | No parallelization                 | `OFF`                                  |
| `NATIVE`           | Pass `--march=native` to compiler  | `ON` (non-macOS), `OFF` (macOS)        |
| `KOKKOSFFT`        | KokkosFFT for single-node GPU FFTs | `ON` when CUDA/HIP enabled, else `OFF` |
| `PARAFAFT_CUFFTMP` | cuFFTMp backend inside ParaFaFT    | `OFF`                                  |
| `TEMPLAT_64BIT_FIELD_INDEX` | 64-bit field indices in CUDA kernels, see [CUDA](#cuda) | `OFF` |

### Runtime Environment Variables

| Variable             | Description                                                                                                                                                                                                     |
| -------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `KOKKOS_NUM_THREADS` | Requested number of CPU threads per process. Treated as an upper bound: the effective count is `min(value, hardwareCores / MPI-ranks-per-node)`.                                                                |
| `OMP_NUM_THREADS`    | Same effect as `KOKKOS_NUM_THREADS`. If both variables are set, the larger value wins.                                                                                                                          |
| `GPU_NOCONSTRAIN`    | Set to `1` to allow more MPI ranks per node than GPUs (oversubscription, e.g. via CUDA MPS). By default the session aborts if `local_ranks > num_devices`. Device assignment wraps via `shmrank % num_devices`. |

### Documentation

The vocabulary page — every field type, container and expression-algebra
operation, filterable by the types that take part in it — is published at
[cosmolattice.github.io/templat/vocabulary.html](https://cosmolattice.github.io/templat/vocabulary.html).

It is generated from the headers and committed, so regenerate it whenever you
add or change an operation:

```bash
python3 tools/docgen/gen_vocabulary.py --write
```

A new operation needs no annotation to appear correctly tagged; its filter tags
are read off the `requires` clause. Write the one-line description into the
header as `@vocab-summary`. See [tools/docgen/README.md](tools/docgen/README.md).
