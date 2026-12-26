# TempLat performance notes

What is known about where TempLat's time goes, what has been tried, and what has been *refuted*.
Sections 1 to 5 are about the CPU, section 6 is about CUDA. Written down because the ground kept
getting re-walked: several of the ideas below are plausible, were implemented, and lost — and without
a record of that, they look attractive again six months later.

Sections 1 to 5 are measured on the SU(2) pure-gauge leapfrog (`benchmarks/su2_evolution.cpp`), which
is the most arithmetic-heavy kernel in the library and shares a deterministic plane-wave initial
condition with `bench-hila-templat`'s `bench_su2.cpp`, so it doubles as an exact correctness gate.

---

## 1. The lattice kernels must vectorize, and nothing but `test-vectorization` will tell you if they stop

**This is the single largest CPU effect known in TempLat.** Until it was fixed, every lattice kernel
compiled to **100% scalar code** — the SU(2) kick contained 220 scalar FP instructions and *zero*
packed ones. On a machine with two 512-bit FMA units per core that leaves a factor of ~8 unused, and
it is why the kick ran at ~2 GFLOP/s per core, a couple of percent of vector peak.

The cause was not the expression templates and not the Kokkos `View` accessor. It was that **GCC
could not prove the field being written does not alias the fields being read**, so it refused to
vectorize the innermost loop. Kokkos has an escape hatch for exactly this (`KOKKOS_ENABLE_IVDEP_MDRANGE`),
but it only ever defines it for the Intel compiler, so on GCC/Clang its MDRange tile loops get
nothing.

The fix (`parallel/devices/kokkos/`):

- `foreach(name, LayoutStruct, functor)` — the overload every field assignment goes through — now
  dispatches on CPU over the **outer** `NDim-1` dimensions only (`getLocalKokkosOuterPolicy`), and
  walks the contiguous last dimension in a plain loop inside `KokkosNDLambdaWrapperInnerLoop`.
- That inner loop carries `TEMPLAT_ASSUME_INDEPENDENT` (`#pragma GCC ivdep`), which asserts what
  `foreach` already promises its callers: a functor dispatched over the lattice is site-independent.
  Kernels that genuinely accumulate across sites must say so with atomics (the radial projector
  does), and no vectorizer touches those. On clang it is only a request, `clang loop
  vectorize(enable)`: the asserting form, `assume_safety`, miscompiles kernels with a local array
  indexed at run time (llvm/llvm-project#179272). The price is that in-place updates run scalar
  there, because they always fail clang's run-time overlap check.
- The GPU keeps the full-rank MDRange with the reversed access pattern — that is what gives coalesced
  access there, and it is untouched (`reverse_access_pattern == true` selects it).

The functor is copied **once**, at construction of the wrapper. Do not copy it per row: the
expression trees it holds carry a `shared_ptr` to the memory manager in every leaf, so a copy means
atomic refcount traffic, and copying one per row costs more than vectorizing saves (this was measured
— it was 3x *slower*).

### The measurement

Single core, pinned, best-of-N (this laptop varies ±30% run to run for the *same* binary, so a single
timing run cannot detect even a large regression — always interleave and take the minimum).

| | kick ns/site | drift ns/site | step ns/site |
|---|---|---|---|
| before, 64³ | 125.5 | 37.8 | 163.3 |
| after, 64³ | **46.2** | **9.7** | **55.9**  (2.9x) |
| before, 192³ | 121.6 | 37.8 | 159.4 |
| after, 192³ | **54.5** | **9.8** | **64.3**  (2.5x) |

Packed FP instructions in the CPU lattice kernels: **8 → 8064**. The energy drift is bit-identical
before and after (64³: `plaq = 0.00394059299`, `edrift = 2.696e-03`; 192³: `plaq = 0.02680061607`,
`edrift = 2.245e-03`), as it must be — this changes traversal order, not arithmetic.

### The guardrail

`ctest -R test-vectorization` (`benchmarks/check_vectorization.sh`) disassembles `bench-su2_evolution`
and asserts the CPU lattice kernels contain packed FP instructions. **A scalar kernel passes every
other test in the suite** — it computes exactly the right answer, just ~2.5x too slowly — which is
precisely how this survived as long as it did. It fails on both regressions that matter: the pragma
no longer taking effect, and the CPU dispatch being refactored away.

### How to localise a future regression

Build `benchmarks/kick_ladder.cpp` at `-DKICK_VARIANT=0..5`. It runs the same kick, on the same layout,
at rungs of increasing distance from the library: TempLat as-is (0), a hand-written site loop over
`DoEval::eval` (1), raw-pointer leaves (2 — refuted, see below), a hand-written ceiling with no Kokkos
and no expression templates (3), and the de-fused kick (4, 5 — see §2).
Whichever rung recovers the time tells you which layer is at fault. Variant 1 at 45.8 ns/site vs
variant 0 at 125.5 is what proved the dispatch — not the expression templates — was the problem;
variant 1 with the pragma removed goes straight back to 126.4 ns/site and 0 packed ops, which is what
proved it was the aliasing assertion specifically and not the loop shape.

---

## 2. The remaining gap to a hand-written kernel is register spills

The ceiling (variant 3) is ~27–32 ns/site against TempLat's ~46–61, so there is still ~1.5–2x between
the library and a hand-written kernel. It has been chased, and it is **not** the dispatch, **not** the
pragma, and **not** the leaf accessor. It is that the fused kick expression does not fit in the
register file.

`perf stat`, 64³, single core (TempLat runs kick+drift, the ceiling only the kick, so the FP counts
are the fair comparison, not the totals):

| | instructions | cycles | FP ops | IPC | loads | stores |
|---|---|---|---|---|---|---|
| TempLat | 10.7e9 | 7.77e9 | 33.0e9 | 1.38 | 5.33e9 | 1.61e9 |
| ceiling | 3.64e9 | 3.22e9 | 26.0e9 | 1.13 | 1.22e9 | 0.40e9 |

TempLat's **IPC is higher** than the ceiling's, and it does comparable FP work. It simply executes ~3x
the instructions to do it: **4.4x the loads and 4x the stores.** Statically, the kick loop contains
**3276 stack-touching vector moves against the ceiling's 83.** `Pi(i) = Pi(i) - dt * Total(j, plaq -
plaqBack)` materializes all twelve four-link products in one expression; vectorized, each live
quaternion component is a full zmm, and the live set does not fit in 32 registers. GCC spills it and
reloads. (It is not unrolling: `-fno-unroll-loops` leaves all 3276 spills in place.)

**Stopping the fusion helps on one rank only.** Splitting the kick into one assignment per transverse
direction — `for j != i: Pi(i) = Pi(i) - dt*(plaq(U,i,j) - plaqBack(U,i,j))` — trades one extra Π
read+write for a live set that fits: spills drop 3276 -> 1500 and a single rank is **11–22% faster**,
with `plaq`/`edrift` bit-identical (`-DKICK_DEFUSED` in `su2_evolution.cpp`):

| kick, ns/site | fused | de-fused |
|---|---|---|
| 64³ | 46.9 | **41.9** |
| 192³ | 55.9 | **43.4** |

At full node occupancy, however, de-fusing **loses 33–37%**: the kick is then bandwidth-bound, and the
extra Π traffic costs more than the spills. The fused form therefore stays the default. Optimise this
kernel for bytes, not for FLOPs or registers, and check any change on the full MPI rank ladder.
Over-splitting (one assignment per *term*, `kick_ladder` variant 5) is slower still.

What does reduce both bytes and arithmetic is `plaqGrad(U)`: it evaluates all directions of the kick in
one kernel and computes each forward plaquette once, using P_ji = P_ij^†, so 9 instead of 12 four-link
products per site. CosmoLattice's SU(2) kernel uses it.

Closing the rest of the gap means shrinking the live set *inside* the plaquette evaluation — a fused
primitive that accumulates the algebra components without materializing every intermediate quaternion
(compare the `su2dotter` fused-eval primitive, which was introduced for the same class of reason).
That is real work and it has not been attempted.

### Two things that sound right and are not

**Raw-pointer leaves (`RawAccessor`) — built, measured, refuted on the CPU.** (Not on CUDA: there the
view's address computation does cost time, see section 6.) Replacing `Kokkos::View::operator()`
in `ConfigView::eval` with a POD `T* __restrict__` + strides accessor performs **identically to the
View** (52.6 vs 53.8 ns/site at 64³; 61.9 vs 59.7 at 192³) and generates near-identical code. The View
accessor is not the cost. The code was reverted rather than left behind a flag.

If you do rebuild it, note the trap that cost the first attempt: the **last stride must be a
compile-time 1**, not a stored runtime value. Storing it costs *3x the packed FP instructions and 2x
the integer multiplies*, because unit-stride along the contiguous dimension is exactly what tells the
vectorizer a row can be loaded as a vector instead of gathered. `Kokkos::View` gets this right for
`LayoutRight`; a naive replacement does not.

**Row alignment.** With `nGhosts = 1` every contiguous row starts at element offset 1, so every vector
load is unaligned — but the hand-written ceiling has exactly the same property, so this *cannot*
explain the gap between them. It is a candidate for beating the ceiling, not for reaching it.

**A kernel-form snapshot of the tree (`asKernel()`, POD leaves).** This was the planned fallback for
this gap. It would make leaf pointers loop-invariant — which the measurements above say was never the
problem. It does nothing about register pressure. Do not spend the ~30 operator node types on it.

---

## 3. Refuted ideas

Do not re-try these without reading why they lost.

**`Kokkos::MemoryTraits<Unmanaged | Restrict>` on the views.** Zero effect on codegen. The trait does
not reach the vectorizer as a `__restrict__` on the data pointer.

**`-fvect-cost-model=unlimited`.** Still scalar, and 7x slower overall. GCC was not *declining* to
vectorize on cost grounds; it *could not*, because of the aliasing it could not disprove. Fixing the
aliasing is what worked.

**The SU(2) scatter kick** (`-DKICK_SCATTER` in `su2_evolution.cpp`; the derivation is in that file's
header). Each site visits 3 unique plaquettes instead of 12, cutting arithmetic ~4x, and it is
energy-exact. It is nonetheless **3.2–4x slower** than the gather kick (201.9 vs 50.1 ns/site at 64³;
199.5 vs 61.7 at 192³) and it will stay that way: it scatters read-modify-writes to Π(x) *and*
Π(x+ĵ), so along the contiguous dimension it writes both Π(x) and Π(x+ẑ) — a genuine loop-carried
dependence. It therefore cannot take the `ivdep` path above (asserting independence there would be
*incorrect*, not merely optimistic), and it stays scalar while the gather kick vectorizes. This was
already 1.4–1.7x slower against the *scalar* gather, for a different reason (L1-bound on the
scattered RMW, because the SU(2) components live in separate `Field`s). Fewer FLOPs is the wrong
thing to optimise for here.

**Hoisting the contiguous dimension with a per-row stack copy of the functor.** 3x slower. See the
note about `shared_ptr` leaves above. The current fix hoists the dimension *without* the copy.

---

## 4. Where the time goes now

- On one rank the **kick is compute-bound** (~98% of its time is arithmetic, not memory traffic; at full
  node occupancy it is bandwidth-bound, see section 2) and is ~85% of a
  leapfrog step. It was the right thing to attack, and vectorization was the right lever.
- The **drift is bandwidth-bound**, and is now ~15% of the step. Its exp map (`su2algebra/helpers/
  paulivectorsalgebra.h`) contains an `a > 1e-15` sinc guard — a data-dependent branch in the loop
  body, which normally blocks vectorization outright. GCC if-converts it here (the drift vectorized:
  37.8 → 9.7 ns/site), so it is not currently costing anything, but it is fragile: if the drift ever
  goes scalar again, replace the branch with a branchless select before looking anywhere else.
- **Kick/drift sweep fusion** (removing the drift's DRAM round-trip of Π) was refuted against the
  scalar baseline. It is worth strictly less now: the drift is a smaller share of the step than it
  was, so the ceiling on this idea is ~10%. It is also not free to make correct — a fused sweep
  updates U(x) while neighbouring sites still need the *old* U(x) for their kick.
- **Hybrid MPI + threading loses**, and this is unaffected by the vectorization work: every
  expression-template assignment is its own fork/join, so the thread team is re-formed per kernel.
- The FFT forces a 2D pencil decomposition, which constrains the domain decomposition independently
  of any of the above.

---

## 5. Why the vectorized dispatch is opt-in (`-DTEMPLAT_VECTORIZED_MDRANGE`)

A/B of the two dispatches (one binary per macro, same source, interleaved reps) on PC2 Noctua 2
(2x EPYC 7763), pure-gauge SU(2) leapfrog. Kick, ns/site/step; min–max envelopes disjoint over 3 reps:

| N   | ranks | vectorized | legacy | winner           |
|-----|-------|------------|--------|------------------|
| 384 | 16    | 9.82       | 11.89  | vectorized +21%  |
| 384 | 32    | 9.23       | 8.67   | legacy +6.4%     |
| 384 | 64    | 4.22       | 4.03   | legacy +4.7%     |
| 384 | 128   | 2.25       | 2.13   | legacy +5.5%     |
| 768 | 128   | 2.36       | 2.26   | legacy +4.6%     |
| 768 | 256   | 1.20       | 1.14   | legacy +5.3%     |

The controlling variable is **node occupancy**, not lattice size or volume per rank: 384³ at 16 ranks
and 768³ at 128 ranks have the same 96×96×384 local box, and the vectorized dispatch wins the first by
21% and loses the second by 4.6%. Below ~25% occupancy the kick is compute-bound and removing
instructions pays; at full occupancy it is DRAM-bound and only the dispatch's residual cost shows.
Production runs fill nodes, so legacy is the default.

- The penalty is confined to stencil kernels; the drift (site-local) is a dead heat at every occupancy.
- It is not the inner sweep outgrowing cache: at 128 ranks, doubling the contiguous extent 384 → 768
  does not worsen it (5.5% → 4.6%).

**Open: choosing per launch.** Neither path dominates, so the dispatch could be picked at run time
from occupancy = `ThreadSettings::getMPILocalSize() * getMaxThreadCount()` / cores per node. Before
doing so:
1. *Compile time.* Both wrappers would be instantiated for every kernel (an SU2Axion TU is already
   ~162 s, mostly backend inlining). Only neighbour-reading kernels need both paths.
2. *Threshold.* The data brackets the crossover between 12.5% and 25% occupancy on one machine; it
   moves with bytes per core and is unmeasured elsewhere (e.g. Otus, 2x EPYC 9655).
3. *Core count.* `hardware_concurrency()` counts logical CPUs and ignores cgroup limits.

Keep an explicit override either way. The GPU is unaffected: the vectorized branch is CPU only.

---

## 6. On CUDA, how a kernel computes the address of a field read matters

A Kokkos view computes the offset of a site with 64-bit products. In CUDA builds, expressions read fields in
configuration space through `RowIndexedView` (`parallel/devices/kokkos/kokkos_rowindexedview.h`) instead: the
number of the row in 32 bits, the address in 64 bits, `data + sizeof(T) * k + rowBytes * row`. The price is a
limit: 2^32 rows per field component on one GPU, each smaller than 4 GiB. Beyond it the first field throws, and
`-DTEMPLAT_64BIT_FIELD_INDEX=ON` brings the view back. CPU and HIP builds always use the view.

All times below were measured on a single H100 against main at 9e583ec.

**Complete programs**, built with `RowIndexedView` itself. MCInterface is a Monte Carlo program built on TempLat, here
for SU(2)xU(1) with pure-gauge cooling. A sweep updates all fields once. The charge gates, which shorten a cooling step
that changes the topological charge too much, are off, as in production. Minimum over four runs:

| time per step, relative to the view | 64³ | 128³ | 192³ | 256³ |
|---|---|---|---|---|
| sweep | 0.99 | 0.97 | 0.97 | 0.97 |
| Runge-Kutta cooling step with its measurement row | 0.93 | 0.87 | 0.85 | 0.81 |
| super-time-step | 0.82 | 0.70 | 0.68 | 0.70 |

The last row leaves out the ordinary steps that the program takes between super-time-steps. The gain of the sweep is not
above the spread of the runs (main's plus the branch's) at 64³ and 192³. With the gates on, 64³ to 192³, the ratios are
up to 0.035 lower and at most 0.01 higher; the gain of the sweep is then not above the spread at 128³. The results are
bit-identical to main's in every comparison.

CosmoLattice, time evolution without measurements, mean of four runs:

| time per step, relative to the view | 128³ | 256³ | larger |
|---|---|---|---|
| scalar, leapfrog | 0.94 | 0.94 | 0.94 (768³) |
| U(1), leapfrog | 0.92 | 0.89 | 0.89 (640³) |
| U(1) with gravitational waves, velocity Verlet | | 0.88 | |
| SU(2)xU(1), leapfrog | 0.85 | 0.83 | |
| SU(2)xU(1), velocity Verlet | 0.84 | 0.83 | 0.83 (448³) |

The gain of the scalar model at 128³ is not above the spread of the runs.

The averages of the scalar and U(1) models are the same as main's in every printed digit; their spectra differ by up to
1e-14, as between two runs of main. SU(2)xU(1) changes by rounding with the usual flags: averages by up to 3e-11 and
spectra by up to 1e-10, with fluctuations measured against the mean square and magnetic fields against the electric
ones, and without the SU(2) magnetic energy and spectrum and the Gauss law residuals. Relative to themselves the small
magnetic spectra differ more, U(1) by up to 1e-5 and SU(2) by up to 1e-2 where they are above 1 % of their maximum. That
is about as much as or less than main changes when it is compiled without fused multiply-adds. With `--fmad=false` on
both sides the averages are the same in every printed digit (128³ and 256³), so the difference comes from which
multiply-adds nvcc fuses. The axion-U(1) model crashes on main as well, so it was not timed, and its physics was
compared only with `CUDA_LAUNCH_BLOCKING=1`, where it agrees up to rounding.

**Kernels.** Minimum over all rounds. The timed code was a prototype; with nvcc 12.8 `RowIndexedView` compiles to the
same machine code in the six benchmark programs (sm_90 and sm_80) and in MCInterface's kernels (sm_90). Kicks at 384³
unless noted, the 2D to 5D kernels with 60 million sites:

| kernel | time relative to the view |
|---|---|
| SU(2) kick as in CosmoLattice, without / with doublet | 0.76 / 0.83 |
| `plaqGrad` kick, without / with projection | 0.79 / 0.74 |
| non-compact U(1) kick, without / with charged scalar | 0.97 / 0.86 |
| SU(2) kick in 2D / 3D / 4D | 0.93 / 0.74 / 0.73 |
| scalar kick in 2D / 3D / 4D / 5D | **1.10** / 0.99 / 0.82 / 0.66 |
| SU(2) kick, 512³, one direction / all directions per kernel | 0.88 / 0.70 |
| SU(2) drift, 512³ | 1.00 |
| MCInterface sampler sweep, 128³ / 256³ | 0.97 / 0.97 |
| MCInterface pure-gauge Runge-Kutta step, 128³ / 256³ | 0.94 / 0.88 |
| MCInterface measurement, 128³ / 256³ | 0.77 / 0.71 |

MCInterface's fields and printed numbers are bit-identical to the view's, and the check values of the other
kernels agree in every printed digit.

**Kernels that got slower:**

| kernel | time relative to the view | |
|---|---|---|
| 2D scalar kick (Laplacian) | 1.10 | registers 30 -> 46 |
| MCInterface doublet over-relaxation | 1.11 at 128³, 1.06 at 256³ | 11 to 13 % of a sweep |
| MCInterface SU(2) heat bath, two of three directions | 1.10 and 1.09 at 256³, 0.96 at 128³ | 3 % of a sweep each |
| three small MCInterface assignments | 1.03 | below 1 % of their operation, or at 64³ only |

**Tried and dropped.** Every form without the limit on the number of rows makes some kernel at least 6 % slower:

| form | fails on |
|---|---|
| 64-bit byte strides, 32-bit indices | `plaqGrad` kick 1.07, SU(2) + doublet kick 1.04 |
| the same, summed from the pointer outwards | U(1) kick with charged scalar 1.35 |
| the same, bytes per row in 32 bits | `plaqGrad` kick 1.07 |
| pointer and 32-bit extents, 64-bit offset | 2D SU(2) kick 2.97, 3D scalar kick 1.21 |
| as now, but the row number in 64 bits | 4D SU(2) kick 1.27, 3D scalar kick 1.23 |
| the view, indices narrowed to 32 bits first | `plaqGrad` and SU(2) + doublet kicks 1.11 |

There is no model that predicts these numbers. The byte strides remove 11 to 13 % of the instructions, and of the
four SU(2) kicks at 384³ only the one with projection gets faster (0.95). Three forms with the same number of loads
take 0.76, 0.83 and 0.93 on the same kick.

**How the formula is written matters too.** nvcc's register allocation reacts to small changes of the address code.
`RowIndexedView` first had the same formula without the static helper function `at`. nvcc then added the two products
before the pointer, and the 2D SU(2) kick compiled to 976 instructions and 255 registers instead of 630 and 46 (the
view: 791 and 96). After any change there, compare the machine code of the kernels with that of the version before
(`cuobjdump -sass`), and time them if it differs. With nvcc 12.9.1 and 13.4.1 (kicks and 2D to 5D kernels for sm_90,
compiled but not timed) no kernel needs many more registers either, except the 2D scalar kick (30 -> 46, as with 12.8).
The kernels whose code changes have about 30 % (kicks) and 19 % (2D to 5D) fewer instructions than with the view. The
size matters as well: a field keeps the size of the view, because Kokkos chooses how to launch a kernel by the size of
its functor.

**Known gaps of the 64-bit form**, on every device that uses the view. `tuple_add_to_nth` returns a shifted index
as `int`:

- In a direction with more than 2^31 sites, one-step shifted reads go to a wrong place.
- One-step shifts `shift(f, mu)` nested over every axis, as in `plaqBack` in 2D, reach the view with `int` indices
  only, and Kokkos computes the offset in the common type of the indices. It is wrong above 2^31 sites per component.
  `shift<1,1>(f)` keeps 64-bit indices and is right.

The row index converts each index first and has neither problem. On CUDA, Kokkos' own loops are limited to 2^32
sites per direction as well.

Not measured: several GPUs, and other GPUs than the H100. With 4 MPI ranks on one GPU, the 76 unit tests that use fields
have the same outcome as on main.

---

## Reproducing

```bash
cmake -B build -DTEMPLAT_TEST=ON -DTEMPLAT_BENCH=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 8 --target bench-su2_evolution
ctest --test-dir build -R test-vectorization        # codegen guardrail

# ns/site, pinned, and the correctness gate (plaq / edrift must not move)
taskset -c 2 ./build/benchmarks/bench-su2_evolution

# why is it slow again? -- the ladder
c++ -O3 -march=native -DKICK_VARIANT=1 benchmarks/kick_ladder.cpp ...
# and to see what the vectorizer refused, and where:
c++ -O3 -march=native -fopt-info-vec-missed ...
```

Cap builds at `-j 8` on this machine.
