# Running GEM-PIC-RZ on an NVIDIA GPU

GEM-PIC-RZ does **not** use Kokkos. The GPU kernels are written against a small
portability layer of its own (`src/portable.hpp`). The only compiler needed is
`nvcc` from the standard NVIDIA CUDA Toolkit (version 12 or 13). No
`nvcc_wrapper`, Kokkos build or other special compiler is involved, and the
rest of the code is compiled by your usual g++.

## 1. Check the machine

```
nvidia-smi            # GPU model, driver, and "CUDA Version: X.Y" = newest CUDA the driver supports
which nvcc            # is a CUDA toolkit already installed?
module avail cuda     # on clusters: CUDA toolkits as modules
```

The toolkit must not be newer than the "CUDA Version" that `nvidia-smi` shows.

| GPU | compute capability (`CMAKE_CUDA_ARCHITECTURES`) |
|---|---|
| V100 | 70 (CUDA 12 only; CUDA 13 dropped it) |
| T4, RTX 20xx | 75 |
| A100, A30 | 80 |
| RTX 30xx, A40, A10 | 86 |
| L40, RTX 40xx | 89 |
| H100, H200 | 90 |
| RTX 50xx | 120 (CUDA ≥ 12.8; tested: RTX 5090, CUDA 13.0) |

## 2. Get `nvcc` (no root rights needed)

Choose one of the following.

**a) Cluster module.** Load the CUDA module, e.g. `module load cuda` (or `CUDA/12.4`, whatever `module avail` lists).

**b) Driver ≥ 580 (nvidia-smi shows CUDA 13.x): pip.** Run

```
sh tools/install_cuda_pip.sh $HOME/cuda-pip
```

This installs nvcc, the CUDA runtime and the headers of CUDA 13.4 from NVIDIA's packages on PyPI into `$HOME/cuda-pip`, in about 15 s, and prints the build command. It was tested with GEM-PIC-RZ: a clean build succeeds.

**c) Older driver (nvidia-smi shows CUDA 12.x): CUDA 12 toolkit in your home directory.** Download the Linux **runfile** of a CUDA 12 version not newer than your driver from https://developer.nvidia.com/cuda-toolkit-archive, then run

```
sh cuda_12.*_linux.run --silent --toolkit --toolkitpath=$HOME/cuda-12
```

`--toolkit` installs only the compiler and libraries, not a driver. Alternatively, with conda:

```
conda create -p $HOME/cuda-12 -c nvidia cuda-nvcc=12.6 cuda-cudart-dev=12.6
```

(Routes a, c and the conda variant could not be tried here; route b was.)

## 3. Build and test

```
cmake -S . -B build-gpu -DGEMPIC_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=native \
      -DCMAKE_CUDA_COMPILER=$HOME/cuda-pip/cuda/bin/nvcc
cmake --build build-gpu -j
cd build-gpu && ctest                                               # all tests, including the GPU ones
```

- **Paths:** use the path of your toolkit's `nvcc`. With a module or a system-wide toolkit, drop `-DCMAKE_CUDA_COMPILER`.
- **CUDA runtime:** it is linked statically, so the program runs without `LD_LIBRARY_PATH`. Only the NVIDIA driver must be installed.
- **Old CMake:** `native` needs CMake ≥ 3.24. With an older CMake, give the number from the table, e.g. `-DCMAKE_CUDA_ARCHITECTURES=80`.
- **Makefile:** `make CUDA=1 NVCC=/path/to/nvcc CUDA_ARCH="-arch=sm_80"`.

The GPU tests compare the GPU with the serial reference:

| test | checks |
|---|---|
| `regression_cuda` | the regression deck against the serial reference (to 1e-6) |
| `physics_cuda` | bunch field (Gauss), ion collapse, field ionization of H and N |
| `restart_cuda` | checkpoint and restart on the GPU |
| `mpi_pipeline` (MPI builds) | the ζ-march of the blocks on the GPU (`numerics.backend = cuda` with 1–3 ranks, mean-field push, free-hand grids) against the serial run |

Tests without a backend suffix (`lasy`, `flying_focus`, `undulator`, `cherenkov`, `axis_refine`, `bunch_functions`,
...) also run on the GPU in a CUDA build, whose default backend is `cuda`. On one GPU without Slurm or MPI,
`benchmarks/gpu/check_1gpu.sh` runs the GPU-vs-serial comparisons of `benchmarks/jupiter/check.sbatch` for one rank
and the wall times against the CPU threads. First real-GPU results (RTX 5090): `benchmarks/gpu/README.md`.

Several GPUs (MPI, one rank per GPU): `mpirun -np 4 build-gpu/gempic_rz run.deck numerics.backend=cuda`. Every rank
takes the GPU of its node-local rank (Open MPI, Slurm, MPICH, MVAPICH variables), or the single GPU it sees with
`srun --gpus-per-task=1`. Each rank pushes its beam (also the mean-field second push) and marches its block of
slices on its GPU; the beam bookkeeping and the exchanges go through the host (see the MPI section of the README).
Between the steps the GPU keeps level s⁰ and its currents: the host uploads only the ghost slices it receives from
the rank behind, and the mean-field push swaps the pre-absorber values of the layer on the GPU. Level s¹ comes back
to the host after the march (diagnostics, messages, output). A host thread computes the per-step diagnostics of the
previous level while the GPU marches the next one; only output and checkpoint steps wait for them.
With `GEMPIC_PROFILE=1`, rank 0 also prints a `pipeline profile` line (host side of the pipelined step: waiting for
messages, beam push and current, uploads, march, downloads, messages, diagnostics, mean phase; its own and the
maximum over the ranks) and the time per step after the pipeline has filled.

Then a timing run:

```
GEMPIC_PROFILE=1 build-gpu/gempic_rz examples/ionization_injection.deck grid.z_end=0.1mm
build/gempic_rz examples/ionization_injection.deck grid.z_end=0.1mm numerics.backend=serial   # CPU for comparison
```

The profile line at the end shows where the GPU time goes (push, field solve, launch overhead).

## 4. Problems when configuring

- **`Could NOT find Threads` (from `FindCUDAToolkit.cmake`):** this happens with GEM-PIC-RZ versions before 2026-09-30. The build no longer calls `find_package(CUDAToolkit)`, so this check is gone.
- **`nvcc fatal: Value 'gnu++17' is not defined for option 'std'` while "Building CXX object":** nvcc was used as the C++ compiler, typically because `CXX=nvcc` is set in the environment (as in Kokkos setups). Since 2026-09-30 the build detects this: g++ compiles the `.cpp` files, and that nvcc becomes the CUDA compiler. Delete the old build directory first, because it has nvcc cached as the C++ compiler: `rm -rf build-gpu`, then configure again with the full command.
- **Other configure or link errors:** send `build-gpu/CMakeFiles/CMakeConfigureLog.yaml` (CMake ≥ 3.26) or `CMakeFiles/CMakeError.log`, plus the full error text.

## 5. Messages at the start of a GPU run

| message | meaning / remedy |
|---|---|
| `no NVIDIA driver found` | not a GPU machine, or no driver: use `backend = serial` / `openmp` there |
| `the NVIDIA driver supports CUDA up to X, but this binary was built with CUDA Y` | toolkit newer than the driver: build with a toolkit ≤ X (route c), or update the driver |
| `no usable CUDA device` | driver present but no GPU visible (check `CUDA_VISIBLE_DEVICES`, the job's GPU request) |
| `the binary has no code for this GPU` | rebuild with `-DCMAKE_CUDA_ARCHITECTURES=native` or the number from the table |
| `error while loading shared libraries: libcudart.so...` | only if you set `-DCMAKE_CUDA_RUNTIME_LIBRARY=Shared`: add the toolkit's `lib` directory to `LD_LIBRARY_PATH` |

## 6. Without a GPU

Everything except the GPU run itself can be checked on any machine:

- **`backend = openmp`:** the same kernels on CPU threads.
- **`gempic_rz_gpuemu`:** built in CPU builds. It runs the GPU-only code paths (thread teams with barriers, atomic deposition, unordered appends) on CPU threads. The ctest `regression_gpu_emulation` checks it against the serial reference.

## 7. Where the GPU time goes; `theta_stiff`

`GEMPIC_PROFILE=1` prints at the end an `engine profile` line with the time per phase of the step (beam push, fresh
plasma, slice preparation, push and deposit of the streaming particles, field solve, ...). Every phase ends with a
device synchronization, so the profiled run is somewhat slower than a plain one.

The ζ-march is sequential: per slice and iteration a few kernels run, and the field solve uses one block per
azimuthal mode. Every serial loop in that block costs the full memory latency per row. Before 2026-12-18 the solves
of `numerics.theta_stiff` (S = 1 − a Lap and the pentadiagonal implicit matrix) ran in one thread per mode. Now,
with `numerics.tridiag = partition` (the GPU default), they run on all threads of the block: S by the partition
method, the pentadiagonal matrix 16 − α₁ Lap + α₂ Lap² as α₂ (Lap − λ₊)(Lap − λ₋), two tridiagonal partition solves
with complex shifts in general (ctest `stiff_partition_*` against the serial banded LU).

Example: chained LWFA stage (laser from a file, two file bunches of 56k and 72k macroparticles, `beam_consistent`,
`theta_stiff = 1`), Nr = 245 (stretched), Nζ = 2240, m = 0, 1, 2 iterations per slice, RTX 5090. CPU for comparison:
24 threads (`openmp`) of an Ivy Bridge node, 2.5 s per step.

| | field solve (`GEMPIC_PROFILE`, 10 steps) | wall time per step (steps 10–50) |
|---|---|---|
| `theta_stiff = 0` | 3.6 s | 0.78 s |
| `theta_stiff = 1`, before 2026-12-18 | 55.4 s | 5.96 s |
| `theta_stiff = 1`, partition solves | 7.2 s | 1.15 s |

The rest of the step (push and deposit 0.36 s, slice preparation and backup 0.1 s per step) does not depend on
`theta_stiff`; `beam_consistent` and the bunches cost less than 0.03 s per step.

The same holds for the other pentadiagonal solves of the march: the dielectric slice matrices and the vector filter of
`plasma.smooth_length` / `numerics.beam_smooth_length` (j_r, j_φ coupled). With `numerics.tridiag = partition` the
matrix is rebuilt on the host from its banded LU factors, cut into 2 × 2 complex blocks (unknowns 2I, 2I + 1; one
identity row pads an odd count) and solved by the block version of the partition method (left multiplication by the
block inverses; same code as the scalar one, `partSolveTeam` with `M2` / `V2`). The scalar filter (j_z and the m = 0
densities) uses the scalar partition method. ctest `band_partition_*` compares each against the serial banded LU
(1e-6). Timings (`GEMPIC_PROFILE`, RTX 5090):

| case | before | partition solves |
|---|---|---|
| `plasma.smooth_length` (tests/regression.deck, 400 k0⁻¹): push + deposit incl. filter / total | 9.84 / 12.07 s | 3.24 / 5.50 s |
| `numerics.beam_smooth_length` (same deck): total | 8.14 s | 4.86 s |
| dielectric-lined tube (tests/dielectric_dwa.deck, m = 0, 1, 0.5 mm): field solve / total | 101.5 / 112.1 s | 30.3 / 41.0 s |

Pitfall found on the way: a host-only function called inside a `GEM_LAMBDA` compiles with a mere warning (nvcc
#20011) and gives a wrong value on the device (here a scratch offset: no smoothing at all on the GPU, the CPU and
the GPU emulation were right). The CUDA build now treats #20011 as an error.
