# QPAD on GPUs

GPU version of the standard QPAD algorithm for beams, plasma species and lasers,
Every MPI process is one pipeline stage in xi and uses one GPU. There are two versions
of the GPU kernels, with the same input files and the same results up to roundoff:

| Version | Kernels | Configuration | Needs |
|---|---|---|---|
| Kokkos | `gpu/kkq*.cpp` | `config/make.gpu_kokkos` | Kokkos built with CUDA |
| CUDA | `gpu/cuda/cuq*.cu` | `config/make.gpu_cuda` | only CUDA |

The Fortran part is shared. The equations are written out in both, so a change to the
physics must be made in both.

## Build

    cd source
    make sys=gpu_kokkos builddir=build_gpu bindir=../bin_gpu
    make sys=gpu_cuda builddir=build_cuda bindir=../bin_cuda

Add `GPU_SINGLE=1` for single precision plasma particles, in a build directory of its own.

The two files in `config` have the settings (Kokkos path, GPU architecture, CUDA path).
Use a build directory for each version, because the CPU build uses `build`. Without `IF_GPU`
in the configuration file nothing in this directory is compiled.

For a CPU test build, use a Kokkos installation without CUDA, and set `KK_CXX = mpicxx`,
`KK_OPTS = -O3 -std=c++20 -fopenmp -I$(KOKKOS_HOME)/include`, and keep `LINKER = mpif90`
with `-lkokkoscore -lstdc++ -ldl` added to `LDF`.

## Run

In the `simulation` section of `qpinput.json`:

    "nodes" : [1, 4],
    "algorithm" : "gpu"

and `mpirun -np 4 qpad.e` for 4 GPUs. The first number of `nodes` must be 1. If a node has
more processes than GPUs, the GPUs are shared (useful for tests only).

Optional parameters, also in `simulation`:

| Name | Default | Meaning |
|---|---|---|
| `gpu_tile` | 8 | radial cells per particle tile |
| `gpu_chunk` | 256 | plasma particles per team (block of threads) in the deposit |
| `gpu_reorder` | 16 | slices between two reorderings of the particle arrays |
| `gpu_local_background` | false | background as in the CPU code, see below |

`"if_timing" : true` adds fences around the kernels to time them, which slows the code
down. Turn it off for production runs.

## What is supported

| | |
|---|---|
| Plasma species | `robust`, `standard`, `robust_pgc`, `standard_pgc`, smoothing, any number of modes |
| Beams | `reduced`, `boris`, spin |
| Lasers | yes |
| Output, restart | all of the CPU code |
| Neutrals (ionization), subcycling, POPAS | no |

## How it works

| File | Contents |
|---|---|
| `simulation_gpu_class.f03` | time loop and MPI, follows `run_simulation` |
| `gpu_interface.f03` | Fortran interfaces |
| `kkqpad.h` | arrays and data layout |
| `kkqfield.cpp` | field solvers and slices |
| `kkqplasma.cpp` | plasma particles |
| `kkqbeam.cpp` | beam particles |
| `kkqlaser.cpp` | laser envelope |

- Initialization, plasma injection and output use the original CPU code. All other data
  stay on the GPU, and are copied to the host only for messages and at output steps.
- Messages go through pinned host memory. A stage sends e and b of its first slice back
  as soon as that slice is done, because the previous stage waits for them.
- The deposit follows the tiled scheme of the PIC skeleton codes. Particles are sorted into
  tiles in r after each push. A team deposits into its scratch (shared) memory, then adds
  the tile to the global array. Teams take equal numbers of particles, not one tile each,
  because in the blowout regime most of the electrons can be in a few tiles.
- Hypre is replaced by parallel cyclic reduction with precomputed coefficients. All modes
  are solved in one kernel. The laser uses the same method as `fpcr_penta_class`, so as in
  the CPU code the number of radial cells must be a power of 2 with lasers.

### The CUDA version

| File | Contents |
|---|---|
| `cuda/cuqpad.h` | arrays, loops, data layout |
| `cuda/cuqfield.cu` | memory, field solvers and slices |
| `cuda/cuqplasma.cu` | plasma particles |
| `cuda/cuqbeam.cu` | beam particles |
| `cuda/cuqlaser.cu` | laser envelope |

The methods are those above, with these differences:

- All kernels run in order on the default stream without waiting. The host waits once per
  predictor-corrector iteration (residual) and once per sort (number of particles).
- The residual is written directly to pinned host memory and the host takes the maximum.
- The tridiagonal and laser systems are solved in shared memory if they fit in 48 KB (up
  to 2944 radial cells, and 1536 with lasers), otherwise in global memory.
- `loop("name", a, b, [=] __device__ (int i) {...})` is a simple loop, and
  `CUQ_LAUNCH` starts the kernels that use shared memory.

`source/gpu/Makefile` lists the Kokkos kernels. `config/make.gpu_cuda` replaces that list and
has the rule for `.cu` files.

## Differences from the CPU code

1. **Background with several stages.** The CPU code makes the neutralizing background of
   every stage from particles injected by that stage. With random angles these are not the
   particles that arrive from the first stage, so the m > 0 modes do not cancel. Here the
   first stage sends its background along. `gpu_local_background` restores the CPU behavior.
2. **`standard` and `standard_pgc` pushers.** `interp_psi_part2d` does not advance the
   particle index `pp`, so only one particle in 1024 gets its psi. Here all get it.
3. **Laser modes m > 0.** `set_grad_field_laser` uses the loop index `i` after the loop for
   the values on the axis, which stores them in cell nr+1. Here they go to cell 1.
4. **Several species with a laser.** `deposit_chi` divides the sum of the species by r after
   each species. Here each species is divided once.

## Other computers

`config/make.gpu_kokkos` has the paths of TP12. They can be changed on the command line:

    make sys=gpu_kokkos builddir=build_gpu KOKKOS_HOME=... CUDA_ARCH=sm_80 CUDAHOME=... \
      OMPI_CXX=g++ HYPRE_LIB=... JSON_HOME=... HDF5_INC=... HDF5_LIB=... CXX_LIB=-lstdc++

`CUDA_ARCH` must be the one Kokkos was built for: `sm_70` (V100), `sm_80` (A100) or `sm_90`
(H100). `make.gpu_cuda` uses the same names, with `CUDA_HOST_CXX=g++` instead of `OMPI_CXX`,
`MPI_INC=-I...` if `mpicxx --showme:incdirs` does not work, and no `KOKKOS_HOME`; any
`CUDA_ARCH` can be chosen. `KK_STD=c++17` is needed for Kokkos 4. `config/make.tp12_cpu` is for the CPU version.

## Timing

    python3 gpu/test/timing.py --cpu build_cpu/qpad.e --gpu build_gpu/qpad.e --cores 6

Several GPU versions can be given, `--gpu build_gpu/qpad.e build_cuda/qpad.e`, and are
compared with the first one. `--gpus 1,2,4,8` tries several numbers of GPUs, `--cases medium,large` chooses the cases
and `--mpirun srun` is for Slurm. The times leave out filling the pipeline, so they are for
runs with many more 3D steps than GPUs.

## Checking a new installation

`test/qpinput.json` is a small beam-driven case. Run it once as it is and once with
`"algorithm" : "standard"`, with one process each and in separate directories, then:

    python3 compare.py cpu_run gpu_run

In double precision the differences should be about 1e-9 or less, and about 1e-4 with
`GPU_SINGLE`. If m > 0 is used with more than one stage, set `gpu_local_background` to
true for this comparison.

The predictor-corrector iteration can be unstable on coarse grids, in both versions.
`relax_fac` (default 1e-3) is in units of the grid, so its effect is proportional to
1/dr**2. Raise it if dr is larger than about 0.04.
