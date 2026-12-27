# Installing QPAD on Perlmutter (NERSC)

This guide builds the GPU versions of QPAD on Perlmutter, checks the results against the CPU
version, and runs them on up to 4 GPUs of one node. Each MPI process uses one GPU and is one
pipeline stage in xi.

| Version | Build option | Needs |
|---|---|---|
| CUDA | `GPU=cuda` | json-fortran, Hypre |
| Kokkos | `GPU=kokkos` | json-fortran, Hypre, Kokkos |
| CPU only | `GPU=none` | json-fortran, Hypre |

If you only want one GPU version, choose CUDA. It has the fewest dependencies.

> **Status:** written for the default modules of December 2026 (CUDA 13.2, CPE 26.03, GCC 14).
> These steps have not yet been confirmed by a complete build on Perlmutter.

## Before you start

You need a NERSC account and a project with GPU hours. In the commands below, replace
`mXXXX_g` with your GPU project (the names of GPU projects end in `_g`).

Do steps 1 to 4 on a login node.

## 1. Get QPAD

The GPU versions are on the branch `gpu-kokkos`:

```bash
cd $HOME
git clone -b gpu-kokkos https://github.com/UCLA-Plasma-Simulation-Group/QPAD
cd QPAD/source
```

## 2. Load the modules

```bash
source gpu/perlmutter/env.sh
```

Do this **in every new shell**, to build and to run. It loads the GNU compilers, CUDA, parallel
HDF5 and CMake, and sets `QPAD_LIBS`, the folder for the libraries (`$HOME/qpad_libs`).

Check that both commands show the same GCC version:

```bash
CC --version | head -1
g++ --version | head -1
```

## 3. Build the libraries

This is needed only once. MPI and HDF5 come from the modules.

```bash
mkdir -p $QPAD_LIBS/src
cd $QPAD_LIBS/src
```

### json-fortran

Use version 6.3.0.

```bash
git clone --depth 1 -b 6.3.0 https://github.com/jacobwilliams/json-fortran $QPAD_LIBS/json-fortran
cmake -S $QPAD_LIBS/json-fortran -B $QPAD_LIBS/json-fortran/build \
  -DCMAKE_Fortran_COMPILER=ftn -DSKIP_DOC_GEN=TRUE -DCMAKE_POLICY_VERSION_MINIMUM=3.5
make -C $QPAD_LIBS/json-fortran/build jsonfortran-static
```

### Hypre

The CPU version of Hypre is enough, because the GPU kernels have their own solvers.

```bash
git clone --depth 1 -b v2.32.0 https://github.com/hypre-space/hypre
cd hypre/src
./configure --prefix=$QPAD_LIBS/hypre --without-superlu CC=cc CXX=CC FC=ftn
make -j 8
make install
cd $QPAD_LIBS/src
```

### Kokkos (only for the Kokkos version)

```bash
git clone --depth 1 -b 5.2.2 https://github.com/kokkos/kokkos
export NVCC_WRAPPER_DEFAULT_COMPILER=g++
cmake -S kokkos -B kokkos/build \
  -DCMAKE_CXX_COMPILER=$PWD/kokkos/bin/nvcc_wrapper \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=20 \
  -DCMAKE_INSTALL_PREFIX=$QPAD_LIBS/kokkos \
  -DKokkos_ENABLE_CUDA=ON -DKokkos_ENABLE_SERIAL=ON \
  -DKokkos_ARCH_AMPERE80=ON -DKokkos_ARCH_ZEN3=ON
cmake --build kokkos/build -j 8 --target install
```

### Check

These files should exist (the last one only with Kokkos):

```bash
ls $QPAD_LIBS/json-fortran/build/lib/libjsonfortran.a
ls $QPAD_LIBS/hypre/lib/libHYPRE.a
ls $QPAD_LIBS/kokkos/lib*/libkokkoscore.a
```

## 4. Build QPAD

```bash
cd $HOME/QPAD/source
make sys=perlmutter GPU=cuda   builddir=build_cuda   bindir=../bin_cuda
make sys=perlmutter GPU=none   builddir=build_cpu    bindir=../bin_cpu
make sys=perlmutter GPU=kokkos builddir=build_kokkos bindir=../bin_kokkos   # optional
```

Do not use `make -j`. Each version needs its own `builddir`. The executables are
`build_cuda/qpad.e`, `build_cpu/qpad.e` and `build_kokkos/qpad.e`.

For single precision plasma particles, add `GPU_SINGLE=1` and use another `builddir`. The
settings are in `config/make.perlmutter`.

## 5. Check the results

Start an interactive job on one GPU node:

```bash
cd $HOME/QPAD/source
salloc -N 1 -C gpu -q interactive -t 1:00:00 --gpus-per-node=4 -A mXXXX_g
```

When it starts, run the same small problem with the CPU and the CUDA version:

```bash
source gpu/perlmutter/env.sh
export OMP_NUM_THREADS=1
Q=$PWD
T=$SCRATCH/qpad_check
mkdir -p $T/cpu $T/cuda
cp gpu/test/qpinput.json $T/cuda/
sed 's/"algorithm" *: *"gpu"/"algorithm" : "standard"/' gpu/test/qpinput.json > $T/cpu/qpinput.json

(cd $T/cpu  && srun -n 1 -c 32 --cpu-bind=cores $Q/build_cpu/qpad.e)
(cd $T/cuda && srun -n 1 -c 32 --cpu-bind=cores --gpus-per-node=4 --gpu-bind=none $Q/build_cuda/qpad.e)

module load python      # compare.py needs h5py and numpy
python3 gpu/test/compare.py $T/cpu $T/cuda
```

Each line shows an output quantity and its relative difference, which should be about 1e-9 in
double precision. **Do not use the GPU version for production until this check passes.**

## 6. Measure the speed

In the same interactive job, from `QPAD/source`:

```bash
CASES=small STEPS=5 bash gpu/perlmutter/scaling.sh    # quick test
bash gpu/perlmutter/scaling.sh                        # 1, 2, 3 and 4 GPUs
CPU=1 bash gpu/perlmutter/time_qpad.sh                # also CPU times on 1 and 64 cores
```

The results are saved in `$SCRATCH/qpad_scaling/<job>/summary.txt` and
`$SCRATCH/qpad_timing/<job>/timing.txt`.

## 7. Run your own simulation

In `qpinput.json`, set these two entries of `simulation`:

```json
"nodes" : [1, 4],
"algorithm" : "gpu",
```

- The first number in `nodes` must be 1, because a GPU holds the whole r grid.
- The second number is the number of pipeline stages, and so of GPUs and MPI processes. Choose
  it so that the number of xi slices can be divided by it.
- Neutrals (ionization) are not available in the GPU version.

Then submit a batch script from a folder in `$SCRATCH` that contains `qpinput.json`:

```bash
#!/bin/bash
#SBATCH -A mXXXX_g
#SBATCH -C gpu
#SBATCH -q regular
#SBATCH -t 2:00:00
#SBATCH -N 1
#SBATCH --gpus-per-node=4

source $HOME/QPAD/source/gpu/perlmutter/env.sh
export OMP_NUM_THREADS=1

srun -n 4 -c 32 --cpu-bind=cores --gpus-per-node=4 --gpu-bind=none \
  $HOME/QPAD/source/build_cuda/qpad.e
```

## Problems

| Message | What to do |
|---|---|
| `Load the modules first` | Run `source gpu/perlmutter/env.sh` in this shell |
| `libkokkoscore.a not found` | Build Kokkos (step 3), or use `GPU=cuda` |
| nvcc: unsupported GNU version | Try `module load gcc-native/13.2`, then rebuild the libraries and QPAD |
| `no GPU found on this node` | Request GPUs with `-C gpu --gpus-per-node=4` |
| Job request does not match any supported policy | Check `-C gpu`, `-q` and the project name after `-A` |
| Errors in Fortran `.mod` files or at the link after a module change | Delete the `build_*` folders and the libraries, and build again |

NERSC changes its default modules about twice a year. After such a change, rebuild the
libraries and QPAD. See the
[Perlmutter timeline](https://docs.nersc.gov/systems/perlmutter/timeline/) and
[running jobs](https://docs.nersc.gov/systems/perlmutter/running-jobs/).
