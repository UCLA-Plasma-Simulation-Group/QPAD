# QPAD on Perlmutter GPU nodes

Written for the default modules of late 2026 (CUDA 13.2, GCC 14).

## 1. Modules (in every new shell)

    cd QPAD/source
    source gpu/perlmutter/env.sh

## 2. Libraries (once, on a login node)

    mkdir -p $QPAD_LIBS/src && cd $QPAD_LIBS/src

    # json-fortran 6.3.0
    git clone --depth 1 -b 6.3.0 https://github.com/jacobwilliams/json-fortran $QPAD_LIBS/json-fortran
    cmake -S $QPAD_LIBS/json-fortran -B $QPAD_LIBS/json-fortran/build \
      -DCMAKE_Fortran_COMPILER=ftn -DSKIP_DOC_GEN=TRUE -DCMAKE_POLICY_VERSION_MINIMUM=3.5
    make -C $QPAD_LIBS/json-fortran/build jsonfortran-static

    # Hypre (CPU version, the GPU kernels do not use it)
    git clone --depth 1 -b v2.32.0 https://github.com/hypre-space/hypre
    (cd hypre/src && ./configure --prefix=$QPAD_LIBS/hypre --without-superlu CC=cc CXX=CC FC=ftn \
      && make -j 8 && make install)

    # Kokkos, only for the Kokkos version
    git clone --depth 1 -b 5.2.2 https://github.com/kokkos/kokkos
    export NVCC_WRAPPER_DEFAULT_COMPILER=g++
    cmake -S kokkos -B kokkos/build -DCMAKE_CXX_COMPILER=$PWD/kokkos/bin/nvcc_wrapper \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=20 -DCMAKE_INSTALL_PREFIX=$QPAD_LIBS/kokkos \
      -DKokkos_ENABLE_CUDA=ON -DKokkos_ENABLE_SERIAL=ON \
      -DKokkos_ARCH_AMPERE80=ON -DKokkos_ARCH_ZEN3=ON
    cmake --build kokkos/build -j 8 --target install

## 3. QPAD (back in QPAD/source)

    make sys=perlmutter GPU=cuda   builddir=build_cuda   bindir=../bin_cuda
    make sys=perlmutter GPU=kokkos builddir=build_kokkos bindir=../bin_kokkos
    make sys=perlmutter GPU=none   builddir=build_cpu    bindir=../bin_cpu

## 4. Timing, on an interactive node

    salloc -N 1 -C gpu -q interactive -t 1:00:00 --gpus-per-node=4 -A mXXXX_g
    bash gpu/perlmutter/time_qpad.sh

`CPU=1 bash gpu/perlmutter/time_qpad.sh` also times the CPU version. The other settings are
at the top of the script. Results go to `$SCRATCH/qpad_timing/<job>/timing.txt`.
