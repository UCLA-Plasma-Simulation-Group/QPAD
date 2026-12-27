# Modules for QPAD on Perlmutter. Use:  source gpu/perlmutter/env.sh
# Needed in every new shell, to build and to run.
module load gpu
module load PrgEnv-gnu
module load cudatoolkit craype-accel-nvidia80
module load cray-hdf5-parallel
module load cmake

export QPAD_LIBS=${QPAD_LIBS:-$HOME/qpad_libs}
# QPAD sends messages from host memory, so it does not need GPU-aware MPI
export MPICH_GPU_SUPPORT_ENABLED=0
export HDF5_USE_FILE_LOCKING=FALSE
