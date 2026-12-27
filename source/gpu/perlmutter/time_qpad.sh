#!/bin/bash
# Times QPAD on 1, 2 and 4 GPUs of one Perlmutter node. Run it inside an
# interactive job, from anywhere:
#
#   salloc -N 1 -C gpu -q interactive -t 1:00:00 --gpus-per-node=4 -A mXXXX_g
#   bash gpu/perlmutter/time_qpad.sh
#
# Settings, for example:  CASES=small STEPS=5 bash gpu/perlmutter/time_qpad.sh
#   GPUS   numbers of GPUs             (1,2,4)
#   CASES  small, medium, large        (small,medium,large)
#   STEPS  3D steps that are timed     (20)
#   CPU=1  also time build_cpu on 1 and 64 cores (small and medium)
src=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
if [ -z "$SLURM_JOB_ID" ]; then
   echo "Run this inside an interactive job:"
   echo "  salloc -N 1 -C gpu -q interactive -t 1:00:00 --gpus-per-node=4 -A mXXXX_g"
   exit 1
fi
source "$src/gpu/perlmutter/env.sh"

exe=()
for v in kokkos cuda; do
   [ -x "$src/build_$v/qpad.e" ] && exe+=("$src/build_$v/qpad.e")
done
if [ ${#exe[@]} -eq 0 ]; then
   echo "No GPU version found in $src/build_cuda or $src/build_kokkos"
   exit 1
fi

out=${OUT:-$SCRATCH/qpad_timing/$SLURM_JOB_ID}
mkdir -p "$out" && cd "$out" || exit 1
{
   echo "Job $SLURM_JOB_ID, $(date)"
   nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
   # Every process sees all GPUs of the node, and QPAD gives each one its own.
   # 32 of the 128 hardware threads for each, as NERSC recommends for 4 processes.
   python3 "$src/gpu/test/timing.py" --gpu "${exe[@]}" --gpus "${GPUS:-1,2,4}" \
      --cases "${CASES:-small,medium,large}" --steps "${STEPS:-20}" --dir gpu_runs \
      --mpirun "srun -c 32 --cpu-bind=cores --gpus-per-node=4 --gpu-bind=none"
   if [ -n "$CPU" ]; then
      python3 "$src/gpu/test/timing.py" --cpu "$src/build_cpu/qpad.e" --cores 64 \
         --cases small,medium --steps 4 --dir cpu_runs \
         --mpirun "srun -c 2 --cpu-bind=cores"
   fi
} 2>&1 | tee timing.txt
echo "Results are in $out/timing.txt"
