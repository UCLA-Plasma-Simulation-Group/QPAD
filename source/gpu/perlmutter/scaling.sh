#!/bin/bash
#SBATCH -N 1
#SBATCH -C gpu
#SBATCH -q debug
#SBATCH -t 0:30:00
#SBATCH --gpus-per-node=4
#SBATCH -J qpad_scaling
#
# Strong scaling of QPAD on 1, 2, 3 and 4 GPUs of one Perlmutter node: the same
# problem is divided into 1 to 4 pipeline stages in xi, with one GPU per stage.
# Start it from the directory QPAD/source, in an interactive job:
#
#   salloc -N 1 -C gpu -q interactive -t 1:00:00 --gpus-per-node=4 -A mXXXX_g
#   bash gpu/perlmutter/scaling.sh
#
# or as a batch job:   sbatch -A mXXXX_g gpu/perlmutter/scaling.sh
#
# Settings, given in front of the command (VERSIONS="cuda" CASES=large bash ...):
#   VERSIONS  "cuda kokkos"   the ones that have been built are used
#   CASES     medium,large    small, medium, large
#   GPUS      1,2,3,4         must start with 1
#   STEPS     20              3D steps that are timed
if [ -z "$SLURM_JOB_ID" ]; then
   echo "Start an interactive job first:"
   echo "  salloc -N 1 -C gpu -q interactive -t 1:00:00 --gpus-per-node=4 -A mXXXX_g"
   exit 1
fi
src=$PWD
if [ ! -f "$src/gpu/test/timing.py" ]; then
   echo "Start this script from the directory QPAD/source"
   exit 1
fi
source gpu/perlmutter/env.sh

out=${OUT:-$SCRATCH/qpad_scaling/$SLURM_JOB_ID}
mkdir -p "$out" && cd "$out" || exit 1
rm -f summary.txt
found=0
for v in ${VERSIONS:-cuda kokkos}; do
   exe=$src/build_$v/qpad.e
   [ -x "$exe" ] || { echo "$v: not built, skipped"; continue; }
   found=1
   echo "Running $v ..."
   # every process sees the 4 GPUs, and QPAD gives each one its own
   python3 "$src/gpu/test/timing.py" --gpu "$exe" --gpus "${GPUS:-1,2,3,4}" \
      --cases "${CASES:-medium,large}" --steps "${STEPS:-20}" --dir "runs_$v" \
      --mpirun "srun -c 32 --cpu-bind=cores --gpus-per-node=4 --gpu-bind=none" \
      > "log_$v.txt" 2>&1 || { echo "$v failed:"; tail -5 "log_$v.txt"; }
   # speedup = t(1)/t(n), efficiency = speedup/n
   awk -v v="$v" '
      /: grid/ { printf "\n%s, %s\n%6s %14s %9s %11s\n", v, $0,
                 "GPUs", "s per 3D step", "speedup", "efficiency"; t1 = 0 }
      /s per 3D step/ { n = $1 == "GPU" ? 1 : $1; t = $(NF-4)
                 if (n == 1) t1 = t
                 if (t1 > 0 && t > 0)
                    printf "%6d %14.3f %8.2fx %10.0f%%\n", n, t, t1/t, 100*t1/t/n }
   ' "log_$v.txt" | tee -a summary.txt
done
[ $found = 1 ] || { echo "Build QPAD first, see gpu/perlmutter/README.md"; exit 1; }
echo
echo "Results are in $out/summary.txt"
