#!/bin/bash
#SBATCH -A nparan
#SBATCH -p hamsi
#SBATCH -N 1
#SBATCH -n 56
#SBATCH -o slurm-%j.out
export OMP_NUM_THREADS=1
module purge
module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0
cd /arf/scratch/nparan/SilenitB/08_b8/$1 || exit 1
[ -s run.out ] && { echo "### run.out var -> DUR"; exit 1; }
mpirun pw.x -npool 2 -in run.in > run.out
grep -q 'JOB DONE' run.out || { echo "### scf bitmedi"; exit 1; }
mpirun projwfc.x -in proj.in > proj.out
grep -q 'JOB DONE' proj.out && rm -f out/*.wfc[0-9]* out/*.save/wfc* && echo "temizlik: tamam"
