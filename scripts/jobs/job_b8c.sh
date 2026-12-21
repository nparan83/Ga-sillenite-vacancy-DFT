#!/bin/bash
#SBATCH -A nparan
#SBATCH -p barbun
#SBATCH -N 1
#SBATCH --ntasks=40
#SBATCH --time=0-12:00:00
#SBATCH -o slurm-%j.out
module purge
module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0
cd /arf/scratch/nparan/SilenitB/08_b8/$1 || exit 1
export OMP_NUM_THREADS=1
mpirun -np $SLURM_NTASKS pw.x -nk 4 -inp $1.scf.in > $1.nscf.out 2> $1.nscf.err
grep -q 'JOB DONE' $1.nscf.out || { echo "### nscf bitmedi, dosyalar korunuyor"; exit 1; }
export OMP_NUM_THREADS=$SLURM_NTASKS
~/lobster/lobster-6.0.0 > lobster.log 2>&1
if [ -s ICOHPLIST.lobster ]; then rm -f out/*.save/wfc* out/*.wfc*; echo "$1 tamam, wfc silindi"; else echo "### LOBSTER hatasi, wfc korunuyor"; fi
