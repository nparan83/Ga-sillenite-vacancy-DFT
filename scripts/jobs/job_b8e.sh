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
HO=$(grep 'highest occupied, lowest unoccupied' run.out | tail -1 | awk '{print $(NF-1)}')
EMIN=$(python3 -c "print($HO-1.0)"); EMAX=$(python3 -c "print($HO+0.05)")
printf "&INPUTPP\n prefix='%s', outdir='./out', filplot='elf.dat', plot_num=8\n/\n&PLOT\n iflag=3, output_format=6, fileout='elf.cube'\n/\n" $1 > pp_elf.in
printf "&INPUTPP\n prefix='%s', outdir='./out', filplot='ild.dat', plot_num=10, emin=%s, emax=%s\n/\n&PLOT\n iflag=3, output_format=6, fileout='ild.cube'\n/\n" $1 $EMIN $EMAX > pp_ild.in
mpirun pp.x -in pp_elf.in > pp_elf.out; mpirun pp.x -in pp_ild.in > pp_ild.out
[ -s elf.cube ] && [ -s ild.cube ] && rm -f out/*.wfc[0-9]* out/*.save/wfc* elf.dat ild.dat && echo "temizlik: tamam"
