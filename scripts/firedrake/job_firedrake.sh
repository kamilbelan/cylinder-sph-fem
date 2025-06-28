#!/bin/bash -l
#SBATCH --job-name=firedrake_job
#SBATCH --output=firedrake.%j.out
#SBATCH --error=firedrake.%j.err
#SBATCH --ntasks=12
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --partition=express3
#SBATCH --mail-type=ALL
#SBATCH --mail-user=belank@karlin.mff.cuni.cz

echo "=== JOB START $(date) on $(hostname) ==="

module load firedrake/master

# source ~/myenv/bin/activate

#cd /usr/users/belank/nmmo403/sph-x-fenics_nmmo403/scripts/firedrake

srun python firedrake_ns_cylinder.py

echo "=== JOB END $(date) ==="
