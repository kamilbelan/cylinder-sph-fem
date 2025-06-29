#!/bin/bash -l
#SBATCH --job-name=firedrake_job
#SBATCH --output=firedrake.%j.out
#SBATCH --error=firedrake.%j.err
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH --partition=express3
#SBATCH --mail-type=ALL
#SBATCH --mail-user=belank@karlin.mff.cuni.cz

echo "=== JOB START $(date) on $(hostname) ==="

module load firedrake/master

srun python firedrake_ns_cylinder.py

echo "=== JOB END $(date) ==="
