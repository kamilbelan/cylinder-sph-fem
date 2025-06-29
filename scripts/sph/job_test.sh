#!/bin/bash -l
#SBATCH --job-name=test_job
#SBATCH --output=test.%j.out
#SBATCH --error=test.%j.err

#SBATCH --ntasks=1
#SBATCH --cpus-per-task=14
#SBATCH --time=3:00:00
#SBATCH --partition=express3

#SBATCH --mail-type=ALL
#SBATCH --mail-user=belank@karlin.mff.cuni.cz

echo "=== JOB START $(date) on $(hostname) ==="

module load julia/1.9.1
module load spack-bin-julia/.1.9.1-gcc9.4.0-uzbijvaynhque2ch

export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Running on $(hostname) with $JULIA_NUM_THREADS threads"
echo "Julia binary: $(which julia)"

# cd /path/to/your/julia/project

julia -t $JULIA_NUM_THREADS job_test.jl

echo "=== JOB END $(date) ==="

