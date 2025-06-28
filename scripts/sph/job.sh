#!/bin/bash -l
#SBATCH --job-name=cylinder_sph
#SBATCH --output=cylinder_sph.txt

#SBATCH --ntasks=1                
#SBATCH --cpus-per-task=32      
#SBATCH --time=12:00:00
#SBATCH -p express3

#SBATCH --mail-type=ALL
#SBATCH --mail-user=belank@karlin.mff.cuni.cz

# load Julia
module load julia/1.9.1
module load spack-bin-julia/.1.9.1-gcc9.4.0-uzbijvaynhque2ch

# export thread count to Julia
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
echo "Running on $(hostname) with $SLURM_CPUS_PER_TASK threads"
echo "Julia binary: $(which julia)"
julia -t $JULIA_NUM_THREADS job.jl

