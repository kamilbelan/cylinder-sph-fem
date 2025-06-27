#!/bin/bash

#SBATCH --job-name=cylinder_sph
#SBATCH --output=cylinder_sph.txt
#SBATCH --cpus-per-task=82
#SBATCH --time=12:00:00
#SBATCH -p express3
#SBATCH --mail-type=ALL
#SBATCH --mail-user=belank@karlin.mff.cuni.cz
module load julia
julia -t 82 cylinder.jl
