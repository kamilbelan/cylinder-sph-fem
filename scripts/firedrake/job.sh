#!/bin/bash -l
#SBATCH --job-name=firedrake_cylinder
#SBATCH --output=firedrake_cylinder.%j.out
#SBATCH --error=firedrake_cylinder.%j.err

### MPI parallel job: adjust NTASKS to however many ranks you want
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1      ### Python+MPI typically uses 1 core per rank
#SBATCH --time=02:00:00        ### walltime hh:mm:ss
#SBATCH --partition=express3
#SBATCH --mail-type=ALL
#SBATCH --mail-user=belank@karlin.mff.cuni.cz

echo "=== JOB START $(date) on $(hostname) ==="
echo "Running on $SLURM_NTASKS MPI ranks"

### load your Firedrake stack:
module load firedrake/master

### show versions for debug:
python - <<'EOF'
import firedrake, netgen, mpi4py, petsc4py
import numpy as np
from petsc4py import PETSc
PETSc.Sys.Print("PETSc version:", PETSc.Sys.getVersionInfo())
print("Firedrake:", firedrake.__version__)
print("mpi4py:", mpi4py.__version__, "petsc4py:", petsc4py.__version__)
EOF

echo "--- launching MPI job ---"

srun --mpi=pmix \
     python firedrake_ns_cylinder.py

echo "=== JOB END $(date) ==="

