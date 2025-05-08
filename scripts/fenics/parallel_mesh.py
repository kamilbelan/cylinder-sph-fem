import sys, os
from dolfin import *
import numpy as np

parameters["std_out_all_processes"] = False

import mymesh

n= int(sys.argv[1]) if len(sys.argv)>1 else 0

# generate mesh
meshes = mymesh.generate(n)

comm = MPI.comm_world
rank = MPI.rank(comm)
    
# save parallel mesh for paraview
with XDMFFile("cylinder_mesh.xdmf") as f:
    mesh=meshes[-1][0]
    cpuid=MeshFunction("size_t", mesh, mesh.topology().dim(), rank) 
    f.write(cpuid)

    
