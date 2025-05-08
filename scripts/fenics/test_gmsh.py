import sys, os
import numpy as np

import petsc4py
petsc4py.init(sys.argv)
from dolfin import *

comm = MPI.comm_world
rank = MPI.rank(comm)

parameters["std_out_all_processes"] = False

import ns_solver
import mymesh

# create sequence of 5 refined meshes (0..4)
meshes=mymesh.generate(4)

name="benchmark"
# open files for paraview solutions
ufile = XDMFFile("results_{0:s}/u.xdmf".format(name))
pfile = XDMFFile("results_{0:s}/p.xdmf".format(name))

# Call solver for all meshes
results = [ ns_solver.flow_around_cylinder(m) for m in meshes ]

solutions = list(zip(*results))[0]
results=np.array(list(zip(*results))[1:]).T

# Save solution for paraview inspection
for i,w in enumerate(solutions) :
    u, p = w.split()
    u.rename("u", "velocity")
    p.rename("p", "pressure")
    ufile.write(u,i)
    pfile.write(p,i)

    
if rank == 0 :
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    
    plt.loglog(results[:,0], results[:,2], 'o-', label='lift')
    plt.loglog(results[:,0], results[:,1], 'x-', label='drag')
    plt.loglog(results[:,0], results[:,3], '*-', label='pressure diff')
    plt.title('flow around cylinder benchmark')
    plt.xlabel('problem size')
    plt.ylabel('relative error')
    plt.legend(loc=1)
    plt.savefig('graph_{}.pdf'.format(name), bbox_inches='tight')
