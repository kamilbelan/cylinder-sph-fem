from fenics import *
import numpy as np

comm=MPI.comm_world

def parallel_eval(f, x):
    mesh = f.function_space().mesh()
    bb = mesh.bounding_box_tree()

    p=Point(x)
    value=np.array([0.0])
    ic=0
    cf=bb.compute_first_entity_collision(p)
    inside= cf < mesh.num_cells()
    if inside :
        f.eval_cell(value,x,Cell(mesh,cf))
        ic=1
        
    v= MPI.sum(comm, value) / MPI.sum(comm, ic)
    return(v)
