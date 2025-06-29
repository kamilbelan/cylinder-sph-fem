#
# na karlinske cluster pouzit modul "firedrake/master"
#

from firedrake import *
import netgen
from netgen.geom2d import SplineGeometry, CSG2d, Circle, Rectangle
import numpy as np
import time
import csv

from mpi4py import MPI
print(f"Running Firedrake on {MPI.COMM_WORLD.Get_size()} MPI ranks.")
from petsc4py import PETSc
PETSc.Sys.Print(f"{PETSc.Sys.getVersionInfo()=}")

comm = PETSc.COMM_WORLD
rank = PETSc.COMM_WORLD.Get_rank()
print_= print
print = PETSc.Sys.Print


# solver parameters
lu = {
    "snes_type": "newtonls",
    "snes_monitor": "",
    "snes_converged_reason": "",
    "snes_max_it": 100,
    "snes_rtol": 1e-10,
    "snes_atol": 1e-10,
    "snes_linesearch_type": "bt",
    "ksp_type": "preonly",
    "pc_type": "lu",
    "pc_factor_mat_solver_type": "mumps"
}


# make mesh
def make_mesh(h=0.1, degree=2):
    #
    # h - desired uniform mesh size
    # degree - desired polynomila degree approximation for the boundary
    #

    labels = {}
    ngmesh = netgen.libngpy._meshing.Mesh(2)

    if COMM_WORLD.rank == 0:
        geo = CSG2d()
        circle = Circle(center=(0.2,0.2), radius=0.05, bc="circle")
        rect = Rectangle(pmin=(0,0), pmax=(2.2,0.41), bc="pipe", bottom="b", left="l", top="t", right="r")
        geo.Add(rect-circle)
        ngmesh = geo.GenerateMesh(maxh=h)
        labels['circle'] = [i+1 for i, name in enumerate(ngmesh.GetRegionNames(codim=1)) if name in ["circle"]]
        labels['wall'] = [i+1 for i, name in enumerate(ngmesh.GetRegionNames(codim=1)) if name in ["b", "t"]]
        labels['inflow'] = [i+1 for i, name in enumerate(ngmesh.GetRegionNames(codim=1)) if name in ["l"]]
        labels['outflow'] = [i+1 for i, name in enumerate(ngmesh.GetRegionNames(codim=1)) if name in ["r"]]

    mesh_tmp = Mesh(ngmesh,comm=COMM_WORLD)
    mesh = Mesh(mesh_tmp.curve_field(degree))
    labels = COMM_WORLD.bcast(labels, root=0)

    print(f'MESH: {labels=}')
    print(f'{mesh.exterior_facets.unique_markers=}')
    #VTKFile("output/bench_mesh.pvd").write(mesh)
    return(mesh, labels)

# solve steady benchmark problem using Taylor-Hood finite elements degree k
def solve_bench(mesh, labels, degree=1):
    V = VectorFunctionSpace(mesh, "CG", degree)
    Q = FunctionSpace(mesh, "CG", degree-1)
    W = MixedFunctionSpace([V, Q])
    print(f"Degrees of freedom: {W.dim()} {[Z.dim() for Z in W]}")

    w, w_ = Function(W), TestFunction(W)
    (v, p) = split(w)
    (v_, p_) = split(w_)

    x, y = SpatialCoordinate(mesh)

    # No-slip boundary condition for velocity on walls and cylinder
    noslip = Constant((0, 0))
    bcv_walls = DirichletBC(W.sub(0), noslip, labels["wall"])
    bcv_cylinder = DirichletBC(W.sub(0), noslip, labels["circle"])

    # Inflow boundary condition for velocity
    U=0.3
    Width=0.41
    v_in = as_vector([4.0*U*y*(Width-y)/(Width*Width), 0.0])
    bcv_in = DirichletBC(W.sub(0), v_in, labels["inflow"])

    # Collect boundary conditions
    bcs = [bcv_cylinder, bcv_walls, bcv_in]

    n = FacetNormal(mesh)
    gdim = mesh.geometric_dimension()
    tdim = mesh.topological_dimension()
    d=tdim
    I = Identity(d)

    nu = Constant(0.001)

    def T(p,v): return (-p*I + 2*nu*sym(grad(v)))

    # steady Navier-Stokes equations
    F = inner(T(p,v),grad(v_))*dx + inner(grad(v)*v,v_)*dx + div(v)*p_*dx 

    solve(F == 0, w, bcs, solver_parameters=lu)

    v, p = w.subfunctions
    v.rename("v", "velocity")
    p.rename("p", "pressure")

    # reference drag/lift values
    # https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html
    ref_drag=5.57953523384
    ref_lift=0.010618948146
    refF=np.sqrt( ref_drag**2 + ref_lift**2 )

    #T= -p*I + 2*mu*sym(grad(v))
    force = dot(T(p,v), n)
    D = [-assemble((force[0]/0.002)*ds(i)) for i in labels['circle']]
    L = [-assemble((force[1]/0.002)*ds(i)) for i in labels['circle']]
    drag = sum(D)
    lift = sum(L)
    err_drag, err_lift = np.abs(drag - ref_drag)/ref_drag, np.abs(lift-ref_lift)/ref_lift
    print(f"{drag=:e}    {lift=:e}   {err_drag=:e}  {err_lift=:e}")
    DOF = W.dim()
    return(r,DOF,drag,lift,err_drag,err_lift)


##################################################################

# file for paraview
#viz_file=VTKFile("output/bench_flow.pvd", adaptive=True)

# polynomial degree
k=2

# loop over mesh sizes
rs = [0.0013]
#rs = [0.0013, 0.0016, 0.002, 0.0022, 0.0026, 0.0031, 0.0039]
results = []

for r in rs:
    mesh, labels = make_mesh(h=r * 2.0 * 0.05, degree=k)

    start = time.time()
    r,DOF,drag, lift, err_drag, err_lift, = solve_bench(mesh, labels, degree=k)
    cpu_time = time.time() - start

    results.append({
        "r": r,
        "DOF": DOF,
        "cpu_time": cpu_time,
        "drag": drag,
        "lift": lift,
        "err_drag": err_drag,
        "err_lift": err_lift,
    })

with open("test.csv", "w", newline="") as csvfile:
    fieldnames = ["r", "DOF", "cpu_time", "drag", "lift", "err_drag", "err_lift"]
    writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

    writer.writeheader()
    for row in results:
        writer.writerow(row)
#viz_file.write(v,p)
