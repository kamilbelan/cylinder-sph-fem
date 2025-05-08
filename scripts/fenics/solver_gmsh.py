from dolfin import *
import ufl
import numpy as np
from my_gmsh_mesh import read_xdmf_mesh
import parallel_evaluation as pe

parameters["std_out_all_processes"] = False
parameters['form_compiler']['representation'] = 'uflacs'
parameters['form_compiler']['optimize'] = True

def flow_around_cylinder(mb):
    mesh, bndry = read_xdmf_mesh()

    Ep = FiniteElement("CG", mesh.ufl_cell(), 1)
    Ev = VectorElement("CG", mesh.ufl_cell(), 2)
    W = FunctionSpace(mesh, MixedElement([Ev, Ep]))

    noslip = Constant((0, 0))
    bc_walls = DirichletBC(W.sub(0), noslip, bndry, 3)
    bc_cylinder = DirichletBC(W.sub(0), noslip, bndry, 5)
    v_in = Expression(("0.1 * 4.0 * x[1] * (0.41 - x[1]) / ( 0.41 * 0.41 )", "0.0"), degree=2)
    bc_in = DirichletBC(W.sub(0), v_in, bndry, 1)
    bcs = [bc_cylinder, bc_walls, bc_in]

    n = FacetNormal(mesh)
    I = Identity(mesh.geometry().dim())
    ds = Measure("ds", subdomain_data=bndry)
    nu = Constant(0.001)

    v, q = TestFunctions(W)
    w = Function(W)
    u, p = split(w)

    T = -p*I + 2.0*nu*sym(grad(u))
    F = inner(T, grad(v))*dx - q*div(u)*dx + inner(grad(u)*u, v)*dx
    J = derivative(F, w)

    begin(f"Solving problem of size: {W.dim()}")
    problem = NonlinearVariationalProblem(F, w, bcs, J)
    solver = NonlinearVariationalSolver(problem)
    solver.parameters['newton_solver']['linear_solver'] = 'mumps'
    solver.parameters['newton_solver']['absolute_tolerance'] = 1e-12
    solver.parameters['newton_solver']['relative_tolerance'] = 1e-12
    solver.parameters['newton_solver']['maximum_iterations'] = 80
    solver.solve()
    end()

    force = dot(T, n)
    D = -(force[0]/0.002)*ds(5)
    L = -(force[1]/0.002)*ds(5)
    drag = assemble(D)
    lift = assemble(L)
    info(f"drag = {drag:.6e}    lift = {lift:.6e}")

    pa1 = pe.parallel_eval(w.sub(1, deepcopy=False), (0.15, 0.2))
    pa2 = pe.parallel_eval(w.sub(1, deepcopy=False), (0.25, 0.2))
    p_diff = pa1 - pa2
    info(f"p_diff = {p_diff:.6e}")

    ref_drag = 5.57953523384
    ref_lift = 0.010618948146
    ref_p_diff = 0.11752016697
    refF = sqrt(ref_drag**2 + ref_lift**2)

    err_drag = abs(drag - ref_drag)/refF
    err_lift = abs(lift - ref_lift)/refF
    err_p_diff = abs(p_diff - ref_p_diff)/ref_p_diff
    info(f"err drag= {err_drag:.6e}    err lift= {err_lift:.6e}")

    return w, W.dim(), err_drag, err_lift, err_p_diff

if __name__ == "__main__":
    mesh_bundle = read_xdmf_mesh()
    result = flow_around_cylinder(mesh_bundle)
    print(result[2:])

