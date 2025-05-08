# !ORIGINAL WORK BY DR. JAROSLAV HRON!

from dolfin import *
import ufl
import numpy as np

parameters["std_out_all_processes"] = False

# Use UFLACS to speed-up assembly and limit quadrature degree
parameters['form_compiler']['representation'] = 'uflacs'
parameters['form_compiler']['optimize'] = True
#parameters['form_compiler']['quadrature_degree'] = 4

def flow_around_cylinder(mb):

    mesh, bndry = mb
    # Define finite elements - Taylor Hood
    Ep = FiniteElement("CG",mesh.ufl_cell(),1)
    Ev = VectorElement("CG",mesh.ufl_cell(),2)
    
    # Build function spaces (Taylor-Hood)
    W = FunctionSpace(mesh,MixedElement([Ev, Ep]))
    
    # No-slip boundary condition for velocity on walls and cylinder - boundary id 3
    noslip = Constant((0, 0))
    bc_walls = DirichletBC(W.sub(0), noslip, bndry, 3)
    bc_cylinder = DirichletBC(W.sub(0), noslip, bndry, 5)

    # Inflow boundary condition for velocity - boundary id 1
    v_in = Expression(("0.1 * 4.0 * x[1] * (0.41 - x[1]) / ( 0.41 * 0.41 )", "0.0"), degree=2)
    bc_in = DirichletBC(W.sub(0), v_in, bndry, 1)
    
    # Collect boundary conditions
    bcs = [bc_cylinder, bc_walls, bc_in]
    
    # Facet normal, identity tensor and boundary measure
    n = FacetNormal(mesh)
    I = Identity(mesh.geometry().dim())
    ds = Measure("ds", subdomain_data=bndry)
    nu = Constant(0.001)

    v, q = TestFunctions(W)
    w = Function(W)
    u, p = split(w)

    # Define variational forms
    T = -p*I + 2.0*nu*sym(grad(u))

    # Newton method
    F = inner(T, grad(v))*dx - q*div(u)*dx + inner(grad(u)*u, v)*dx
    J = derivative(F,w)

    begin("Solving problem of size: {0:d}".format(W.dim()))
    problem=NonlinearVariationalProblem(F,w,bcs,J)
    solver=NonlinearVariationalSolver(problem)
    solver.parameters['newton_solver']['linear_solver'] = 'mumps'
    solver.parameters['newton_solver']['absolute_tolerance'] = 1e-12
    solver.parameters['newton_solver']['relative_tolerance'] = 1e-12
    solver.parameters['newton_solver']['maximum_iterations'] = 80
    solver.solve()
    end()
    
    # Report drag and lift
    force = dot(T, n)
    D = -(force[0]/0.002)*ds(5)
    L = -(force[1]/0.002)*ds(5)
    drag = assemble(D)
    lift = assemble(L)
    info("drag= {0:e}    lift= {1:e}".format(drag , lift))

    # Report pressure difference
    a_1 = Point(0.15, 0.2)
    a_2 = Point(0.25, 0.2)
    p = w.sub(1, deepcopy=False)
    #p_diff = p(a_1) - p(a_2)

    import parallel_evaluation as pe
    pa1=pe.parallel_eval(p, (0.15, 0.2))
    pa2=pe.parallel_eval(p, (0.25, 0.2))
    p_diff = pa1 - pa2
    info("p_diff = {0:e}".format(p_diff))

    ref_drag=5.57953523384
    ref_lift=0.010618948146
    ref_p_diff=0.11752016697
    refF=sqrt( ref_drag**2 + ref_lift**2 )

    err_drag, err_lift = abs(drag - ref_drag)/refF, abs(lift-ref_lift)/refF
    err_p_diff = abs(p_diff-ref_p_diff)/ref_p_diff

    info("err drag= {0:e}    err lift= {1:e}".format(err_drag , err_lift))
    return(w, W.dim(), err_drag, err_lift, err_p_diff)


if __name__ == "__main__":

    import my_mshr_mesh

    n= int(sys.argv[1]) if len(sys.argv)>1 else 0
        
    # generate mesh
    meshes = my_mshr_mesh.generate(n)

    for m in meshes : 
        result=flow_around_cylinder(m)
        print(result[2:])
 
