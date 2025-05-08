import sys, os
import numpy as np
from dolfin import *
import mshr


def py_snap_boundary(mesh, sub_domain):
    boundary = BoundaryMesh(mesh,"exterior")
    dim = mesh.geometry().dim()
    x = boundary.coordinates()
    for i in range(0,boundary.num_vertices()):
        sub_domain.snap(x[i,:])
    ALE.move(mesh,boundary)


# Define domain
center = Point(0.2, 0.2)
radius = 0.05
L = 2.2
W = 0.41

def generate(n=0):
    begin("Generating meshes...")

    # Build mesh
    geometry= mshr.Rectangle(Point(0.0,0.0), Point(L, W)) - mshr.Circle(center, radius, 10)
    mesh = mshr.generate_mesh(geometry, 10)

    mesh.init()
    
    class Cylinder(SubDomain):
        def snap(self, x):
            r = sqrt((x[0] - center[0])**2 + (x[1] - center[1])**2)
            if r <= radius:
                x[0] = center[0] + (radius / r)*(x[0] - center[0])
                x[1] = center[1] + (radius / r)*(x[1] - center[1])
        def inside(self, x, on_boundary):
            r = sqrt((x[0] - center[0])**2 + (x[1] - center[1])**2)
            return( (r<=2.0*radius) and on_boundary )
                
    cylinder=Cylinder()

    def mark_bndry(mesh):
        # Construct facet markers
        bndry = MeshFunction("size_t", mesh, mesh.topology().dim()-1, 0)
        for f in facets(mesh):
            if f.exterior():
                mp = f.midpoint()
                if near(mp[0], 0.0): bndry[f] = 1  # inflow
                elif near(mp[0], L): bndry[f] = 2  # outflow
                elif near(mp[1], 0.0) or near(mp[1], W): bndry[f] = 3  # walls
        return(bndry)

    bndry=mark_bndry(mesh)
    cylinder.mark(bndry, 5)

    meshes=[(mesh,bndry)]
    
    parameters["refinement_algorithm"] = "plaza_with_parent_facets"
    for k in range(n):
        info("refinement level {}".format(k))
        cf = MeshFunction('bool', mesh, mesh.topology().dim(), False)
        for c in cells(mesh):
            #if c.midpoint().distance(center)<0.06 : cf[c]=True  # perform just local refinement
            cf[c]=True

        mesh=refine(mesh,cf)
        py_snap_boundary(mesh,cylinder)
        #mesh.snap_boundary(cylinder, False)
        bndry=mark_bndry(mesh)
        cylinder.mark(bndry, 5)
        meshes.append((mesh,bndry))

    end()


    return(meshes)

def read_from_xml(name):
    mesh = Mesh(name+'.xml')
    bd=None
    sd=None
    
    if os.path.isfile(name+"_facet_region.xml") :
        bd = MeshFunction("size_t", mesh, name+"_facet_region.xml")
        
    if os.path.isfile(name+"_physical_region.xml") :
        sd = MeshFunction("size_t", mesh, name+"_physical_region.xml")
            
    mesh.init()
    return((mesh,bd))

                                                            
if __name__ == "__main__":

    n= int(sys.argv[1]) if len(sys.argv)>1 else 0
    meshes=generate(n)

    # save meshes and boundary markers to xml files
    for i,m in enumerate(meshes):
        f=File("cylinder_mesh_L{}.xml".format(i))
        f.write(m[0])
        f=File("cylinder_mesh_L{}_facet_region.xml".format(i))
        f.write(m[1])

        # and for paraview
        with XDMFFile(f"cylinder_mesh_L{i}.xdmf") as f:
            f.write(m[1])
