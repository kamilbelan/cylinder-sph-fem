import gmsh
import sys
import os
import meshio
import numpy as np

def generate_mesh(msh_name="bench_2D.msh"):
    gmsh.initialize()
    gmsh.model.add("benchmark")

    N = 4  # mesh density control
    L, W = 2.2, 0.41
    r, cx, cy = 0.05, 0.2, 0.2
    cl1 = W / N
    cl2 = 2 * r / N

    geometry = gmsh.model.occ
    geometry.addRectangle(0, 0, 0, L, W, tag=1)
    geometry.addDisk(cx, cy, 0, r, r, tag=2)
    geometry.cut([(2, 1)], [(2, 2)], removeObject=True, removeTool=True)

    gmsh.model.occ.synchronize()

    gmsh.model.addPhysicalGroup(2, [1], tag=1)  # fluid domain

    inflow = gmsh.model.getEntitiesInBoundingBox(-1e-2, -1e-2, -1e-2, 1e-2, W + 1e-2, 1e-2, 1)
    gmsh.model.addPhysicalGroup(1, [e[1] for e in inflow], tag=1)

    outflow = gmsh.model.getEntitiesInBoundingBox(L - 1e-2, -1e-2, -1e-2, L + 1e-2, W + 1e-2, 1e-2, 1)
    gmsh.model.addPhysicalGroup(1, [e[1] for e in outflow], tag=2)

    wall_bottom = gmsh.model.getEntitiesInBoundingBox(-1e-2, -1e-2, -1e-2, L + 1e-2, 1e-2, 1e-2, 1)
    wall_top = gmsh.model.getEntitiesInBoundingBox(-1e-2, W - 1e-2, -1e-2, L + 1e-2, W + 1e-2, 1e-2, 1)
    gmsh.model.addPhysicalGroup(1, [e[1] for e in wall_bottom + wall_top], tag=3)

    cylinder = gmsh.model.getEntitiesInBoundingBox(cx - r - 1e-2, cy - r - 1e-2, -1e-2,
                                                   cx + r + 1e-2, cy + r + 1e-2, 1e-2, 1)
    gmsh.model.addPhysicalGroup(1, [e[1] for e in cylinder], tag=5)

    gmsh.model.mesh.generate(2)
    gmsh.write(msh_name)
    gmsh.finalize()

def convert_msh_to_xdmf(msh_file="bench_2D.msh", mesh_xdmf="bench_2D.xdmf", mf_xdmf="mf.xdmf"):
    mesh = meshio.read(msh_file)

    # Extract and flatten all triangle and line cells
    triangle_cells = np.vstack([cell.data for cell in mesh.cells if cell.type == "triangle"])
    line_cells = np.vstack([cell.data for cell in mesh.cells if cell.type == "line"])

    triangle_data = np.hstack([mesh.cell_data_dict["gmsh:physical"][i]
                               for i, cell in enumerate(mesh.cells) if cell.type == "triangle"])
    line_data = np.hstack([mesh.cell_data_dict["gmsh:physical"][i]
                           for i, cell in enumerate(mesh.cells) if cell.type == "line"])

    meshio.write(
        mesh_xdmf,
        meshio.Mesh(
            points=mesh.points,
            cells=[("triangle", triangle_cells)],
            cell_data={"name_to_read": [triangle_data]},
            field_data=mesh.field_data
        )
    )

    meshio.write(
        mf_xdmf,
        meshio.Mesh(
            points=mesh.points,
            cells=[("line", line_cells)],
            cell_data={"name_to_read": [line_data]},
            field_data=mesh.field_data
        )
    )



def read_xdmf_mesh(mesh_file="bench_2D.xdmf", mf_file="mf.xdmf"):
    from dolfin import Mesh, MeshFunction, XDMFFile

    mesh = Mesh()
    with XDMFFile(mesh_file) as infile:
        infile.read(mesh)

    bndry = MeshFunction("size_t", mesh, mesh.topology().dim() - 1)
    with XDMFFile(mf_file) as infile:
        infile.read(bndry)

    return mesh, bndry


if __name__ == "__main__":
    generate_mesh()
    convert_msh_to_xdmf()

