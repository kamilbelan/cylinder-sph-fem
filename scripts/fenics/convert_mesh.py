import meshio
import numpy as np

# Read Gmsh mesh
mesh = meshio.read("bench_2D.msh")

# Prepare containers
domain_cells = []
domain_cell_data = []

boundary_cells = []
boundary_cell_data = []

# Collect all cell blocks by type
for i, cell_block in enumerate(mesh.cells):
    ctype = cell_block.type
    cdata = mesh.cell_data["gmsh:physical"][i]

    if ctype == "triangle":
        domain_cells.append(("triangle", cell_block.data))
        domain_cell_data.append(cdata)

    elif ctype == "line":
        boundary_cells.append(("line", cell_block.data))
        boundary_cell_data.append(cdata)

# Write domain mesh
meshio.write(
    "bench_2D.xdmf",
    meshio.Mesh(
        points=mesh.points,
        cells=domain_cells,
        cell_data={"name_to_read": domain_cell_data},
        field_data=mesh.field_data
    )
)

# Write boundary mesh
meshio.write(
    "mf.xdmf",
    meshio.Mesh(
        points=mesh.points,
        cells=boundary_cells,
        cell_data={"name_to_read": boundary_cell_data},
        field_data=mesh.field_data
    )
)

