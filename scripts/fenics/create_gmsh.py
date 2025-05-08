import gmsh   # use gmsh python api, see. https://gitlab.onelab.info/gmsh/gmsh/-/blob/master/api/gmsh.py
import math
import os
import sys
import numpy as np

model = gmsh.model
geometry = model.occ   # openCascade  
mesh = model.mesh

gmsh.initialize()
model.add("benchmark")

N=4 # global mesh density control

# domain parameters
L=2.2
W=0.41

r=0.05
cx=0.2
cy=0.2

cl1 = W/N;
cl2 = 2*r/N;

o1 = geometry.addRectangle(0, 0, 0, L, W)
o2 = geometry.addDisk(cx,cy,0,r,r)

print(f"rectangle tag={o1}, disk tag={o2}")

domain, domain_map = geometry.cut([(2,o1)],[(2,o2)], removeObject=True, removeTool=True)

geometry.synchronize()

print(f"domain={domain}")

domain=model.addPhysicalGroup(2, [d[1] for d in domain], tag=1)

inflow=geometry.getEntitiesInBoundingBox(-0.1,-0.1,-0.1, 0.1,W+0.1,0.1, 1)
model.addPhysicalGroup(1, [i[1] for i in inflow], tag=1)

outflow=geometry.getEntitiesInBoundingBox(L-0.1,-0.1,-0.1, L+0.1,W+0.1,0.1, 1)
model.addPhysicalGroup(1, [i[1] for i in inflow], tag=2)

up=geometry.getEntitiesInBoundingBox(-0.1,W-0.1,-0.1, L+0.1,W+0.1,0.1, 1)
down=geometry.getEntitiesInBoundingBox(-0.1,-0.1,-0.1, L+0.1,0.1,0.1, 1)
model.addPhysicalGroup(1, [i[1] for i in up+down], tag=3)

cylinder=geometry.getEntitiesInBoundingBox(cx-r-0.1,cy-r-0.1,-0.1, cx+r+0.1,cy+r+0.1,0.1, 1)
model.addPhysicalGroup(1, [i[1] for i in cylinder], tag=5)


# make mesh
model.mesh.generate(2)
gmsh.write("bench_2D.msh")

# Launch the GUI to see the results:
if '-w' in sys.argv: gmsh.fltk.run()

gmsh.finalize()
