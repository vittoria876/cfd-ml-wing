import sys
import numpy as np
import gmsh

# ---- Parameters ----
R          = 100.0     # far-field radius [chords]
n_surf     = 150       # points on each airfoil surface
first_cell = 4.46e-6   # from yplus.py [m]
growth     = 1.15
bl_thick   = 0.0163    # from yplus.py [m]
size_near  = 0.01      # cell size just outside the boundary layer
size_far   = 5.0       # cell size at the far field

gmsh.initialize()
gmsh.model.add("naca0012")
geo = gmsh.model.geo

# ---- Airfoil from the coordinates file ----
data = np.loadtxt("naca0012_tmr.dat")[:-1]   # drop the repeated TE point
pts = [geo.addPoint(x, y, 0) for x, y in data]
i_le = int(np.argmin(data[:, 0]))             # leading edge index
te = pts[0]

upper = geo.addSpline(pts[:i_le + 1])         # TE -> LE over the top
lower = geo.addSpline(pts[i_le:] + [te])      # LE -> TE underneath
airfoil_loop = geo.addCurveLoop([upper, lower])

# Cluster points at leading and trailing edge
geo.mesh.setTransfiniteCurve(upper, n_surf, "Bump", 0.2)
geo.mesh.setTransfiniteCurve(lower, n_surf, "Bump", 0.2)

# ---- Far-field circle (4 arcs) ----
c  = geo.addPoint(0, 0, 0)
p1 = geo.addPoint( R, 0, 0); p2 = geo.addPoint(0,  R, 0)
p3 = geo.addPoint(-R, 0, 0); p4 = geo.addPoint(0, -R, 0)
arcs = [geo.addCircleArc(p1, c, p2), geo.addCircleArc(p2, c, p3),
        geo.addCircleArc(p3, c, p4), geo.addCircleArc(p4, c, p1)]
far_loop = geo.addCurveLoop(arcs)

surf = geo.addPlaneSurface([far_loop, airfoil_loop])

# ---- Extrude one cell thick in z (OpenFOAM 2D) ----
ext = geo.extrude([(2, surf)], 0, 0, 1, numElements=[1], recombine=True)
back, vol = ext[0][1], ext[1][1]
lateral = [e[1] for e in ext[2:]]   # 4 arcs, then upper, lower
geo.synchronize()

# ---- Boundary layer ----
bl = gmsh.model.mesh.field.add("BoundaryLayer")
gmsh.model.mesh.field.setNumbers(bl, "CurvesList", [upper, lower])
gmsh.model.mesh.field.setNumber(bl, "Size", first_cell)
gmsh.model.mesh.field.setNumber(bl, "Ratio", growth)
gmsh.model.mesh.field.setNumber(bl, "Thickness", bl_thick)
gmsh.model.mesh.field.setNumber(bl, "Quads", 1)
#gmsh.model.mesh.field.setNumbers(bl, "FanPointsList", [te])
gmsh.model.mesh.field.setAsBoundaryLayer(bl)

# ---- Cell size growing away from the airfoil ----
dist = gmsh.model.mesh.field.add("Distance")
gmsh.model.mesh.field.setNumbers(dist, "CurvesList", [upper, lower])
thr = gmsh.model.mesh.field.add("Threshold")
gmsh.model.mesh.field.setNumber(thr, "InField", dist)
gmsh.model.mesh.field.setNumber(thr, "SizeMin", size_near)
gmsh.model.mesh.field.setNumber(thr, "SizeMax", size_far)
gmsh.model.mesh.field.setNumber(thr, "DistMin", 0.05)
gmsh.model.mesh.field.setNumber(thr, "DistMax", 50.0)
gmsh.model.mesh.field.setAsBackgroundMesh(thr)

# ---- Named boundaries for OpenFOAM ----
gmsh.model.addPhysicalGroup(2, lateral[4:6], name="airfoil")
gmsh.model.addPhysicalGroup(2, lateral[0:4], name="farfield")
gmsh.model.addPhysicalGroup(2, [surf, back], name="frontAndBack")
gmsh.model.addPhysicalGroup(3, [vol], name="fluid")

# ---- Generate and save ----
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)   # format gmshToFoam reads
gmsh.model.mesh.generate(3)
gmsh.write("naca0012.msh")

if "-nopopup" not in sys.argv:
    gmsh.fltk.run()        # open the gmsh window to inspect the mesh
gmsh.finalize()
