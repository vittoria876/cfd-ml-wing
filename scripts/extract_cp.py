import re
import sys
import numpy as np
from pathlib import Path

U = 52.0    # freestream speed [m/s]

def list_body(path):
    """Return (N, text after the opening bracket) of an OpenFOAM list file."""
    t = Path(path).read_text()
    t = t[t.index("}", t.index("FoamFile")) + 1:]          # skip the header
    m = re.search(r"(\d+)\s*\(", t)
    return int(m.group(1)), t[m.end():]

for name in sys.argv[1:]:
    case = Path.home() / "cfd-ml-wing" / "cases" / name
    mesh = case / "constant" / "polyMesh"

    # Mesh: points, faces, owners, and where the airfoil faces are
    n, b = list_body(mesh / "points")
    pts = np.array([s.split() for s in re.findall(r"\(([^()]*)\)", b)[:n]], float)
    n, b = list_body(mesh / "faces")
    faces = [list(map(int, s.split())) for s in re.findall(r"\d+\(([^()]*)\)", b)[:n]]
    n, b = list_body(mesh / "owner")
    owner = np.array(b.split(None, n)[:n], int)
    bnd = (mesh / "boundary").read_text()
    m = re.search(r"airfoil\s*\{[^}]*nFaces\s+(\d+);\s*startFace\s+(\d+);", bnd)
    nf, sf = int(m.group(1)), int(m.group(2))

    # Pressure in the last saved iteration
    times = [d for d in case.iterdir() if d.is_dir() and re.fullmatch(r"\d+", d.name)]
    last = max(times, key=lambda d: int(d.name))
    t = (last / "p").read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", t)
    p = np.array(t[m.end():].split(None, int(m.group(1)))[:int(m.group(1))], float)

    # Cp at each airfoil face (face centre, value of the cell touching the wall)
    rows = []
    for f in range(sf, sf + nf):
        c = pts[faces[f]].mean(axis=0)
        rows.append((c[0], c[1], p[owner[f]] / (0.5 * U**2)))
    rows = np.array(sorted(rows))
    np.savetxt(case / "cp_surface.csv", rows, delimiter=",",
               header="x,y,Cp", comments="", fmt="%.6f")

    i = rows[:, 2].argmin()
    print(f"{name} (iteration {last.name}): {nf} faces, "
          f"min Cp = {rows[i, 2]:.3f} at x = {rows[i, 0]:.4f}, "
          f"max Cp = {rows[:, 2].max():.3f}")
