"""tools/openpmd_rectilinear.py on a VLPL-RZ style file with a stretched radial grid (ctest openpmd_vlpl_nodes).

VLPL-RZ writes openPMD 1.1 meshes with geometry "thetaMode", gridSpacing = the smallest dr and the cell boundaries
of its stretched radial grid in the mesh attribute rippic_r_nodes (attribute layout copied from a VLPL-iRZ file of
2026-12-17). A reader that takes the radii from gridSpacing squeezes the fields towards the axis (that broke a
VLPL -> GEM-PIC-RZ laser hand-off: 45 % of the laser energy). Checks:
  1. the radii of components at position 0 (E_t, E_z: boundaries) and 0.5 (E_r: centres) = the stored nodes
  2. the transverse energy integral of a Gaussian, int E^2 r dr, with the radii from the reader = w^2 / 4 to 1e-3
     (from gridSpacing: far off, the error this reader prevents)
Exit code 77 (skipped) without numpy / h5py.
usage: python3 tests/vlpl_nodes.py <tools dir>
"""
import os, sys, tempfile
try:
    import numpy as np, h5py
except ImportError:
    print("numpy / h5py not found: skipped"); sys.exit(77)
sys.path.insert(0, sys.argv[1])
from openpmd_rectilinear import read_mesh

# VLPL SIOM grid in k0^-1 units: dr 0.08 um up to 5.75 um, then x1.02 per cell up to 0.5 um (lambda = 0.8 um)
k0 = 2 * np.pi / 0.8e-6; L = 1 / k0
dr0, ru, st, drmax, rmax = 0.08e-6 * k0, 5.75e-6 * k0, 1.02, 0.5e-6 * k0, 80e-6 * k0
nodes = [0.0]
while nodes[-1] < rmax:
    dr = dr0 if nodes[-1] < ru - 1e-9 else min((nodes[-1] - nodes[-2]) * st, drmax)
    nodes.append(nodes[-1] + dr)
nodes = np.array(nodes); nr = len(nodes) - 1; nz = 4
w = 20e-6 * k0                                  # Gaussian radius (k0^-1)

fn = os.path.join(tempfile.mkdtemp(), "data_100.h5")
with h5py.File(fn, "w") as f:
    f.attrs.update({"openPMD": b"1.1.0", "basePath": b"/data/%T/", "meshesPath": b"meshes/",
                    "particlesPath": b"particles/", "iterationEncoding": b"fileBased"})
    E = f.create_group("data/100/meshes/E")
    E.attrs.update({"axisLabels": np.array([b"r", b"z"]), "dataOrder": b"C", "geometry": b"thetaMode",
                    "geometryParameters": b"m=3;imag=+", "gridGlobalOffset": np.array([0.0, 1000.0]),
                    "gridSpacing": np.array([dr0, 0.2]), "gridUnitSI": L, "rippic_r_nodes": nodes,
                    "unitDimension": np.array([1.0, 1, -3, -1, 0, 0, 0])})
    for comp, p in (("r", 0.5), ("t", 0.0), ("z", 0.0)):
        rr = nodes[:nr] + p * np.diff(nodes)
        d = np.zeros((5, nr, nz)); d[0] = np.exp(-(rr / w) ** 2)[:, None]
        ds = E.create_dataset(comp, data=d); ds.attrs.update({"position": np.array([p, 0.0]), "unitSI": 1.0})

fails = []
def need(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what)
    if not ok: fails.append(what)

for comp, p in (("r", 0.5), ("t", 0.0)):
    m = read_mesh(fn, "E", comp)
    ref = (nodes[:nr] + p * np.diff(nodes)) * L
    need(np.allclose(m.axes["r"], ref, rtol=1e-14, atol=0), f"E_{comp}: radii = rippic_r_nodes (position {p})")
m = read_mesh(fn, "E", "r")
r = m.axes["r"] / L; F = m.data[0, :, 0]
edges = nodes                                    # E_r at centres: cell widths = node differences
I = np.sum(F ** 2 * r * np.diff(edges)); exact = w ** 2 / 4
rg = (np.arange(nr) + 0.5) * dr0                 # what gridSpacing alone gives
Ig = np.sum(F ** 2 * rg * dr0)
print(f"  int E_r^2 r dr: reader {I / exact:.5f} x exact, gridSpacing radii {Ig / exact:.3f} x exact")
need(abs(I / exact - 1) < 1e-3, "energy integral with the stored radii = w^2/4 to 1e-3")
need(abs(Ig / exact - 1) > 0.3, "gridSpacing radii are wrong for this file (the trap)")
if fails:
    print("FAILED:", ", ".join(fails)); sys.exit(1)
print("vlpl_nodes: all checks passed")
