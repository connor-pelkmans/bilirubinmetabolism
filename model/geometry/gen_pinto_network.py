#!/usr/bin/env python3
"""
Regenerate the radiating anastomotic sinusoid network (Fu/Sluka ring-and-spoke
topology) at the Pinto et al. 2024 HUMAN lobule scale.

Mechanism (topology, Kirchhoff connectivity, hexagonal inlet ring) = Fu 2018.
Base geometry (physical dimensions) = Pinto 2024 Table 1:
  - lobule diameter   1500 um  -> radius 750 um
  - central vein      150 um   -> CV radius 75 um
  - portal triad      50 um
  - hepatocyte        17.5 um
Output coords are in PIXELS at px2um = 2 um/px (lattice resolution preserved
so the CPM still resolves ~9 px hepatocytes).

Produces dash-named CSVs the steppable expects:
  loc-lobule-rings-seed-12.csv   (x  y  z   tab-sep, header)
  adj-lobule-rings-seed-12.csv   (NxN adjacency, tab-sep, header row of indices)
  inlet-lobule-rings-seed-12.csv (PT node ids, whitespace)
  outlet-lobule-rings-seed-12.csv(CV node id)
"""
import numpy as np, math

SEED = 12
rng = np.random.default_rng(SEED)

PX2UM      = 2.0
R_LOB_UM   = 750.0          # Pinto lobule radius (1500 um diam)
CV_R_UM    = 75.0           # Pinto CV radius (150 um diam)
HEP_UM     = 17.5           # Pinto hepatocyte diameter
N_PT       = 6              # hexagonal portal triads (Fu)

R_LOB_PX = R_LOB_UM / PX2UM     # 375 px
CV_R_PX  = CV_R_UM  / PX2UM     # 37.5 px
CX = CY  = 400.0                # center on an 800x800 lattice
Z        = 0.0

# Radial rings: anastomotic branch-point spacing ~26 um (Fu network density,
# measured from the original seed-12 net: 13 px @ px2um=2). The network nodes are
# sinusoid junctions, NOT individual hepatocytes -- hepatocytes are filled in by
# the CPM between sinusoids (LobuleHepatocyteConstruction). Keeping Fu's node
# density while extending R to the Pinto 750 um radius gives a comparable mesh.
ring_step_um = 26.0
radii_um = np.arange(CV_R_UM + ring_step_um, R_LOB_UM + 1e-6, ring_step_um)
radii_px = radii_um / PX2UM

locs = [(CX, CY, Z)]          # node 0 = CV (outlet)
node_ring = [-1]              # ring index per node (-1 = CV)
inlet_ids = []

for k, rpx in enumerate(radii_px):
    # nodes proportional to circumference; base density ~ 1 node / (HEP_UM) arc
    circ_um = 2 * math.pi * (rpx * PX2UM)
    n = max(6, int(round(circ_um / 26.0)))
    # small angular jitter per ring (seeded) -> anastomotic, non-aligned spokes
    phi0 = rng.uniform(0, 2 * math.pi / n)
    for m in range(n):
        a = phi0 + 2 * math.pi * m / n
        x = CX + rpx * math.cos(a)
        y = CY + rpx * math.sin(a)
        locs.append((round(x, 6), round(y, 6), Z))
        node_ring.append(k)

# Outer ring nodes nearest the 6 hexagon vertices become PT inlets.
outer = [i for i, r in enumerate(node_ring) if r == len(radii_px) - 1]
for v in range(N_PT):
    ang = 2 * math.pi * v / N_PT
    tx, ty = CX + R_LOB_PX * math.cos(ang), CY + R_LOB_PX * math.sin(ang)
    j = min(outer, key=lambda i: (locs[i][0]-tx)**2 + (locs[i][1]-ty)**2)
    if j not in inlet_ids:
        inlet_ids.append(j)

N = len(locs)
loc = np.array(locs)
A = np.zeros((N, N), dtype=int)

def link(i, j):
    A[i, j] = A[j, i] = 1

# Radial (spoke) edges: each node connects to nearest node in the next ring inward.
ring_nodes = {}
for i in range(N):
    ring_nodes.setdefault(node_ring[i], []).append(i)

for k in range(len(radii_px)):
    inner = ring_nodes.get(k - 1, [0]) if k > 0 else [0]
    for i in ring_nodes[k]:
        xi, yi = loc[i, 0], loc[i, 1]
        j = min(inner, key=lambda q: (loc[q, 0]-xi)**2 + (loc[q, 1]-yi)**2)
        link(i, j)
    # Circumferential (anastomotic) edges within the ring
    rnodes = sorted(ring_nodes[k],
                    key=lambda i: math.atan2(loc[i, 1]-CY, loc[i, 0]-CX))
    for a in range(len(rnodes)):
        link(rnodes[a], rnodes[(a + 1) % len(rnodes)])

# Save (tab-separated, matching the loader: skiprows=1, delimiter='\t')
hdr_loc = "x\ty\tz"
np.savetxt('loc-lobule-rings-seed-12.csv', loc, delimiter='\t',
           header=hdr_loc, comments='', fmt='%.6f')
hdr_adj = "\t".join(str(i) for i in range(N))
np.savetxt('adj-lobule-rings-seed-12.csv', A, delimiter='\t',
           header=hdr_adj, comments='', fmt='%d')
with open('inlet-lobule-rings-seed-12.csv', 'w') as f:
    f.write("\t".join(str(i) for i in inlet_ids) + "\n")
with open('outlet-lobule-rings-seed-12.csv', 'w') as f:
    f.write("0\n")

print(f"N nodes={N}  rings={len(radii_px)}  edges={int(A.sum()//2)}")
print(f"R_lobule={R_LOB_PX:.0f}px={R_LOB_UM:.0f}um  CV_r={CV_R_PX:.1f}px")
print(f"cord length (rings) = {len(radii_px)} hepatocyte layers")
print(f"PT inlets={inlet_ids}  CV outlet=0")
print(f"lattice needed >= {int(2*(R_LOB_PX)+60)} px  (use 800x800)")
