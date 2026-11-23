#!/usr/bin/env python3
"""Regenerate cell.csv: hexagonally-packed hepatocyte SEED pixels covering the
Pinto-scale lobule interior (between CV wall and PT hexagon). The CPM
(LobuleHepatocyteConstruction) grows each 1-px seed to fill the inter-sinusoid
space, so spacing = one hepatocyte diameter (17.5 um = 9 px @ px2um=2)."""
import numpy as np, math

PX2UM   = 2.0
CX = CY = 400.0
R_LOB   = 750.0 / PX2UM      # 375 px (PT ring)
CV_R    = 75.0  / PX2UM      # 37.5 px (CV wall)
HEP_PX  = 9.0                # hepatocyte spacing (~17.5 um)
PT_R    = 25.0 / PX2UM       # exclude PT node footprints loosely

dy = HEP_PX * math.sqrt(3) / 2.0   # hex row pitch
seeds = []
y = CY - R_LOB
row = 0
while y <= CY + R_LOB:
    xoff = (HEP_PX / 2.0) if (row % 2) else 0.0
    x = CX - R_LOB + xoff
    while x <= CX + R_LOB:
        r = math.hypot(x - CX, y - CY)
        # inside lobule, outside CV, inside PT ring margin
        if CV_R + HEP_PX <= r <= R_LOB - HEP_PX:
            seeds.append((int(round(x)), int(round(y)), 0))
        x += HEP_PX
    y += dy
    row += 1

arr = np.array(sorted(set(seeds)))
np.savetxt('cell.csv', arr, delimiter=',', fmt='%d')
print(f"HEP seeds: {len(arr)}  span x[{arr[:,0].min()},{arr[:,0].max()}] "
      f"y[{arr[:,1].min()},{arr[:,1].max()}]")
print(f"lobule area px^2 ~ {math.pi*(R_LOB**2-CV_R**2):.0f}; "
      f"per-seed area ~ {math.pi*(R_LOB**2-CV_R**2)/len(arr):.0f} "
      f"(target ~{HEP_PX**2*math.sqrt(3)/2:.0f})")
