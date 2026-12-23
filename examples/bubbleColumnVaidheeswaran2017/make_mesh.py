#!/usr/bin/env python3
"""Write a Nek5000/NekRS v003 .re2 of the Vaidheeswaran (2017) plume.

Coordinates in metres, y centered at zero, vertical +z; generate 20*4*120 Cartesian hexes
(5 mm element edge by default). Boundary IDs: 1 sparger, 2 outlet, 3 walls.
Default height 0.60 m (use --height 0.30 for the original benchmark).
Only standard-library Python is required. Use --refine 2 or 4 for h refinement.
"""
import argparse
import math
import struct
from pathlib import Path

NAME = "bubbleColumnVaidheeswaran2017"

def generate(path, refine=1, height=0.6):
    if refine < 1:
        raise ValueError("refine must be a positive integer")
    nx, ny = 20*refine, 4*refine
    dx = .005/refine
    if not math.isfinite(height) or height <= 0:
        raise ValueError("height must be finite and positive")
    nz = round(height/dx)
    if nz < 1 or not math.isclose(nz*dx, height, rel_tol=1e-12, abs_tol=1e-14):
        raise ValueError("height must be an integer multiple of the element edge")
    nel = nx*ny*nz
    # Nek preprocessor vertex ordering (bottom loop then top loop).
    corners = ((0,0,0),(1,0,0),(1,1,0),(0,1,0),
               (0,0,1),(1,0,1),(1,1,1),(0,1,1))
    boundaries = []
    with Path(path).open("wb") as f:
        f.write(f"#v003{nel:9d}{3:3d}{nel:9d} this is the hdr".ljust(80).encode("ascii"))
        f.write(struct.pack("<f", 6.54321))
        e = 0
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    e += 1
                    vertices = [((i+ii)*dx, (j+jj-ny/2)*dx, (k+kk)*dx)
                                for ii,jj,kk in corners]
                    coords = [point[c] for c in range(3) for point in vertices]
                    f.write(struct.pack("<25d", 0., *coords))
                    # Nek face ordering: y-, x+, y+, x-, z-, z+.
                    if j == 0: boundaries.append((e,1,3))
                    if i == nx-1: boundaries.append((e,2,3))
                    if j == ny-1: boundaries.append((e,3,3))
                    if i == 0: boundaries.append((e,4,3))
                    if k == 0:
                        sparger = 7*refine <= i < 13*refine and refine <= j < 3*refine
                        boundaries.append((e,5,1 if sparger else 3))
                    if k == nz-1: boundaries.append((e,6,2))
        f.write(struct.pack("<d",0.))  # no curved edges
        f.write(struct.pack("<d",float(len(boundaries))))
        for elem,face,bid in boundaries:
            # EXO format: bc(5) is the integer boundary ID.
            f.write(struct.pack("<7d8s",elem,face,0.,0.,0.,0.,bid,b"EXO     "))
    print(f"{path}: {nel} hexes ({nx} x {ny} x {nz}), {len(boundaries)} boundary faces")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine",type=int,default=1)
    parser.add_argument("--height",type=float,default=0.6,help="Column height in metres")
    parser.add_argument("--output",type=Path,default=Path(__file__).with_name(NAME+".re2"))
    args = parser.parse_args()
    generate(args.output,args.refine,args.height)

