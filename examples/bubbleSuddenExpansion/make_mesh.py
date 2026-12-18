#!/usr/bin/env python3
"""Native Nek v003 RE2, conformal all-hex, curved O-grid sudden expansion.

Vertical +z; D1=50 mm, D2=100 mm; inlet z=-0.02, expansion z=0,
outlet z=0.36. Boundaries 1 inlet, 2 outlet, 3 no-slip wall/step.
Requires Python standard library only.
"""
import argparse
import math
import struct
from collections import Counter
from pathlib import Path

NAME = "bubbleSuddenExpansion"
R1, R2 = .025, .05
FACE_IDS = ((0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7),(0,3,2,1),(4,5,6,7))

def subdivide(values, refine):
    return [a+(b-a)*j/refine for a,b in zip(values,values[1:]) for j in range(refine)]+[values[-1]]

def cross_section(refine):
    n=6*refine
    # A square core with four conforming O-grid transition sectors. The
    # square edge nodes map one-to-one onto a circular equiangular ring.
    s=.0125
    xy=[s*math.tan(-math.pi/4+math.pi/2*i/n) for i in range(n+1)]
    xy[0],xy[-1]=-s,s
    core=[[(xy[i],xy[j]),(xy[i+1],xy[j]),(xy[i+1],xy[j+1]),(xy[i],xy[j+1])]
          for j in range(n) for i in range(n)]
    perimeter=([(xy[i],-s) for i in range(n)]+[(s,xy[j]) for j in range(n)]
              +[(xy[i],s) for i in range(n,0,-1)]+[(-s,xy[j]) for j in range(n,0,-1)])
    # Use EXACT shared coordinates, not independently rounded trig values.
    directions=[(x/math.hypot(x,y),y/math.hypot(x,y)) for x,y in perimeter]
    inner=[(R1*x,R1*y) for x,y in directions]
    outer=[(R2*x,R2*y) for x,y in directions]
    disk=[(q,[]) for q in core]
    ts=subdivide([0,.25,.45,.65,.8,.9,.97,1],refine)
    previous=perimeter
    def ring_cells(dst,prev,curr,curves_inner,curves_outer):
        for i in range(4*n):
            j=(i+1)%(4*n)
            # outer-boundary tangent follows CCW; orientation is positive.
            q=[prev[i],curr[i],curr[j],prev[j]]
            c=[]
            if curves_outer: c.append((2,curves_outer))
            if curves_inner: c.append((4,curves_inner))
            dst.append((q,c))
    for t in ts[1:]:
        curr=inner if t==1 else [((1-t)*x+t*X,(1-t)*y+t*Y)
                                for (x,y),(X,Y) in zip(perimeter,inner)]
        ring_cells(disk,previous,curr,None,R1 if t==1 else None)
        previous=curr
    annulus=[]
    previous=inner
    rprev=R1
    for t in subdivide([0,.15,.32,.50,.68,.83,.94,.99,1],refine)[1:]:
        r=R2 if t==1 else R1+(R2-R1)*t
        curr=outer if t==1 else [(r*x,r*y) for x,y in directions]
        ring_cells(annulus,previous,curr,rprev,r)
        previous=curr; rprev=r
    return disk,annulus

def mesh(path,refine=1):
    if refine<1: raise ValueError("refine must be >=1")
    disk,annulus=cross_section(refine)
    up=subdivide([-.02,-.016,-.012,-.008,-.004,-.002,-.001,-.0004,0],refine)
    down=subdivide([0,.0004,.0012,.0025,.005,.008,.012,.017,.023,.03]
                   +[i*.008 for i in range(4,46)],refine)
    vertices=[]; curves=[]; faces={}; bc=[]
    for z0,z1,section in [(a,b,disk) for a,b in zip(up,up[1:])]+[(a,b,disk+annulus) for a,b in zip(down,down[1:])]:
        for q,curved in section:
            v=[(x,y,z) for z in (z0,z1) for x,y in q]
            vertices.append(v); e=len(vertices)
            for edge,r in curved:
                a=q[edge-1]; b=q[edge%4]
                x,y=(a[0]+b[0])/2,(a[1]+b[1])/2
                mag=math.hypot(x,y)
                for z,offset in ((z0,0),(z1,4)):
                    curves.append((e,edge+offset,r*x/mag,r*y/mag,z))
            for face,indices in enumerate(FACE_IDS,1):
                key=tuple(sorted(v[i] for i in indices))
                if key in faces:
                    if faces[key] is None: raise ValueError("non-manifold face")
                    faces[key]=None
                else: faces[key]=(e,face)
    for key,ef in faces.items():
        if ef is None: continue
        zs={p[2] for p in key}
        bid=1 if zs=={up[0]} else 2 if zs=={down[-1]} else 3
        bc.append((*ef,bid))
    with Path(path).open("wb") as f:
        nel=len(vertices)
        f.write(f"#v003{nel:9d}{3:3d}{nel:9d} this is the hdr".ljust(80).encode())
        f.write(struct.pack("<f",6.54321))
        for v in vertices:
            f.write(struct.pack("<25d",0.,*(p[c] for c in range(3) for p in v)))
        f.write(struct.pack("<d",len(curves)))
        for e,edge,x,y,z in curves:
            f.write(struct.pack("<7d8s",e,edge,x,y,z,0.,0.,b"m       "))
        f.write(struct.pack("<d",len(bc)))
        for e,face,bid in bc:
            f.write(struct.pack("<7d8s",e,face,0.,0.,0.,0.,bid,b"EXO     "))
    print(f"{path}: {len(vertices)} hexes, {len(curves)} curved edges, BC counts {dict(Counter(b[2] for b in bc))}")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refine",type=int,default=1)
    p.add_argument("--output",type=Path,default=Path(__file__).with_name(NAME+".re2"))
    args=p.parse_args()
    mesh(args.output,args.refine)
