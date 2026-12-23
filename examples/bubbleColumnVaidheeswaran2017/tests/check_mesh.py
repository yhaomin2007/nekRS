#!/usr/bin/env python3
"""Independently parse the generated .re2, verify all exterior faces, volume, and IDs."""
from pathlib import Path
from collections import Counter
import math
import struct

p = Path(__file__).resolve().parents[1] / "bubbleColumnVaidheeswaran2017.re2"
data = p.read_bytes()
tag, n, dim, nf = data[:80].decode().split()[:4]
n=int(n); assert tag=="#v003" and int(dim)==3 and int(nf)==n==9600
assert abs(struct.unpack_from("<f",data,80)[0]-6.54321)<1e-6
face_vertices=((0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7),(0,3,2,1),(4,5,6,7))
faces=Counter()
element_faces={}
volume=0.
ymin, ymax = float("inf"), -float("inf")
zmin, zmax = float("inf"), -float("inf")
def near(x,y):
    assert math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-13),(x,y)
for e in range(1,n+1):
    values=struct.unpack_from("<25d",data,84+200*(e-1))[1:]
    v=[tuple(values[8*c+i] for c in range(3)) for i in range(8)]
    ymin=min(ymin, *(point[1] for point in v))
    ymax=max(ymax, *(point[1] for point in v))
    zmin=min(zmin, *(point[2] for point in v))
    zmax=max(zmax, *(point[2] for point in v))
    dx=v[1][0]-v[0][0]; dy=v[3][1]-v[0][1]; dz=v[4][2]-v[0][2]
    assert min(dx,dy,dz)>0.
    for d in (dx,dy,dz): near(d,.005)
    volume+=dx*dy*dz
    for f,ids in enumerate(face_vertices,1):
        face=tuple(sorted(v[i] for i in ids))
        faces[face]+=1
        element_faces[e,f]=face
near(volume,.1*.02*.6)
near(zmin,0.); near(zmax,.6)
near(ymin,-.01); near(ymax,.01); near((ymin+ymax)/2,0.)
assert set(faces.values())=={1,2}
# The former outlet is now a conformal internal plane with 80 shared faces.
interface = [f for f in faces if all(abs(v[2]-.3)<1e-12 for v in f)]
assert len(interface)==80 and all(faces[f]==2 for f in interface)
pos=84+200*n
curves,nb=struct.unpack_from("<2d",data,pos); pos+=16
assert curves==0 and nb==int(nb)
areas=Counter(); counts=Counter(); seen=set()
for _ in range(int(nb)):
    e,f,*vals=struct.unpack_from("<7d8s",data,pos); pos+=64
    bid=int(vals[4]); assert vals[5]==b"EXO     " and bid in (1,2,3)
    face=element_faces[int(e),int(f)]
    assert faces[face]==1 and face not in seen
    seen.add(face)
    lo=[min(v[c] for v in face) for c in range(3)]
    hi=[max(v[c] for v in face) for c in range(3)]
    area=math.prod(x-y for x,y in zip(hi,lo) if x-y>1e-12)
    counts[bid]+=1; areas[bid]+=area
    is_bottom=hi[2]==0.
    is_top=abs(lo[2]-.6)<1e-12
    is_sparger=is_bottom and lo[0]>=.035-1e-12 and hi[0]<=.065+1e-12 and lo[1]>=-.005-1e-12 and hi[1]<=.005+1e-12
    assert bid==(1 if is_sparger else 2 if is_top else 3)
assert len(seen)==sum(v==1 for v in faces.values())
assert pos==len(data)
assert counts=={1:12,2:80,3:5828},counts
near(areas[1],.0003); near(areas[2],.002); near(areas[3],.1*.6*2+.02*.6*2+.002-.0003)
print("PASS .re2: positive Cartesian Jacobians, conformal hexes, all exterior faces, boundary IDs/areas:",dict(counts),dict(areas))

