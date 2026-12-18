#!/usr/bin/env python3
"""Independently read native RE2; test conformity, BCs, curved Jacobians."""
from pathlib import Path
import math, struct
from collections import Counter
import numpy as np

f=Path(__file__).resolve().parents[1]/"bubbleSuddenExpansion.re2"
d=f.read_bytes()
tag,nel,dim,nf=d[:80].decode().split()[:4]
nel=int(nel)
assert tag=="#v003" and int(dim)==3 and int(nf)==nel
assert abs(struct.unpack_from("<f",d,80)[0]-6.54321)<1e-5
v=np.ndarray((nel,25),dtype="<f8",buffer=d,offset=84)[:,1:].reshape(nel,3,8).transpose(0,2,1).copy()
pos=84+200*nel
ncur=int(struct.unpack_from("<d",d,pos)[0]); pos+=8
edges=Counter(); curved={}
edge_ids=((0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4))
for _ in range(ncur):
    el,edge,x,y,z,_,_,typ=struct.unpack_from("<7d8s",d,pos); pos+=64
    assert typ==b"m       "
    ei,ed=int(el)-1,int(edge)-1
    assert (ei,ed) not in curved
    p=v[ei,list(edge_ids[ed])]
    assert math.isclose(math.hypot(x,y),math.hypot(*p[0,:2]),rel_tol=1e-12)
    assert math.isclose(math.hypot(x,y),math.hypot(*p[1,:2]),rel_tol=1e-12)
    assert z==p[0,2]==p[1,2]
    key=tuple(sorted(tuple(q) for q in p))
    # Every shared curved edge uses precisely the same midside coordinate.
    if key in edges: assert np.allclose([x,y,z],edges[key],rtol=0,atol=1e-15)
    else: edges[key]=[x,y,z]
    curved[ei,ed]=np.array([x,y,z])
# 2D quadratic serendipity mapping with the same midside geometry as Nek,
# extruded in the axial direction. Integrate area and check Jacobians on
# a 9x9 tensor sample including all corners plus Gauss quadrature.
low=v[:,:4,:2]; high=v[:,4:,:2]
assert np.array_equal(low,high)
mid=np.stack([(low[:,i]+low[:,(i+1)%4])/2 for i in range(4)],axis=1)
for (ei,ed),p in curved.items():
    if ed<4: mid[ei,ed]=p[:2]
    else: assert np.allclose(mid[ei,ed-4],p[:2],rtol=0,atol=1e-15)
correction=mid-np.stack([(low[:,i]+low[:,(i+1)%4])/2 for i in range(4)],axis=1)
def determinant(r,s):
    dr=np.array([-(1-s),1-s,1+s,-(1+s)])/4
    ds=np.array([-(1-r),-(1+r),1+r,1-r])/4
    er=np.array([-r*(1-s),(1-s*s)/2,-r*(1+s),-(1-s*s)/2])
    es=np.array([-(1-r*r)/2,-s*(1+r),(1-r*r)/2,-s*(1-r)])
    a=np.einsum("i,eij->ej",dr,low)+np.einsum("i,eij->ej",er,correction)
    b=np.einsum("i,eij->ej",ds,low)+np.einsum("i,eij->ej",es,correction)
    return a[:,0]*b[:,1]-a[:,1]*b[:,0]
mins=min(determinant(r,s).min() for r in np.linspace(-1,1,9) for s in np.linspace(-1,1,9))
assert mins>0,mins
q,w=np.polynomial.legendre.leggauss(4)
area=sum(w[i]*w[j]*determinant(r,s) for i,r in enumerate(q) for j,s in enumerate(q))
dz=v[:,4,2]-v[:,0,2]
assert dz.min()>0
volume=area@dz
expect=math.pi*(.025**2*.02+.05**2*.36)
assert abs(volume/expect-1)<1e-4,(volume,expect)
# All exterior faces must be classified once; no internal BCs.
fv=((0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7),(0,3,2,1),(4,5,6,7))
faces=Counter()
for el in range(nel):
    for ids in fv: faces[tuple(sorted(tuple(p) for p in v[el,list(ids)]))]+=1
assert set(faces.values())=={1,2}
nb=int(struct.unpack_from("<d",d,pos)[0]);pos+=8
seen=set(); bcounts=Counter(); bareas=Counter()
for _ in range(nb):
    el,face,_,_,_,_,bid,typ=struct.unpack_from("<7d8s",d,pos);pos+=64
    el,face,bid=int(el)-1,int(face)-1,int(bid)
    key=tuple(sorted(tuple(p) for p in v[el,list(fv[face])]))
    assert faces[key]==1 and key not in seen and typ==b"EXO     "
    seen.add(key)
    zs={xyz[2] for xyz in key}
    assert bid==(1 if zs=={-.02} else 2 if zs=={.36} else 3)
    bcounts[bid]+=1
    if bid in (1,2): bareas[bid]+=area[el]
assert pos==len(d) and len(seen)==sum(x==1 for x in faces.values())
assert abs(bareas[1]/(math.pi*.025**2)-1)<1e-4
assert abs(bareas[2]/(math.pi*.05**2)-1)<1e-4
print(f"PASS {nel} curved hexes: sampled min 2D Jacobian={mins:.6e}, volume={volume:.9g}, BC counts={bcounts}, inlet/outlet area={bareas}")
