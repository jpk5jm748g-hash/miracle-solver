#!/usr/bin/env python3
"""Exact support-function certificates using joint category conservation."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np,json
P=Path(__file__).resolve().parent
z=np.load(P/'r09_intersection.npz');S=int(z['den']);pts=z['points'];assert pts.shape==(3,48,81);gap=S-pts.sum(2);assert np.all(gap>=0)
cert=np.load(P/'r07_certificates.npz');scale=[112,98,70];D=S*500*8*10**8;tags=['ppp','ppm','pmp','pmm','mpp','mpm','mmp','mmm'];rows=[]
for tag in tags:
    W=cert[tag+'_full_W'].astype(object);U=cert[tag+'_full_U'].astype(object);k=U.shape[1];E=np.zeros((k,k),object)
    for i in range(k):
        l=np.zeros(48,object);h=np.zeros(48,object)
        for a in range(3):
            w=np.r_[W[i,80*a:80*(a+1)],0];v=np.asarray(pts[a],object)@w; g=gap[a].astype(object)
            l+=scale[a]*(v+g*min(w));h+=scale[a]*(v+g*max(w))
        for j in range(k):
            u=U[:,j];a=int(np.maximum(u,0)@l+np.minimum(u,0)@h);b=int(np.maximum(u,0)@h+np.minimum(u,0)@l);Id=D*int(i==j);E[i,j]=max(abs(a-Id),abs(b-Id))
    row=F(int(E.sum(1).max()),D);col=F(int(E.sum(0).max()),D);bound=min(row,col);rows.append(dict(block=tag,inf=str(row),one=str(col),bound=str(bound),display=float(bound),passed=bound<1))
# The lower vectors themselves certify a nonzero exact transfer matrix (rank at least 1).
assert np.any(pts[:,:,:80]>0)
res={'support_function':'exact for independent per-band, per-source lower-constrained simplexes; actual symmetric model is a subset','rank_lower_from_nonzero_detection':1,'blocks':rows};(P/'results_r09_simplex.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
