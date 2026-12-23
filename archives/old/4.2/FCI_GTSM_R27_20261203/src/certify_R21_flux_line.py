#!/usr/bin/env python3
"""Full 816-dimensional exact dyadic inertia for a complete clean flux loop.
Floating eigenvalues/frames propose cuts; strict rational congruence proves counts.
"""
from pathlib import Path
from fractions import Fraction as F
import itertools, math, json
import numpy as np
from scipy.sparse import coo_matrix
from certify_R19_interfaces import build,compare,norm_bound
from scipy.linalg import eigh
import certify_R19_interfaces as cert
from ed_fci import fermion_sign
ROOT=Path(__file__).resolve().parent.parent
cert.S=2**24
A0,B0,den,st=build(3,3,3); assert den==2 and len(st)==816
ix={s:i for i,s in enumerate(st)};rows=[];cols=[];rr=[];ii=[]
for c,s in enumerate(st):
 for x,y,a,b in itertools.product(range(3),range(3),range(2),range(2)):
  i=2*(3*y+x)+b;j=2*(3*y+(x+1)%3)+a
  z=fermion_sign(s,i,j)
  if z is not None:
   ns,sg=z; rows.append(ix[ns]);cols.append(c)
   rr.append(sg*(1 if a==b==0 else -1 if a==b==1 else 0));ii.append(sg*(a!=b))
Xr=coo_matrix((np.array(rr,dtype=np.int64),(rows,cols)),shape=A0.shape).tocsr()
Xi=coo_matrix((np.array(ii,dtype=np.int64),(rows,cols)),shape=A0.shape).tocsr()

def matrix(t):
    p=F(1-t*t,1+t*t);v=F(-2*t,1+t*t);d=math.lcm(p.denominator,v.denominator);u=int(p*d);w=int(v*d)
    assert u*u+w*w==d*d
    R=(u-d)*Xr-w*Xi; I=(u-d)*Xi+w*Xr
    A=d*A0+R+R.T; B=d*B0+I-I.T; A.eliminate_zeros();B.eliminate_zeros()
    assert (A-A.T).nnz==0 and (B+B.T).nnz==0
    return A,B,2*d

def witness(A,B,den):
    # Divide A*Q by den before multiplying by S: no large-denominator
    # cancellation overflow. Rounding error at most 2*n/S in row/column norm.
    S=cert.S; n=A.shape[0]
    e,v=eigh((A.toarray()+1j*B.toarray())/den,driver='evd')
    er=np.rint(e*S).astype(np.int64); qr=np.rint(v.real*S).astype(np.int64); qi=np.rint(v.imag*S).astype(np.int64)
    assert max(int(np.abs(qr).max()),int(np.abs(qi).max()))<=S
    assert 2*n*S*S<2**62
    assert int((qr*qr+qi*qi).sum(axis=0).max())<2*S*S
    assert 4*S*S<2**53
    x,y=qr.astype(float),qi.astype(float)
    gr=(x.T@x+y.T@y).astype(np.int64)-np.eye(n,dtype=np.int64)*S*S
    gi=(x.T@y-y.T@x).astype(np.int64)
    g=F(norm_bound(gr,gi),S*S);assert g<F(1,2)
    rows=int(np.asarray((abs(A)+abs(B)).sum(axis=1)).max())
    assert rows*S<2**61
    yr=A@qr-B@qi;yi=A@qi+B@qr
    zr=yr//den;zi=yi//den
    assert (rows//den+2+int(np.abs(er).max())//S)*2*S*S<2**62
    dr=S*zr-qr*er[None,:];di=S*zi-qi*er[None,:]
    r=F(norm_bound(dr,di),S*S)+F(2*n,S)
    return e,er,qr,qi,g,r

def run():
    out=[]
    for j in range(75):
        t=F(j,128);A,B,d=matrix(t);e,er,qr,qi,g,r=witness(A,B,d)
        # Margin 0.012 on each side of the gap; strict comparisons, not approximation.
        a=F(math.ceil(float(e[5])*1000)+12,1000);b=F(math.floor(float(e[6])*1000)-12,1000)
        ca,cb=compare(er,g,r,a),compare(er,g,r,b)
        assert ca['negative']==cb['negative']==6 and b>a
        out.append({'j':j,'t':str(t),'gap_lower':str(b-a),'cuts':[ca,cb]})
        if j%10==0: print(j,'gap bound',float(b-a),flush=True)
    assert 3*F(74,128)**2>1 # covers pi since tan(pi/6)=1/sqrt3
    gmin=min(F(x['gap_lower']) for x in out); lower=gmin-F(3,64)
    assert lower>0
    data={'status':'PASS','scope':'clean phi=theta_y=0 rank-six full theta_x loop, finite only','dimension':816,'dyadic_scale':cert.S,'mesh_points':len(out),'exact_inertia_comparisons':2*len(out),'sample_gap_min_lower':str(gmin),'nearest_angle_distance_upper':'3/128','gap_lipschitz_constant':2,'global_gap_lower':str(lower),'certificates':out}
    (ROOT/'results/R21_flux_line.json').write_text(json.dumps(data,indent=2)+'\n'); print('PASS',gmin,lower,flush=True)
if __name__=='__main__':run()
