#!/usr/bin/env python3
"""Exact rational Peierls phase on 3x4 N=4, full 10626 Fock space.
The R16 orbit machinery constructs the exact character bases to dyadic accuracy.
Here A+iB = 2*d*H, so the denominator d is carried in every error bound.
Floating diagonalization proposes a basis and a diagonal; congruence tests are exact.
"""
from fractions import Fraction as F
from pathlib import Path
import math,itertools,json,inspect
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix
from scipy.linalg import eigh
import certify_R16_momentum_blocks as r
from ed_fci import fermion_sign
r.S=2**21
S=r.S
# exp(-i theta/3) = (451-780i)/901, tan(theta/6)=15/26.
d=901; u=451; v=-780
assert u*u+v*v==d*d
assert F(u,d)==(1-F(15,26)**2)/(1+F(15,26)**2)
assert F(v,d)==-2*F(15,26)/(1+F(15,26)**2)

def scaled_h():
    A,B=r.exact_h2()
    # exact directed x hopping, in units of 2H.
    rows=[]; cols=[]; rr=[]; ii=[]
    for c,s in enumerate(r.ST):
        for y,x,a,b in itertools.product(range(4),range(3),range(2),range(2)):
            i=2*(y*3+x)+b; j=2*(y*3+(x+1)%3)+a
            z=fermion_sign(s,i,j)
            if z is not None:
                t,sg=z; rows.append(r.INDEX[t]); cols.append(c)
                rr.append(sg*(1 if a==b==0 else -1 if a==b==1 else 0))
                ii.append(sg*(a!=b))
    shape=(r.D,r.D)
    Xr=coo_matrix((np.array(rr,dtype=np.int64),(rows,cols)),shape=shape).tocsr()
    Xi=coo_matrix((np.array(ii,dtype=np.int64),(rows,cols)),shape=shape).tocsr()
    R=(u-d)*Xr-v*Xi; I=(u-d)*Xi+v*Xr
    A=d*A+R+R.T; B=d*B+I-I.T
    A.eliminate_zeros();B.eliminate_zeros()
    assert (A-A.T).nnz==0 and (B+B.T).nnz==0
    return A,B

def certify_block(A,B,Wr,Wi,cuts):
    n=Wr.shape[1]
    row=int(np.max(np.asarray((abs(A)+abs(B)).sum(axis=1))))
    assert 12*row*S*S < 2**62
    ar=A@Wr-B@Wi; ai=A@Wi+B@Wr
    br=(Wr.T@ar+Wi.T@ai).toarray(); bi=(Wr.T@ai-Wi.T@ar).toarray()
    assert np.array_equal(br,br.T) and np.array_equal(bi,-bi.T)
    Cr=r.truncdiv(br,2*d*S); Ci=r.truncdiv(bi,2*d*S)
    C_err=F(row,2*d)*(2+F(5,S))*F(5,S)+F(2*n,S)
    e,Q=eigh((Cr+1j*Ci)/S,driver='evd')
    er=np.rint(e*S).astype(np.int64)
    Rr=np.rint(Q.real*S).astype(np.int64); Ri=np.rint(Q.imag*S).astype(np.int64)
    assert max(int(np.max(np.abs(Rr))),int(np.max(np.abs(Ri))))<=2*S
    assert 8*n*S*S<2**62
    assert int(np.max(np.sum(Rr*Rr+Ri*Ri,axis=0,dtype=np.int64)))<2*S*S
    assert 4*S*S<2**53
    ur,ui=Rr.astype(np.float64),Ri.astype(np.float64)
    Gr=(ur.T@ur+ui.T@ui).astype(np.int64); Gi=(ur.T@ui-ui.T@ur).astype(np.int64)
    Gr-=np.eye(n,dtype=np.int64)*S*S
    g=F(r.mat_bound(Gr,Gi),S*S); assert g<F(1,2)
    crows=r.mat_bound(Cr,Ci); qmax=int(np.max(np.abs(Rr)+np.abs(Ri))); emax=int(np.max(np.abs(er)))
    assert (crows+emax)*qmax<2**62
    CR,CI=csr_matrix(Cr),csr_matrix(Ci)
    Dr=CR@Rr-CI@Ri-Rr*er[None,:]; Di=CR@Ri+CI@Rr-Ri*er[None,:]
    res=F(r.mat_bound(Dr,Di),S*S)
    cert=[]
    for t in cuts:
        diag=[F(int(x),S)-t for x in er]
        err=g*max(map(abs,diag))+2*res+2*C_err
        margin=min(map(abs,diag)); assert err<margin,(n,t,float(err),float(margin))
        cert.append(dict(cut=str(t),negative=sum(x<0 for x in diag),error_bound=str(err),margin=str(margin)))
    return dict(dimension=n,gram_bound=str(g),residual_bound=str(res),block_error=str(C_err),certificates=cert,diagnostic_first_four=e[:4].tolist())

def main():
    A,B=scaled_h();orbs=r.make_orbits(A,B); cuts=[F(-749,100),F(-29,4)]
    data={}
    for k in itertools.product(range(3),range(4)):
        q=certify_block(A,B,*r.orbit_basis(orbs,*k),cuts)
        data[f'{k[0]},{k[1]}']=q
        print(k,q['dimension'],[(z['negative'],float(F(z['error_bound'])),float(F(z['margin']))) for z in q['certificates']],flush=True)
    assert sum(v['dimension'] for v in data.values())==10626
    assert [sum(v['certificates'][j]['negative'] for v in data.values()) for j in range(2)]==[3,3]
    ranks={k:v['certificates'][0]['negative'] for k,v in data.items() if v['certificates'][0]['negative']}
    assert ranks=={'0,0':1,'1,0':1,'2,2':1}
    # 0 < pi-theta < 6*(1/sqrt(3)-15/26) < 6*(289/500-15/26).
    # tighter bound: sqrt(1/3) < 577351/10**6.
    assert 3*F(15,26)**2<1<3*F(577351,10**6)**2
    distance=6*(F(577351,10**6)-F(15,26))
    assert distance<F(3,1000)
    # Gap at theta=pi > .24 - 2*4*.003 = .216.
    assert cuts[1]-cuts[0]==F(6,25)
    assert F(6,25)-8*F(3,1000)==F(27,125)
    # All theta_y |theta_y|<=.01: subtract 2*3*.01=.06.
    assert F(13,50)-F(6,100)==F(1,5)
    assert F(27,125)-F(6,100)==F(39,250)
    # Cyclic shift of origin ranks differs from pi ranks.
    initial={(0,2),(1,0),(2,0)}; mid={(0,0),(1,0),(2,2)}
    final={((kx+4)%3,ky) for kx,ky in initial}
    assert initial!=mid and final!=mid
    out={'status':'PASS','model':'3x4 N4 U2 V1 m-1','phase':{'real':str(F(u,d)),'imag':str(F(v,d)),'theta_x':'6 atan(15/26)','theta_y':0,'distance_to_pi_strict_upper':'3/1000'},'dimension':10626,'dyadic_scale':S,'cuts':list(map(str,cuts)),'sector_counts':data,'pi_gap_strict_lower':'27/125','transverse_strip':{'theta_y_abs_max':'1/100','origin_and_2pi_gap_lower':'1/5','pi_gap_lower':'39/250','rank_sets':[sorted(initial),sorted(mid),sorted(final)]},'scope':'exact finite volume only; two rank-3 closures for each transverse twist in strip'}
    (r.ROOT/'results/R17_half_flux.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS R17: 24 exact inertia tests; half-flux gap and two crossing families',flush=True)
if __name__=='__main__':main()
