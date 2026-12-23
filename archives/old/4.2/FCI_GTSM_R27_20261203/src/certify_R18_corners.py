#!/usr/bin/env python3
"""Exact dyadic enclosure of physical (0,pi),(pi,pi) spectra.
Approximate irrational uniform phases by rational scalars; rigorously carry
phase error via Weyl, never identify the approximate phases with exact pi.
"""
from fractions import Fraction as F
import itertools, math, json
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix
from scipy.linalg import eigh
import certify_R16_momentum_blocks as r
from diagnose_R16_static import exact_float_basis
from ed_fci import fermion_sign
D=r.D; d=2**14; sw=2**18; S=2**24
r.S=sw

def directional(axis):
    tr=[[[1,0],[0,-1]],[[1,1],[-1,-1]]][axis]
    ti=[[[0,1],[1,0]],[[0,0],[0,0]]][axis]
    terms=[]
    for x,y,a,b in itertools.product(range(3),range(4),range(2),range(2)):
        j=2*(((y+(axis==1))%4)*3+(x+(axis==0))%3)+a;i=2*(y*3+x)+b
        if tr[a][b] or ti[a][b]:terms.append((j,i,tr[a][b],ti[a][b]))
    rows=[];cols=[];re=[];im=[]
    for c,s in enumerate(r.ST):
        for j,i,a,b in terms:
            z=fermion_sign(s,i,j)
            if z:
                t,sg=z;rows.append(r.INDEX[t]);cols.append(c);re.append(sg*a);im.append(sg*b)
    return tuple(coo_matrix((np.array(v,dtype=np.int64),(rows,cols)),shape=(D,D)).tocsr() for v in (re,im))

def matrix(A,B,dirs,phases):
    A=d*A;B=d*B
    for (R,I),(u,v) in zip(dirs,phases):
        X=(u-d)*R-v*I;Y=(u-d)*I+v*R
        A=A+X+X.T;B=B+Y-Y.T
    A.eliminate_zeros();B.eliminate_zeros();assert (A-A.T).nnz==0 and (B+B.T).nnz==0
    return A,B

def block(A,B,Wr,Wi):
    n=Wr.shape[1];row=int(np.max(np.asarray((abs(A)+abs(B)).sum(axis=1))))
    assert 12*row*sw*sw<2**62
    ar=A@Wr-B@Wi;ai=A@Wi+B@Wr
    br=(Wr.T@ar+Wi.T@ai).toarray();bi=(Wr.T@ai-Wi.T@ar).toarray()
    assert np.array_equal(br,br.T) and np.array_equal(bi,-bi.T)
    assert (2*d*sw*sw)%S==0
    Cr=r.truncdiv(br,(2*d*sw*sw)//S);Ci=r.truncdiv(bi,(2*d*sw*sw)//S)
    ce=F(row,2*d)*(2+F(5,sw))*F(5,sw)+F(2*n,S)
    e,Q=eigh((Cr+1j*Ci)/S,driver='evd');er=np.rint(e*S).astype(np.int64)
    Rr=np.rint(Q.real*S).astype(np.int64);Ri=np.rint(Q.imag*S).astype(np.int64)
    assert int(np.max(np.sum(Rr*Rr+Ri*Ri,axis=0,dtype=np.int64)))<2*S*S and 4*S*S<2**53
    u,v=Rr.astype(float),Ri.astype(float)
    Gr=(u.T@u+v.T@v).astype(np.int64)-np.eye(n,dtype=np.int64)*S*S
    Gi=(u.T@v-v.T@u).astype(np.int64)
    g=F(r.mat_bound(Gr,Gi),S*S);assert g<F(1,2)
    crows=r.mat_bound(Cr,Ci);qmax=int(np.max(np.abs(Rr)+np.abs(Ri)));emax=int(np.max(np.abs(er)))
    assert (crows+emax)*qmax<2**62
    CR,CI=csr_matrix(Cr),csr_matrix(Ci)
    Dr=CR@Rr-CI@Ri-Rr*er[None,:];Di=CR@Ri+CI@Rr-Ri*er[None,:]
    res=F(r.mat_bound(Dr,Di),S*S)
    return er,g,res,ce

def main():
    A,B=r.exact_h2();dirs=[directional(0),directional(1)]
    a=math.isqrt(3*d*d//4);b=math.isqrt(d*d//2)
    assert a*a<3*d*d//4<(a+1)**2 and b*b<d*d//2<(b+1)**2
    out={}
    for name,phases,phase_err in [('0_pi',[(d,0),(b,-b)],F(24,d)),('pi_pi',[(d//2,-a),(b,-b)],F(36,d))]:
        X,Y=matrix(A,B,dirs,phases);orbs=r.make_orbits(X,Y);raw={};levels=[]
        for k in itertools.product(range(3),range(4)):
            er,g,res,ce=block(X,Y,*r.orbit_basis(orbs,*k));raw[k]=er,g,res,ce;levels.extend((int(e),k) for e in er[:5]);print(name,k,'first',float(er[0]/S),flush=True)
        levels.sort();print('lowest',[(e/S,k) for e,k in levels[:6]],flush=True)
        # Use independent approximate levels only to propose rational cuts.
        # Certify any isolated lowest three cluster, or report that the
        # selected cuts cannot certify it. Also certify a rank-q enclosure
        # below next resolvable gap if rank 3 is not separated.
        chosen=None
        for q in [3,4,5,6,7,8]:
            l,u=F(levels[q-1][0],S),F(levels[q][0],S)
            if u-l<F(3,100):continue
            cut0=F(math.ceil(1000*(l+(u-l)/4)),1000);cut1=F(math.floor(1000*(u-(u-l)/4)),1000)
            if cut1-cut0<=2*phase_err:continue
            dat={};passed=True
            for k,(er,g,res,ce) in raw.items():
                cert=[]
                for t in [cut0,cut1]:
                    z=[F(int(e),S)-t for e in er];err=g*max(map(abs,z))+2*res+2*ce;mar=min(map(abs,z))
                    if not err<mar:passed=False
                    cert.append({'cut':str(t),'negative':sum(x<0 for x in z),'error':str(err),'margin':str(mar)})
                dat[str(k)]={'dimension':len(er),'certificates':cert}
            if passed and [sum(v['certificates'][j]['negative'] for v in dat.values()) for j in range(2)]==[q,q]:
                chosen={'rank':q,'cuts':[str(cut0),str(cut1)],'phase_matrix_error_upper':str(phase_err),'physical_gap_strict_lower':str(cut1-cut0-2*phase_err),'sector_ranks':{k:v['certificates'][0]['negative'] for k,v in dat.items() if v['certificates'][0]['negative']},'certificates':dat};break
        assert chosen is not None,name
        assert chosen['rank']==3 and sum(v['dimension'] for v in chosen['certificates'].values())==D
        expected={'(0, 2)':1,'(1, 0)':1,'(2, 0)':1} if name=='0_pi' else {'(0, 0)':1,'(1, 0)':1,'(2, 2)':1}
        assert chosen['sector_ranks']==expected
        assert F(chosen['physical_gap_strict_lower'])> (F(193,1000) if name=='0_pi' else F(766,10000))
        out[name]={'phases':phases,'denominator':d,'certificate':chosen,'first_eight_diagnostic':[(e/S,k) for e,k in levels[:8]]}
        print(name,'PASS rank',chosen['rank'],'gap',chosen['physical_gap_strict_lower'],flush=True)
    (r.ROOT/'results/R18_corners.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
