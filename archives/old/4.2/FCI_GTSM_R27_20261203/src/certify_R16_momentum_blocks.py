#!/usr/bin/env python3
"""R16: integer/dyadic a posteriori inertia certification of 3x4 N=4.
Floating eigh proposes witnesses only. All final inequalities use exact integer
operations, including binary64 GEMM of integers with all partial sums <2**53.
No assertion about the thermodynamic limit follows from these finite counts.
"""
from pathlib import Path
from fractions import Fraction as F
import itertools, json, math
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.linalg import eigh
from ed_fci import bitstates, fermion_sign, neighbor_edges
Lx,Ly,N=3,4,4
S=2**24
D=math.comb(24,N)
ROOT=Path(__file__).resolve().parent.parent
ST=bitstates(24,N); INDEX={s:i for i,s in enumerate(ST)}
assert len(ST)==D==10626

def exact_h2():
    # Exact Gaussian-integer hopping; no use of floating Hamiltonian builder.
    tr=[[[1,0],[0,-1]],[[1,1],[-1,-1]]]
    ti=[[[0,1],[1,0]],[[0,0],[0,0]]]
    terms=[]
    for y in range(Ly):
        for x in range(Lx):
            i=2*(y*Lx+x)
            for ax,(dx,dy) in enumerate(((1,0),(0,1))):
                j=2*(((y+dy)%Ly)*Lx+(x+dx)%Lx)
                for a,b in itertools.product(range(2),repeat=2):
                    r,v=tr[ax][a][b],ti[ax][a][b]
                    if r or v: terms.extend(((j+a,i+b,r,v),(i+b,j+a,r,-v)))
    rows=[]; cols=[]; rs=[]; ims=[]
    edges=neighbor_edges(Lx,Ly)
    for c,s in enumerate(ST):
        occ=[(s>>j)&1 for j in range(24)]
        nn=[occ[2*j]+occ[2*j+1] for j in range(12)]
        v=2*sum((-1 if j%2==0 else 1)*occ[j] for j in range(24))
        v+=4*sum(occ[2*j]*occ[2*j+1] for j in range(12))+2*sum(nn[a]*nn[b] for a,b in edges)
        rows.append(c);cols.append(c);rs.append(v);ims.append(0)
        for i,j,r,t in terms:
            fs=fermion_sign(s,j,i)
            if fs is not None:
                ns,sgn=fs; rows.append(INDEX[ns]);cols.append(c);rs.append(sgn*r);ims.append(sgn*t)
    A=coo_matrix((np.array(rs,dtype=np.int64),(rows,cols)),shape=(D,D)).tocsr()
    B=coo_matrix((np.array(ims,dtype=np.int64),(rows,cols)),shape=(D,D)).tocsr()
    A.eliminate_zeros();B.eliminate_zeros()
    assert (A-A.T).nnz==0 and (B+B.T).nnz==0
    return A,B

def translate(s,dx,dy):
    js=[j for j in range(24) if s>>j&1]
    ks=[2*(((j//2//Lx+dy)%Ly)*Lx+(j//2%Lx+dx)%Lx)+j%2 for j in js]
    p=sum(ks[i]>ks[j] for i in range(N) for j in range(i+1,N))
    return INDEX[sum(1<<k for k in ks)],(-1)**p

def make_orbits(A,B):
    # Verify exact signed CAR translation symmetry of every entry.
    for dx,dy in [(1,0),(0,1)]:
        ps,sg=map(np.array,zip(*(translate(s,dx,dy) for s in ST)))
        assert len(set(ps))==D
        for Z in (A,B):
            ZZ=Z[ps,:][:,ps].multiply(sg[:,None]).multiply(sg[None,:])
            assert (ZZ-Z).nnz==0
    seen=set(); out=[]
    for i,s in enumerate(ST):
        if i in seen:continue
        orb=[(x,y,*translate(s,x,y)) for x in range(3) for y in range(4)]
        seen.update(t[2] for t in orb);out.append(orb)
    assert len(seen)==D
    return out

# cos(p*pi/6) as signed sqrt(a/b); sin via cos(p-3).
COS=[(1,1,1),(1,3,4),(1,1,4),(0,0,1),(-1,1,4),(-1,3,4),(-1,1,1),(-1,3,4),(-1,1,4),(0,0,1),(1,1,4),(1,3,4)]
def fixed_cos(p,n):
    sg,a,b=COS[p%12]
    v=math.isqrt((S*S*a)//(b*n))
    assert v*v*b*n<=S*S*a<(v+1)**2*b*n
    return sg*v

def orbit_basis(orbs,kx,ky):
    rows=[];cols=[];rr=[];ii=[];dim=0
    for orb in orbs:
        v={}
        for x,y,j,sg in orb:
            p=(-4*kx*x-3*ky*y+(6 if sg<0 else 0))%12
            if j in v and v[j]!=p:break
            v[j]=p
        else:
            for j,p in v.items():
                rows.append(j);cols.append(dim);rr.append(fixed_cos(p,len(v)));ii.append(fixed_cos(p-3,len(v)))
            dim+=1
    shape=(D,dim)
    return (coo_matrix((np.array(rr,dtype=np.int64),(rows,cols)),shape=shape).tocsr(),
            coo_matrix((np.array(ii,dtype=np.int64),(rows,cols)),shape=shape).tocsr())

def max_row_abs(a,b):
    ma=max(int(np.max(np.abs(a))),int(np.max(np.abs(b))))
    assert 2*a.shape[1]*ma<2**62
    return int(np.max(np.sum(np.abs(a)+np.abs(b),axis=1,dtype=np.int64)))
def mat_bound(a,b):return max(max_row_abs(a,b),max_row_abs(a.T,b.T))
def truncdiv(z,d):return np.sign(z)*(np.abs(z)//d)

def certify_block(A,B,Wr,Wi,cuts):
    n=Wr.shape[1]
    row=int(np.max(np.asarray((abs(A)+abs(B)).sum(axis=1))))
    assert 12*row*S*S < 2**62 # integer products/sums, including paired real/imag
    ar=A@Wr-B@Wi;ai=A@Wi+B@Wr
    br=(Wr.T@ar+Wi.T@ai).toarray();bi=(Wr.T@ai-Wi.T@ar).toarray()
    assert np.array_equal(br,br.T) and np.array_equal(bi,-bi.T)
    # Dyadic matrix C=(Cr+iCi)/S approximates the exact sector Hamiltonian.
    Cr=truncdiv(br,2*S);Ci=truncdiv(bi,2*S)
    C_err=F(row,2)*(2+F(5,S))*F(5,S)+F(2*n,S)
    e,Q=eigh((Cr+1j*Ci)/S,driver='evd')
    er=np.rint(e*S).astype(np.int64)
    Rr=np.rint(Q.real*S).astype(np.int64);Ri=np.rint(Q.imag*S).astype(np.int64)
    # Exact integer Gram with binary64 GEMM: product and every partial sum
    # are integers of absolute value <2**53 by Cauchy-Schwarz.
    assert max(int(np.max(np.abs(Rr))),int(np.max(np.abs(Ri))))<=2*S
    assert 8*n*S*S<2**62
    assert int(np.max(np.sum(Rr*Rr+Ri*Ri,axis=0,dtype=np.int64)))<2*S*S
    assert 4*S*S<2**53
    ur,ui=Rr.astype(np.float64),Ri.astype(np.float64)
    Gr=(ur.T@ur+ui.T@ui).astype(np.int64);Gi=(ur.T@ui-ui.T@ur).astype(np.int64)
    Gr-=np.eye(n,dtype=np.int64)*S*S
    g=F(mat_bound(Gr,Gi),S*S)
    assert g<F(1,2)
    # Exact sparse integer residual, with explicit overflow bound.
    crows=mat_bound(Cr,Ci);qmax=int(np.max(np.abs(Rr)+np.abs(Ri)));emax=int(np.max(np.abs(er)))
    assert (crows+emax)*qmax<2**62
    CR,CI=csr_matrix(Cr),csr_matrix(Ci)
    Dr=CR@Rr-CI@Ri-Rr*er[None,:];Di=CR@Ri+CI@Rr-Ri*er[None,:]
    res=F(mat_bound(Dr,Di),S*S)
    cert=[]
    for t in cuts:
        diag=[F(int(x),S)-t for x in er]
        # Exact Hermitian congruence Q*(B_exact-t)Q relative to diagonal.
        err=g*max(map(abs,diag))+2*res+2*C_err
        margin=min(map(abs,diag))
        assert err<margin,(n,t,float(err),float(margin))
        cert.append(dict(cut=str(t),negative=sum(x<0 for x in diag),error_bound=str(err),error_decimal=float(err),margin=str(margin),margin_decimal=float(margin)))
    return dict(dimension=n,gram_bound=str(g),residual_bound=str(res),block_error=str(C_err),certificates=cert,diagnostic_first_four=e[:4].tolist())

def main():
    A,B=exact_h2();orbs=make_orbits(A,B)
    cuts=[F(-781,100),F(-151,20)] # -7.81, -7.55
    data={}
    for kx,ky in itertools.product(range(3),range(4)):
        W=orbit_basis(orbs,kx,ky)
        v=certify_block(A,B,*W,cuts)
        data[f'{kx},{ky}']=v
        print(kx,ky,v['dimension'],[(x['negative'],x['error_decimal'],x['margin_decimal']) for x in v['certificates']],flush=True)
    assert sum(v['dimension'] for v in data.values())==D
    assert [sum(v['certificates'][j]['negative'] for v in data.values()) for j in range(2)]==[3,3]
    assert {k:v['certificates'][0]['negative'] for k,v in data.items() if v['certificates'][0]['negative']}=={'0,2':1,'1,0':1,'2,0':1}
    # Exact rational tail for diameter(W)<1/10, sigma=1/200, failure<1/100.
    K=math.comb(24,4)*math.comb(20,4)
    exponent=F(1,10)**2/(4*4*F(1,200)**2)
    assert exponent==25
    taylor=sum((exponent**j/F(math.factorial(j))) for j in range(51))
    assert taylor>100*K
    # Uniform seam-current norm: Jx<=4, Jy<=3. All these are exact.
    assert F(13,50)-2*F(1,40)==F(21,100)
    assert F(21,100)-F(1,10)==F(11,100)
    # Gx shifts kx by N mod Lx, keeping ky. Occupied sectors are not a cycle.
    ranks={(0,2),(1,0),(2,0)}
    assert {( (kx+N)%Lx,ky) for kx,ky in ranks}!=ranks
    out={'gaussian':{'sigma':'1/200','diameter_strict_bound':'1/10','probability_lower_bound':'99/100','K':K,'exponent':str(exponent),'taylor_50_lower_bound':str(taylor)},'collar':{'4_abs_theta_x_plus_3_abs_theta_y_max':'1/40','clean_gap_lower':'21/100','disordered_gap_lower':'11/100'},'status':'PASS','model':'3x4 N4 U2 V1 m-1 zero twists complete Fock space','dimension':D,'orbits':len(orbs),'dyadic_scale':S,'cuts':[str(x) for x in cuts],'strict_gap_lower_bound':'13/50','sector_counts':data,'scope':'strict finite zero-flux gap and exact joint momentum ranks, no thermodynamic claim'}
    (ROOT/'results/R16_momentum_blocks.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS: 10626D, 12 exact sector inertias at both cuts; E4-E3>13/50')
if __name__=='__main__':main()
