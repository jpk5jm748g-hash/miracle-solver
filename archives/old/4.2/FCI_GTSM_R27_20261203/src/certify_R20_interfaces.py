#!/usr/bin/env python3
"""R20 exact finite tests. The infinite-volume rare-region proof is analytic.
R19's rational congruence verifier is reused, with no floating eigenvalue treated as a certificate.
"""
from fractions import Fraction as F
from pathlib import Path
import itertools,json,math
import numpy as np
from scipy.sparse import csr_matrix, coo_matrix
import certify_R19_interfaces as cert19
from certify_R19_interfaces import build,witness,compare
from ed_fci import fermion_sign
ROOT=Path(__file__).resolve().parent.parent

def inversion(st):
    ix={s:i for i,s in enumerate(st)}; pp=[];ss=[]
    for s in st:
        js=[j for j in range(18) if s>>j&1]
        ks=[2*(3*(2-j//6)+(2-(j//2)%3))+j%2 for j in js]
        pp.append(ix[sum(1<<j for j in ks)])
        ss.append((-1)**(sum(j%2 for j in js)+sum(ks[i]>ks[j] for i in range(len(ks)) for j in range(i+1,len(ks)))))
    p,s=np.array(pp),np.array(ss);assert np.array_equal(p[p],np.arange(len(p))) and np.all(s*s[p]==1)
    return p,s

def parity_basis(p,s,sign):
    rows=[];cols=[];data=[];n=0
    for i,j in enumerate(p):
        if j<i:continue
        if j==i:
            if s[i]!=sign:continue
            rows.append(i);cols.append(n);data.append(1)
        else:
            rows.extend((i,j));cols.extend((n,n));data.extend((1,sign*int(s[i])))
        n+=1
    return coo_matrix((np.array(data,dtype=np.int64),(rows,cols)),shape=(len(p),n)).tocsr()

def corners():
    # strict rational cuts chosen between E6 and E7; full-space dimension 816.
    cuts={(0,0,0):('-4.91','-4.74'),(1,0,0):('-5.05','-4.865'),(0,1,0):('-5.05','-4.865'),(1,1,0):('-5.42','-4.72'),(0,0,1):('-5.155','-5.142'),(1,0,1):('-5.185','-5.15'),(0,1,1):('-5.20','-4.96'),(1,1,1):('-5.17','-5.05')}
    results={};prod=1
    for bits,ts in cuts.items():
        A,B,den,st=build(3,3,3,signx=(-1)**bits[0],signy=(-1)**bits[1],signphi=(-1)**bits[2]);e,er,qr,qi,g,r=witness(A,B,den)
        cert=[compare(er,g,r,F(t)) for t in ts];assert [c['negative'] for c in cert]==[6,6]
        entry={'cuts':cert,'gap6_strict_lower':str(F(ts[1])-F(ts[0])),'diagnostic_first_seven':e[:7].tolist()}
        if bits[2]==0:
            p,s=inversion(st)
            for H in (A,B):assert (H[p,:][:,p].multiply(s[:,None]).multiply(s[None,:]).tocsr()-H).nnz==0
            # Congruence on the exact parity subspace, no sqrt(2) needed.
            t=F(ts[0]);K=A*t.denominator-csr_matrix(np.eye(len(st),dtype=np.int64))*(den*t.numerator);J=B*t.denominator
            counts={}
            for sign in (1,-1):
                W=parity_basis(p,s,sign); R=(W.T@K@W).tocsr();I=(W.T@J@W).tocsr()
                old=cert19.S;cert19.S=2**22
                try:
                    _,er2,_,_,g2,r2=witness(R,I,den*t.denominator)
                    c=compare(er2,g2,r2,F(0))
                finally:cert19.S=old
                counts[str(sign)]={'dimension':W.shape[1],'certificate':c,'dyadic_scale':2**22}
            assert sum(v['certificate']['negative'] for v in counts.values())==6
            parity=(-1)**counts['-1']['certificate']['negative'];prod*=parity
            entry['inversion']=counts;entry['det_inversion']=parity
        results[str(bits)]=entry
        print(bits,entry['gap6_strict_lower'],entry.get('det_inversion'),flush=True)
    return results,prod

def rare_patch_arithmetic():
    out=[]
    # The proof uses inequalities, not sampling of astronomically rare events.
    for q,A,eps in [(3,F(1),F(1,10)),(3,F(1,10),F(1,100)),(6,F(10),F(1,10)),(1,F(1),F(1,2))]:
        C=12*(16+A);s=eps/(4*q);n=math.ceil((2*C+4)/s)+1
        levels=[-C-2+j*s for j in range(n)]
        assert levels[q-1]+s/4<-C and levels[-q]-s/4>C
        assert q*F(3,2)*s+eps/2<eps
        # patch: 3n+2 by 3 sites; B0 <= 4 times sites (all links touching patch)
        sites=(3*n+2)*3;T=4*sites;delta=eps/2;R=C+T+T*T/delta+1
        assert R-C-T-T*T/delta==1
        out.append({'q':q,'A':str(A),'epsilon':str(eps),'C':str(C),'active_orbitals':n,'patch_sites':sites,'spacing':str(s),'hopping_norm_bound':T,'barrier_threshold':str(R)})
    return out

def comparator_and_cover():
    cases=[]
    for lx,ly in [(3,2),(3,3),(6,2)]:
        M=lx*ly;N=M//3
        zero=[];first=None
        for picks in itertools.combinations(range(2*M),N):
            st=set(picks)
            v=lambda x,y:int(2*((y%ly)*lx+x%lx) in st)
            energy=sum((sum(v(x+j,y) for j in range(3))-1)**2+(v(x,y)-v(x,y+1))**2 for x in range(lx) for y in range(ly))+sum(j%2 for j in st)
            if energy==0:zero.append(picks)
            else:first=energy if first is None else min(first,energy)
        assert len(zero)==3 and first>=1
        assert sorted(int(0 in p) for p in zero)==[0,0,1]
        cases.append({'Lx':lx,'Ly':ly,'N':N,'zero_count':len(zero),'gap':first})
    # Canonical order (+0,+1,-0,-1); expand e0^*e1^* and o0^*o1^*.
    even={(0,1):F(1,2),(0,3):F(1,2),(1,2):F(-1,2),(2,3):F(1,2)}
    odd={(0,1):F(1,2),(0,3):F(-1,2),(1,2):F(1,2),(2,3):F(1,2)}
    assert sum(v*v for v in even.values())==sum(v*v for v in odd.values())==1
    assert sum(even[k]*odd[k] for k in even)==0
    cross=sum(2*even[k]*odd[k] for k in [(0,1),(2,3)])
    assert cross==1
    return {'stripe_comparator':cases,'pair_conversion_U2':str(cross)}

if __name__=='__main__':
    co,par=corners();rr=rare_patch_arithmetic();cc=comparator_and_cover()
    result={'status':'PASS','corner_rank6':co,'conditional_clean_phi0_Chern_parity':par,'rare_patch_exact_parameter_checks':rr,'comparator_and_cover':cc,'scope':'finite rank-six corner gaps and conditional parity only; analytic rare-region proof is not a simulation'}
    (ROOT/'results/R20_interfaces.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',par,flush=True)
