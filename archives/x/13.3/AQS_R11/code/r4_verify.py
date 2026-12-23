"""R4 exact certificates: dyadic Majorana/Pfaffian and minimax/readout witnesses.
No floating arithmetic in the certificate; NumPy object arrays hold Python ints.
Small-system SciPy comparisons are diagnostics only.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'

def pfaff(M):
    a=[[F(x) for x in row] for row in M]; n=len(a); assert n%2==0
    for i in range(n):
        assert a[i][i]==0 and all(a[i][j]==-a[j][i] for j in range(n))
    out=F(1)
    for k in range(0,n,2):
        j=next((j for j in range(k+1,n) if a[k][j]),None)
        if j is None:return F(0)
        if j!=k+1:
            a[k+1],a[j]=a[j],a[k+1]
            for row in a:row[k+1],row[j]=row[j],row[k+1]
            out=-out
        p=a[k][k+1];out*=p
        for i in range(k+2,n):
            for j in range(i+1,n):
                a[i][j]-=(a[k][i]*a[k+1][j]-a[k][j]*a[k+1][i])/p
                a[j][i]=-a[i][j]
    return out

def outward(x,scale=10**28):
    a=x*scale
    return F(a.numerator//a.denominator,scale), F(-(-a.numerator//a.denominator),scale)

def majorana(n,site,t=F(6,5),degree=40,bits=100):
    # Physical sites 1..n, decoupled reference 0; site index starts at 1.
    assert 1<=site<=n
    g,j=F(17,100),F(31,100); d=2*(n+1)
    from math import lcm
    scale=lcm((2*g*t).denominator,(2*j*t).denominator)
    q1=int(2*g*t*scale);q2=int(2*j*t*scale)
    # tL antisymmetric tridiagonal, upper diagonal entries
    u=[0]*(d-1)
    for r in range(1,n+1):u[2*r]=q1
    for r in range(1,n):u[2*r+1]=q2
    mx=max(abs(u[r-1] if r else 0)+abs(u[r] if r<d-1 else 0) for r in range(d))
    q=F(mx,scale); assert q<degree+2
    tail=q**(degree+1)/factorial(degree+1)/(1-q/F(degree+2))
    den=scale**degree*factorial(degree)
    power=np.eye(d,dtype=object); numer=power*den
    for m in range(1,degree+1):
        new=np.zeros((d,d),dtype=object)
        for r,v in enumerate(u):
            if v:new[r,:]+=v*power[r+1,:];new[r+1,:]-=v*power[r,:]
        power=new; numer+=power*(scale**(degree-m)*(factorial(degree)//factorial(m)))
    dy=2**bits
    R=np.vectorize(lambda x:round(F(int(x)*dy,den)),otypes=[object])(numer)
    # l1 row error bound, hence also l2. R integer numerator / dy.
    delta=tail+F(d,2*dy)
    cov=np.zeros((d,d),dtype=object)
    for r in range(n):cov[2*r+1,2*r+2]=1;cov[2*r+2,2*r+1]=-1
    # Z_0 Z_site=product of the site consecutive ZZ stabilizers.
    ids=list(range(1,2*site+1)); rows=R[ids,:]
    M=rows@cov@rows.T
    val=pfaff(M.tolist())/dy**(2*len(ids)//2)
    err=(1+delta)**len(ids)-1
    lo=outward(val-err)[0]; hi=outward(val+err)[1]
    return val,err,lo,hi,delta

def dense(n,site,t):
    X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);I=np.eye(2)
    def op(mapping):
        z=np.array([[1.]])
        for k in range(n):z=np.kron(z,mapping.get(k,I))
        return z
    H=sum(.17*op({i:X}) for i in range(n))+sum(.31*op({i:Z,i+1:Z}) for i in range(n-1))
    psi=expm(-1j*float(t)*H)[:,0]
    return float(np.vdot(psi,op({site-1:Z})@psi).real)

def minimax():
    # A=3X+4Z, measure X, absolute coordinate error <=5/13.
    e=F(5,13); x=e; z=F(12,13); assert x*x+z*z==1
    c=F(4,3); norm=F(13,3); assert (3-c)**2+16==norm**2
    lower=3*x+4*z; upper=norm+c*e; assert lower==upper==F(63,13)
    # commuting two-qubit certificate: observe Z1,Z2, target Z1 Z2, means zero.
    # both parity extremes feasible, no reduction in radius.
    even=[F(1,2),0,0,F(1,2)]; odd=[0,F(1,2),F(1,2),0]
    for p in (even,odd):assert sum(p)==1 and p[0]+p[1]-p[2]-p[3]==0 and p[0]-p[1]+p[2]-p[3]==0
    assert even[0]-even[1]-even[2]+even[3]==1 and odd[0]-odd[1]-odd[2]+odd[3]==-1
    # independently calibrated asymmetric binary readout: true +/-1 -> recorded +/-1
    # P(-|+)=1/20, P(+|-)=1/10; exact inverse scores.
    a,b=F(1,20),F(1,10); q=1-a-b; c0=b-a
    sp=(1-c0)/q; sm=(-1-c0)/q
    assert (1-a)*sp+a*sm==1 and b*sp+(1-b)*sm==-1
    # exact 3-site product checks for every latent sign string
    from itertools import product
    for truth in product((1,-1),repeat=3):
        v=F(0)
        for obs in product((1,-1),repeat=3):
            pr=F(1);score=F(1)
            for s,o in zip(truth,obs):
                pr*= (1-a if o==1 else a) if s==1 else (b if o==1 else 1-b)
                score*=sp if o==1 else sm
            v+=pr*score
        assert v==truth[0]*truth[1]*truth[2]
    return dict(minimax_exact_radius=str(lower),dual_coefficient=str(c),dual_norm=str(norm),parity_radius='1',readout_scores=[str(sp),str(sm)],readout_three_site_checks=8,readout_score_range_bound=str(max(abs(sp),abs(sm))**3))

def main():
    out={'provenance':'exact integer/rational model certificates; small dense comparisons floating only; no hardware shots','minimax':minimax()}
    rows=[]
    for n in range(1,6):
        for site in range(1,n+1):
            v,e,lo,hi,de=majorana(n,site)
            ref=dense(n,site,F(6,5)); err=abs(float(v)-ref);assert err<2e-13
            rows.append({'n':n,'site':site,'abs_float_diagnostic':err})
    out['dense_diagnostics']=rows
    # same R2 32-site Hamiltonian and final observable (0-based site 16).
    records=[]
    for t in [F(0),F(3,5),F(6,5)]:
        v,e,lo,hi,de=majorana(32,17,t)
        assert hi-lo<F(1,10**25)
        records.append(dict(time=str(t),interval=[str(lo),str(hi)],interval_decimal=[f'{float(lo):.16f}',f'{float(hi):.16f}'],radius_upper=str(outward(e)[1]),width=str(hi-lo),row_error_upper=str(outward(de)[1])))
    out['majorana_32']=records
    # Independent overlap against archived exact dyadic MPS final expectation.
    from rigorous_mps import normobs
    with np.load(DATA/'rigorous_strang_trajectory.npz',allow_pickle=False) as s:
        mps=[tuple(s[f'40_{i}_{r}'].astype(object) for r in range(2)) for i in range(32)]
        m=normobs(mps,16)
    lo,hi=map(F,records[-1]['interval']); old=json.loads((DATA/'rigorous_strang.json').read_text()); oldlo,oldhi=map(F,old['observable_interval']);assert oldlo<=lo<=hi<=oldhi
    difflo=max(F(0),lo-m,m-hi);diffhi=max(abs(lo-m),abs(hi-m));out['archived_mps_comparison']={'expectation_display':float(m),'actual_model_discrepancy_interval':[str(outward(difflo)[0]),str(outward(diffhi)[1])],'actual_model_discrepancy_display':[float(difflo),float(diffhi)],'inside_R2_interval':True}
    (DATA/'r4_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
