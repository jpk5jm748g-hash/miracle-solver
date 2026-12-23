"""Exact infinite Matsubara threshold certificates for the R007 printed-spectrum model.
Only Python arithmetic is used for verification. NumPy selects trial Cholesky factors
and negative directions; all accepted inequalities are exact integers or fractions.
Scope: fixed finite spectral input, not continuous material Eliashberg theory.
"""
from pathlib import Path
import json, math
import numpy as np
from fractions import Fraction as F
from r007_pairing_verify import P0,P1,floor,ceil
ROOT=Path(__file__).resolve().parent
S=10**12
N=256
R=10**7 # rational factor denominator
Q=R**2//S;assert Q*S==R**2
KB=F('0.00008617333262145')/F('13.605693122994')

def spectral_input(modes):
    rows=[(F(r['weight'])*F(r['lambda_printed']),F(r['w2_Ry2'])) for r in modes if not r['gamma_excluded']]
    assert all(l>=0 and w>0 for l,w in rows)
    return rows

def intervals(rows,T,N):
    t=T*KB; Llo=[]; Lhi=[]
    # Round each individual term outward before summation to avoid large common denominators.
    for j in range(3*N+1):
        Llo.append(sum(floor(S*l*w/(w+4*t*t*j*j*P1)) for l,w in rows))
        Lhi.append(sum(ceil(S*l*w/(w+4*t*t*j*j*P0)) for l,w in rows))
    C=sum(l*w for l,w in rows)/(4*t*t*P0)
    return Llo,Lhi,C

def cutoffs(T,N,phonon_only):
    if phonon_only: return [False]*N
    chi=[]
    for n in range(N):
        z=(T*(2*n+1))**2
        assert z*P1<=1000**2 or z*P0>1000**2
        chi.append(z*P1<=1000**2)
    assert (T*(2*N+1))**2*P0>1000**2
    return chi

def build(modes,T,N,delta,phonon_only):
    rows=spectral_input(modes); lo,hi,C=intervals(rows,T,N)
    chi=cutoffs(T,N,phonon_only)
    # For phonon_only, compare to B*=2n+1+L0 and remove Coulomb repulsion.
    Blo=[(2*n+1)*S+lo[0]+(0 if phonon_only else 2*sum(lo[1:n+1])) for n in range(N)]
    Bhi=[(2*n+1)*S+hi[0]+(0 if phonon_only else 2*sum(hi[1:n+1])) for n in range(N)]
    mid=np.empty((N,N),dtype=np.int64); err=np.empty_like(mid)
    for n in range(N):
        for m in range(N):
            l=-hi[abs(n-m)]-hi[n+m+1]+int(chi[n] and chi[m])*S//5
            h=-lo[abs(n-m)]-lo[n+m+1]+int(chi[n] and chi[m])*S//5
            if n==m:
                l+=floor((1-delta)*Blo[n]); h+=ceil((1-delta)*Bhi[n])
            assert l<=h; c=(l+h)//2
            mid[n,m]=c; err[n,m]=max(c-l,h-c)
    assert np.array_equal(mid,mid.T) and np.array_equal(err,err.T)
    return mid,err,Blo,Bhi,lo,hi,C

def exact_factor(mid,err):
    # Approximate factor of Hmid/S - eta I; the subsequent integer check is sufficient.
    # eta chosen conservatively from smallest numerical eigenvalue (not part of proof).
    eta=min(.01,float(np.linalg.eigvalsh(mid.astype(float)/S)[0])/4)
    assert eta>0
    L=np.linalg.cholesky(mid.astype(float)/S-eta*np.eye(len(mid)))
    M=np.rint(R*L).astype(np.int64)
    margin=verify_factor(mid,err,M)
    return margin,M

def verify_factor(mid,err,M):
    # Exact check of the stored factor; no floating-point eigenvalues or pivots.
    N=len(mid); maxH=max(abs(int(x)) for x in mid.flat); maxE=max(int(x) for x in err.flat)
    maxrow=max(sum(int(x)**2 for x in row) for row in M)
    # Cauchy-Schwarz bounds all partial dot products, and subtraction is safe.
    assert Q*maxH+maxrow<2**63
    D=Q*mid-M@M.T
    assert np.array_equal(D,D.T)
    margins=[2*int(D[i,i])-sum(abs(int(x)) for x in D[i])-Q*sum(int(x) for x in err[i]) for i in range(N)]
    assert min(margins)>0, min(margins)
    return min(margins)

def tail_bounds(Blo,hi,C,N):
    # K tail: weighted Schur test with weights sqrt(B_n); row sum of phonon numerator <= L0+2sum L_j.
    s=F(hi[0]+2*sum(hi[1:]),S)+2*C/(3*N)
    tau=s/(2*N+1)
    # Off-diagonal block Frobenius norm squared; explicit part outward rounded.
    cross=0
    for n in range(N):
        for m in range(N,2*N):
            u=hi[m-n]+hi[m+n+1]
            # u^2/[S*Blo[n]*(2m+1)] rounded upward to 1/S.
            cross+=(u*u+Blo[n]*(2*m+1)-1)//(Blo[n]*(2*m+1))
    # For m>=2N, L_{m-n}+L_{m+n+1} <=5C/m^2.
    rest=F(25,2)*C*C*sum(F(1,2*n+1) for n in range(N))*(F(1,(2*N)**5)+F(1,4*(2*N)**4))
    return tau,F(cross,S)+rest

def certificate(modes,T,delta,phonon_only=False,negative=False,N=N,saved=None):
    mid,err,Blo,Bhi,lo,hi,C=build(modes,T,N,delta,phonon_only)
    if negative:
        if saved is None:
            _,v=np.linalg.eigh(mid.astype(float)/S); v=np.rint(v[:,0]*10**7).astype(np.int64).astype(object)
        else: v=np.asarray(saved['vector'],dtype=object)
        M=mid.astype(object); E=err.astype(object); w=np.abs(v)
        q=int(v@M@v+w@E@w); assert q<0
        return dict(result='infinite_lambda_gt_1',T_K=str(T),N=N,delta=str(delta),negative_quadratic_upper=str(q),vector=[int(z) for z in v])
    tau,cross2=tail_bounds(Blo,hi,C,N)
    assert tau<1 and cross2<delta*(1-tau)
    if saved is None: margin,M=exact_factor(mid,err)
    else:
        M=np.asarray(saved['factor'],dtype=np.int64); margin=verify_factor(mid,err,M)
    return dict(result='infinite_lambda_lt_1' if not phonon_only else 'all_T_ge_T0_lambda_lt_1',T_K=str(T),N=N,delta=str(delta),tau_upper=float(tau),cross_norm_squared_upper=float(cross2),schur_margin_lower=float(delta*(1-tau)-cross2),exact_factor_margin=margin,factor=M.tolist(),tau_rational=str(tau),cross_rational=str(cross2))

def main(check=False):
    assert (F('2.19')*145)**2*P1 < 1000**2
    assert (F('2.175')*147)**2*P0 > 1000**2
    data=json.loads((ROOT/'r006_material_audit.json').read_text())['Al']; cases=[(7.5,F('2.175'),F(0),False,True,256),(7.5,F('2.19'),F('0.0007'),False,False,256),(7.5,F('2.15'),F(0),False,True,256),(7.5,F('2.2'),F('0.001'),False,False,256),(7.5,F(4),F('0.1'),False,False,128),(6.75,F(2),F('0.6'),False,False,128),(6.75,F(4),F('0.6'),False,False,128),(6.75,F(2),F('0.1'),True,False,256)]
    old=json.loads((ROOT/'r008_pairing_tail.json').read_text()) if check else None;out=[]
    for i,(a,T,d,po,neg,N) in enumerate(cases):
        x=next(z for z in data if z['alat_bohr']==a);r=next(r for r in x['rows'] if r['width_Ry']==.02)
        cert=certificate(r['modes'],T,d,po,neg,N,old[i] if check else None);cert.update(alat_bohr=a,phonon_only=po,source_artifact=x['artifact'])
        if check: assert cert==old[i]
        out.append(cert);print({k:v for k,v in cert.items() if k not in ('factor','vector','tau_rational','cross_rational')},flush=True)
    if not check:(ROOT/'r008_pairing_tail.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':
    import sys
    main('--verify' in sys.argv)
