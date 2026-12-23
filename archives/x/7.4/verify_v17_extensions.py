"""Finite local tests of V17 resolvent identities and Gaussian folding.
No finite-volume result is a proof of thermodynamic dc or of the inherited cluster bounds.
"""
from pathlib import Path
import json, math, platform
import numpy as np
import scipy
from scipy.linalg import eigh, expm
from scipy.integrate import quad
from scipy.special import expit
root=Path(__file__).resolve().parent
# Displaced-frame atomic spectrum on a three-site, canonical two-electron chain.
# The oscillator dimension is truncated ONLY in this regression. The untruncated
# proof uses integer oscillator gaps, graph norms, and Gaussian folding.
L=3; occdim=2; U=1.9; g=.6; omega=1.2; beta=.83; mu=.17
v=np.array([.35,-.71,.22]); alpha=g/omega
states=[i for i in range(1<<(2*L)) if i.bit_count()==2]; ind={x:k for k,x in enumerate(states)}
ne=len(states); no=occdim**L; dim=ne*no
occs=np.array([[(st>>i)&1 for i in range(2*L)] for st in states]); ns=occs[:,::2]+occs[:,1::2]
phonons=np.array(list(np.ndindex((occdim,)*L)))
b=np.diag(np.sqrt(np.arange(1,occdim)),1); dis=expm(alpha*(b.T-b)); dism=dis.T

def kron_sites(mats):
    r=np.ones((1,1))
    for m in mats:r=np.kron(r,m)
    return r
E_sites=U*occs[:,::2]*occs[:,1::2]+(v-mu)*ns-(g*g/omega)*ns**2
energies=(E_sites.sum(axis=1)[:,None]+omega*phonons.sum(axis=1)[None,:]).ravel()
H0=np.diag(energies); Hhop=np.zeros((dim,dim)); Phop=np.zeros_like(Hhop)
PN=np.diag(np.repeat(ns@np.arange(L),no))
P0=np.diag((E_sites@np.arange(L))[:,None].repeat(no,axis=1).ravel()+omega*np.tile(phonons@np.arange(L),ne))
comm=lambda a,b:a@b-b@a
for x in range(L-1):
    he=np.zeros((ne,ne))
    for st in states:
        for spin in [0,1]:
            src=2*x+spin; dest=2*(x+1)+spin
            if (st>>src)&1 and not (st>>dest)&1:
                s1=st^(1<<src); s2=s1|(1<<dest)
                parity=(st&((1<<src)-1)).bit_count()+(s1&((1<<dest)-1)).bit_count()
                he[ind[s2],ind[st]]=-(-1)**parity
    m=[np.eye(occdim) for _ in range(L)];m[x]=dism;m[x+1]=dis
    hb=np.kron(he,kron_sites(m)); hb=hb+hb.T
    Hhop+=hb; Phop+=(x+.5)*hb
JN=1j*comm(Hhop,PN); JQ0=1j*(comm(H0,Phop)+comm(Hhop,P0)); JQ1=1j*comm(Hhop,Phop)
d0=energies[:,None]-energies[None,:]
# Exact period identity at finite dimension, with the electronic gap isolated.
# Verify on all nonzero transitions of both atomic test currents.
period=2*np.pi/omega; periodic_res=[]; gap_res=[]; count=0
Ee=E_sites.sum(axis=1); elgap=np.repeat(np.repeat(Ee[:,None]-Ee[None,:],no,axis=0),no,axis=1)
for A in [JN,JQ0]:
    mask=np.abs(A)>1e-12
    k=np.rint((d0-elgap)/omega); gap_res.append(float(np.max(np.abs((d0-elgap-k*omega)[mask]))))
    count+=int(mask.sum())
    for eta in [.03,.12,.7,1.]:
        z=eta+1j*d0[mask]; ze=eta+1j*elgap[mask]
        # integrate over one period and sum all periods (finite spectral test)
        via=-np.expm1(-z*period)/z/(-np.expm1(-ze*period))
        periodic_res.append(float(np.max(np.abs(via-1/z))))
assert max(gap_res)<1e-12 and max(periodic_res)<1e-10
# Normalized centered Kubo inner product at each finite H_lambda.
def weights(e):
    p=np.exp(-beta*(e-e.min()));p/=p.sum();de=e[:,None]-e[None,:]
    w=np.divide(p[None,:]-p[:,None],beta*de,out=(p[:,None]+p[None,:])/2,where=np.abs(de)>1e-10)
    return p,w,de
residuals=[]; variational=[]; root_ratios=[]; static_rows=[]
for lam in [.09,.03,.01]:
    h=H0+lam*Hhop; e,z=eigh(h); p,w,de=weights(e)
    def em(A):return z.conj().T@A@z
    def inner(A,B):
        A=em(A);B=em(B)
        return (np.sum(w*A.conj()*B)-np.sum(p*A.diagonal()).conj()*np.sum(p*B.diagonal()))/L
    def norm(A):return math.sqrt(max(0.,inner(A,A).real))
    def R(A,eta):return z@(em(A)/(eta+1j*de))@z.conj().T
    for eta in [lam,.3*lam,math.sqrt(lam),.7]:
        for c in [(1,0),(0,1),(1/math.sqrt(2),1/math.sqrt(2))]:
            j=c[0]*JN+c[1]*JQ0; j1=c[1]*JQ1; jl=j+lam*j1
            u=j/(eta+1j*d0); B=j/(eta**2+d0**2)
            a=R(jl,eta); rhs=lam*R(j1-1j*comm(Hhop,u),eta)
            err=np.linalg.norm(a-u-rhs)/max(1.,np.linalg.norm(a),np.linalg.norm(u),np.linalg.norm(rhs));residuals.append(float(err))
            aa=eta*norm(a)**2
            b=eta*abs(inner(jl,B))**2/norm(eta*B-1j*comm(h,B))**2
            assert b<=aa+1e-10
            variational.append(float(b/aa))
            errnorm=math.sqrt(eta)*norm(a-u); upper=lam/math.sqrt(eta)*norm(j1-1j*comm(Hhop,u))
            assert errnorm<=upper+1e-10
            root_ratios.append(float(errnorm/upper))
            static_rows.append(float(aa))
assert max(residuals)<1e-9
# Gaussian folded resolvent denominator estimate. Uniform envelope for the
# shifted Gaussian times polynomial; the actual proof is analytic, not this grid.
W=.8; shift=U-2*g*g/omega; cell=omega/2
phi=lambda x:np.exp(-(x-shift)**2/(4*W*W))/(math.sqrt(4*np.pi)*W)*(1+(x-shift)**2)
def folded(x):return float(np.sum(phi(x+omega*np.arange(-40,41))))
# Uniform tail envelope for all cells, including shifts: use a compact upper bound
# for polynomial times Gaussian and a summable Gaussian at large integer shifts.
folded_max=max(folded(x) for x in np.linspace(-cell,cell,1001))
fold_rows=[]
for eta in [.3,.1,.03,.01,.003,.001]:
    scaled=quad(lambda t:folded(eta*math.tan(t)),-math.atan(cell/eta),math.atan(cell/eta),epsabs=1e-10)[0]
    assert scaled<=np.pi*folded_max+1e-9
    fold_rows.append({'eta':eta,'eta_times_folded_integral':scaled,'pi_f_at_zero':np.pi*folded(0.)})
# Quadratic Hilbert-Schmidt resolvent and Fermi thermal weight comparison.
rng=np.random.default_rng(1703); coords=np.array(list(np.ndindex((3,3,3)))); N=len(coords); X=np.diag(coords[:,0]); ts=[1.,.7,.4]; Bh=2*sum(ts)
K=np.zeros((N,N))
for i,x in enumerate(coords):
    for j,y in enumerate(coords):
        d=np.abs(x-y)
        if d.sum()==1:K[i,j]=-ts[np.argmax(d)]
j0=1j*comm(K,X); qerrs=[]; compare=[]; weights_err=[]
for _ in range(4):
    h0=np.diag(rng.normal(size=N)-mu)
    for lam in [.02,.08]:
        h=h0+lam*K; e,z=eigh(h); e0=np.diag(h0)
        for s in [0.,.3,.5,1.]:
            for c in [(1,0),(0,1)]:
                j=c[0]*j0+c[1]*(h0@j0+j0@h0)/2
                # same-vector relative resolvent comparison
                uu=np.exp(-np.logaddexp(beta*((1-s)*e0[:,None]+s*e0[None,:])/2,-beta*((1-s)*e0[:,None]+s*e0[None,:])/2))*j
                uz=z.T@uu@z
                for eta in [lam,.3*lam,math.sqrt(lam),.5]:
                    n0=np.linalg.norm(uu/(eta+1j*(e0[:,None]-e0[None,:])))
                    n1=np.linalg.norm(uz/(eta+1j*(e[:,None]-e[None,:])))
                    factor=1+2*Bh*lam/eta
                    assert n1<=factor*n0+1e-10 and n0<=factor*n1+1e-10
                    compare.append(max(n1/n0,n0/n1)/factor)
                # Lipschitz test on vector j (rather than a full N^2 by N^2 superoperator)
                jz=z.T@j@z
                rt=1/(2*np.cosh(beta*((1-s)*e[:,None]+s*e[None,:])/2))
                rhs=z@(rt*jz)@z.T
                ratio=np.linalg.norm(rhs-uu)/((2*beta/np.pi**2)*Bh*lam*np.linalg.norm(j))
                weights_err.append(float(ratio)); assert ratio<1+1e-10
out={'scope':'finite-dimensional displaced-oscillator and electronic consistency tests; folded Gaussian quadrature is floating point; no thermodynamic dc or independent proof audit',
 'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
 'period_nonzero_transition_count':count,'max_atomic_gap_integer_residual':max(gap_res),'max_period_resolvent_residual':max(periodic_res),
 'interacting_resolvent_checks':len(residuals),'max_relative_resolvent_identity_residual':max(residuals),
 'variational_checks':len(variational),'max_variational_lower_over_actual':max(variational),
 'max_resolvent_error_over_upper':max(root_ratios),'gaussian_folded_integral_checks':fold_rows,
 'quadratic_relative_resolvent_checks':len(compare),'max_ratio_to_relative_resolvent_bound':max(compare),
 'thermal_weight_vector_checks':len(weights_err),'max_ratio_to_thermal_weight_bound':max(weights_err)}
(root/'verified_v17_results.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
