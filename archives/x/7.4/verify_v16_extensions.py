"""Finite-volume V16 algebraic regressions; no numerical thermodynamic dc claim."""
from pathlib import Path
import math, json, platform
import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.special import expit
root=Path(__file__).resolve().parent
# 3-site open Hubbard--Holstein chain, canonical two-electron sector, 2 phonon levels/site.
# Open bipartite boundary and finite oscillator cutoff are used for this regression only.
L=3; states=[i for i in range(1<<(2*L)) if i.bit_count()==2]; idx={i:j for j,i in enumerate(states)}
ne=len(states); no=2**L; dim=ne*no
id_e=np.eye(ne); id_o=np.eye(no)
occ=np.array([[(i>>j)&1 for j in range(2*L)] for i in states]); nn=occ[:,::2]+occ[:,1::2]
v=np.array([.35,-.71,.22]); U=1.9; g=.6; om=1.2; mu=.17; beta=.83
N=[np.diag(nn[:,x]) for x in range(L)]
b=np.array([[0.,1.],[0.,0.]])
def local_op(a,x):
    r=np.ones((1,1))
    for y in range(L):r=np.kron(r,a if y==x else np.eye(2))
    return r
onsite=[]
for x in range(L):
    ex=np.diag(U*occ[:,2*x]*occ[:,2*x+1]+(v[x]-mu)*nn[:,x]); bx=local_op(b,x)
    onsite.append(np.kron(ex,id_o)+om*np.kron(id_e,bx.T@bx)+g*np.kron(N[x],bx+bx.T))
H0=sum(onsite); P0=sum(x*a for x,a in enumerate(onsite)); PN=np.kron(sum(x*N[x] for x in range(L)),id_o)
Hhop=np.zeros((dim,dim)); Phop=np.zeros_like(Hhop)
for x in range(L-1):
    h=np.zeros((ne,ne))
    for i,st in enumerate(states):
        for spin in [0,1]:
            for a,d in [(2*x+spin,2*(x+1)+spin),(2*(x+1)+spin,2*x+spin)]:
                if (st>>a)&1 and not (st>>d)&1:
                    st1=st^(1<<a); st2=st1|(1<<d)
                    parity=(st&((1<<a)-1)).bit_count()+(st1&((1<<d)-1)).bit_count()
                    h[idx[st2],i]=-(-1)**parity
    h=np.kron(h,id_o); Hhop+=h; Phop+=(x+.5)*h
comm=lambda a,b:a@b-b@a
J=1j*comm(Hhop,PN); Q1=1j*(comm(H0,Phop)+comm(Hhop,P0)); Q2=1j*comm(Hhop,Phop)
sign=np.repeat((-1.)**(nn@np.arange(L)),no); S=sign[:,None]*sign[None,:]
parity_err=[np.max(np.abs(S*H0-H0)),np.max(np.abs(S*Hhop+Hhop)),np.max(np.abs(S*J+J)),np.max(np.abs(S*Q1+Q1)),np.max(np.abs(S*Q2-Q2))]
assert max(parity_err)<1e-13

def matrix(lam,eta):
    H=H0+lam*Hhop; e,z=eigh(H)
    p=np.exp(-beta*(e-e.min())); p/=p.sum(); de=e[None,:]-e[:,None]; dp=p[:,None]-p[None,:]
    weight=np.divide(dp,beta*de,out=(p[:,None]+p[None,:])/2,where=np.abs(de)>1e-9)
    mats=[z.conj().T@A@z for A in (J,Q1+lam*Q2)]
    ker=eta/(eta*eta+de*de)
    return np.array([[np.sum(weight*ker*(A.conj()*B).real)/L for B in mats] for A in mats])
eta=.9; M0=matrix(0,eta); parity_matrix=[]; quadratic_rows=[]
for lam in [.08,.04,.02,.01,.005]:
    M=matrix(lam,eta); neg=matrix(-lam,eta)
    parity_matrix.append(float(np.max(np.abs(M-neg))))
    diff=float(np.linalg.norm(M-M0,2)); quadratic_rows.append({'lambda':lam,'matrix_error':diff,'error_over_lambda_squared':diff/lam**2})
    assert np.min(np.linalg.eigvalsh(M))>=-1e-12
assert max(parity_matrix)<1e-10
assert quadratic_rows[-1]['matrix_error']<quadratic_rows[0]['matrix_error']
# Open 3D Anderson cubes. Test spectral variance identities and uniform-time inequalities
# samplewise, not the disorder-averaged fractional-moment upper bound itself.
rng=np.random.default_rng(1603); coords=np.array(list(np.ndindex((4,4,4)))); V=len(coords); X=coords[:,0].astype(float)
Hhop1=np.zeros((V,V)); t=[1.,.7,.4]
for i,x in enumerate(coords):
    for j,y in enumerate(coords):
        diff=np.abs(x-y)
        if diff.sum()==1:Hhop1[i,j]=-t[np.argmax(diff)]
var_err=[]; heat_err=[]; frozen_ratios=[]; moment_ratios=[]
for lam in [.03,.1,.3]:
    for sample in range(4):
        h=np.diag(rng.normal(size=V)-.2)+lam*Hhop1; e,z=eigh(h)
        Xb=z.T@(X[:,None]*z); dE=e[None,:]-e[:,None]; off=~np.eye(V,dtype=bool)
        vars1=np.sum((Xb**2)*off,axis=1); px=z*z
        vars2=(X**2)@px-(X@px)**2
        var_err.append(float(np.max(np.abs(vars1-vars2))))
        f=expit(-beta*e); w=np.divide(f[:,None]-f[None,:],beta*dE,out=(f[:,None]*(1-f[:,None])+f[None,:]*(1-f[None,:]))/2,where=np.abs(dE)>1e-11)
        Es=(e[:,None]+e[None,:])/2
        J1=1j*comm(h,np.diag(X)); Qh=(h@J1+J1@h)/2
        heat_err.append(float(np.max(np.abs(z.T@Qh@z-Es*(z.T@J1@z)))))
        IN=2/V*np.sum(w*Xb**2*off); IQ=2/V*np.sum(w*Es**2*Xb**2*off)
        bN=.5/V*np.sum(vars1); bQ=.5/V*np.sum(e**2*vars1)
        moment_ratios.append([float(IN/bN),float(IQ/bQ)]); assert IN<=bN+1e-12 and IQ<=bQ+1e-12
        Xstatic=2/V*np.array([[np.sum(f*(1-f)),np.sum(f*(1-f)*e)],[np.sum(f*(1-f)*e),np.sum(f*(1-f)*e**2)]])
        for q in [.012,.1,.4]:
            O=z.T@(np.exp(1j*q*X)[:,None]*z); absO=np.abs(O)**2
            bd=q*q/V*np.sum((1+e**2)*vars1)
            for time in [0.,1.,10.,100.,10000.]:
                m=2/V*w*absO*np.cos(dE*time)
                Sm=np.array([[np.sum(m),np.sum(m*Es)],[np.sum(m*Es),np.sum(m*Es**2)]])
                err=float(np.linalg.norm(Sm-Xstatic,2)); assert err<=bd+1e-11
                frozen_ratios.append(err/bd)
assert max(var_err)<1e-10 and max(heat_err)<1e-10
# Check the explicit optimized localization parameter at small dimensionless hopping.
qrows=[]
for lam in [1e-3,1e-4,1e-6,1e-8]:
    s=1-1/abs(math.log(lam)); cs=1+2/(math.sqrt(2*math.pi)*(1-s)); qs=2*cs*lam**s*sum(abs(x)**s for x in t)
    qrows.append({'lambda':lam,'s':s,'q_s':qs,'q_over_lambda_log':qs/(lam*(1+abs(math.log(lam))))})
    assert qs<.5
out={'scope':'finite-volume floating-point consistency checks, not a thermodynamic dc proof; phonons truncated only here',
'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
'parity_operator_checks':len(parity_err),'max_parity_operator_residual':float(max(parity_err)),
'parity_matrix_checks':len(parity_matrix),'max_parity_matrix_residual':max(parity_matrix),
'quadratic_scaling':quadratic_rows,'localized_sample_count':len(var_err),'max_position_variance_residual':max(var_err),
'max_heat_current_residual':max(heat_err),'max_charge_inverse_bound_ratio':max(x[0] for x in moment_ratios),'max_heat_inverse_bound_ratio':max(x[1] for x in moment_ratios),
'frozen_density_checks':len(frozen_ratios),'max_frozen_density_bound_ratio':max(frozen_ratios),'optimized_q_s':qrows}
(root/'verified_v16_results.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
