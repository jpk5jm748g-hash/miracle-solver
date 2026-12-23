#!/usr/bin/env python3
"""V8 regression: finite-q continuity, spectral spreading kernels,
fixed filling, moving-resolution onsite Gaussian comparison, and matrix ports.
These tests do not simulate the interacting thermodynamic dc limit.
"""
from pathlib import Path
import contextlib, io, runpy, json
import numpy as np
from scipy.integrate import quad
from scipy.special import erfcx
from scipy.linalg import eigh
root=Path(__file__).resolve().parent
with contextlib.redirect_stdout(io.StringIO()):
    b=runpy.run_path(str(root/'verify_transport.py'))
h, en, vec, weights=b['h'],b['en'],b['vec'],b['weights']
V, dim, delta = b['N_SITE'], b['DIM'], b['Delta']
q=2*np.pi/V
nq=np.diag([sum(np.exp(-1j*q*x)*sum((k>>(2*x+s))&1 for s in (0,1)) for x in range(V)) for k in range(dim)])
jq=np.zeros_like(h)
for k in range(dim):
    for x in range(V):
        y=(x+1)%V
        for s in (0,1):
            res=b['fermi_hop'](k,2*x+s,2*y+(1-s if x==V-1 else s))
            if res:
                a,sg=res
                jx=1j*b['T_HOP']*sg*np.exp(-1j*q*x)
                jq[a,k]+=jx; jq[k,a]-=jx
res_cont=float(np.max(np.abs(1j*(h@nq-nq@h)-(np.exp(-1j*q)-1)*jq)))
assert res_cont<1e-12
ne=vec.conj().T@nq@vec; je=vec.conj().T@jq@vec
wn=weights*np.abs(ne)**2/V; wj=weights*np.abs(je)**2/V
res_q=float(np.max(np.abs(wn*delta**2-4*np.sin(q/2)**2*wj)))
assert res_q<1e-12
rows=[]
for t in (.2,1.,4.):
    kernel=.5*t*t*np.sinc(delta*t/(2*np.pi))**2
    lhs=float(np.sum(wn*(1-np.cos(delta*t))))
    rhs=float(4*np.sin(q/2)**2*np.sum(wj*kernel))
    assert abs(lhs-rhs)<1e-11
    rows.append({'time':t,'density_current_ward_residual':abs(lhs-rhs)})
# Exact spectral spreading and Abel relation for the finite tracial measure.
w=b['wJ']; mass=float(w.sum()); eta=.8
A=float(np.sum(w*eta/(eta*eta+delta*delta)))
def M(t): return float(t*t*np.sum(w*np.sinc(delta*t/(2*np.pi))**2))
Mlap=quad(lambda t:np.exp(-eta*t)*M(t),0,np.inf,epsabs=1e-10)[0]*eta**2/2
assert abs(A-Mlap)<1e-8
# Explicit continuous and locally atomic measures with the same integrated slope.
d=.37
# uniform density d on [-1,1]; spreading growth approaches pi*d.
Tlist=[10,100,1000]
sp=[]
for t in Tlist:
    val=2*d*quad(lambda x:.5*np.sinc(x/(2*np.pi))**2,0,t,epsabs=1e-9,limit=500)[0]
    assert abs(val-np.pi*d)<=4*d/t+1e-8
    sp.append({'time':t,'spreading_over_2t':val,'limit':np.pi*d})
# Finite resolution adjacent squeeze on actual finite measure.
eta1=.31; eta2=.33
f=lambda eta:float(np.sum(w*eta/(eta*eta+delta*delta)))
assert eta1/eta2*f(eta1)<=f(eta2)<=eta2/eta1*f(eta1)
# Fixed filling exact biased trace, independent of hopping or disorder.
N=np.array([k.bit_count() for k in range(dim)])
j=b['j']; j2=np.diag(j@j).real
fill=[]
for n in (.25,.7,1.,1.6,1.9):
    p=n/2; pr=p**N*(1-p)**(2*V-N)
    mm=float(np.dot(pr,j2)/V); xx=float((np.dot(pr,N*N)-np.dot(pr,N)**2)/V)
    assert abs(mm-b['T_HOP']**2*n*(2-n))<1e-12
    assert abs(xx-n*(2-n)/2)<1e-12
    fill.append({'density':n,'mass':mm,'number_covariance':xx})
# Exact onsite Weyl factor with zero electronic phase; compare its Laplace
# integral in scaled time at c=beta^1/4, a legitimate narrower optical window.
# This is NOT a many-body simulation and does not use fitted relaxation.
g=.7; om=1.3; sg=2*g/np.sqrt(om); lam=g/om; I0=np.sqrt(np.pi/2)/sg
opt=[]
for beta in (1e-3,1e-4,1e-5,1e-6):
    c=beta**.25
    def osc(u):
        t=np.sqrt(beta)*u
        return np.exp(-4*lam*lam*np.sin(om*t/2)**2/np.tanh(beta*om/2))*np.cos(2*lam*lam*np.sin(om*t))
    cutoff=35/c
    exact=quad(lambda u:np.exp(-c*u)*osc(u),0,cutoff,epsabs=1e-10,limit=800)[0]
    I=I0*erfcx(c/(np.sqrt(2)*sg))
    err=abs(exact-I); assert err<.005
    opt.append({'beta':beta,'c':c,'onsite_integral':exact,'Gaussian_integral':I,'absolute_error':err,'tail_bound':np.exp(-35)/c})
# Matrix port test: piecewise radial constitutive law, exact inverse integral.
L0=np.array([[2.,.45],[.45,1.5]])
eps=.12
# L_i constructed in L0 metric so Loewner bound holds.
eig,U=eigh(L0); root0=(U*np.sqrt(eig))@U.T
L1=root0@np.array([[1.08,.025],[.025,.96]])@root0
L2=root0@np.array([[.94,-.02],[-.02,1.08]])@root0
for Li in (L1,L2):
    assert min(eigh(Li-(1-eps)*L0,eigvals_only=True))>0
    assert min(eigh((1+eps)*L0-Li,eigvals_only=True))>0
r1,rm,r2,dth=1.,1.7,3.,.4
geo=2*np.pi*dth/np.log(r2/r1)
R=(np.log(rm/r1)*np.linalg.inv(L1)+np.log(r2/rm)*np.linalg.inv(L2))/(2*np.pi*dth)
G=np.linalg.inv(R)
assert min(eigh(G-(1-eps)*geo*L0,eigvals_only=True))>0
assert min(eigh((1+eps)*geo*L0-G,eigvals_only=True))>0
sc=lambda M: M[0,0]-M[0,1]**2/M[1,1]
assert (1-eps)*geo*sc(L0)<=sc(G)<=(1+eps)*geo*sc(L0)
Rc=np.array([[.1,.02],[.02,.2]])
b1,b2=1.2,2.6
est=((Rc+np.linalg.inv(L0)/b1)-(Rc+np.linalg.inv(L0)/b2))/(1/b1-1/b2)
res_contact=float(np.max(np.abs(est-np.linalg.inv(L0))))
assert res_contact<1e-12
out={'scope':'Finite-ring algebra and analytic/kernel/continuum-port regressions only; no thermodynamic dc convergence claimed.', 'continuity_operator_residual':res_cont,'spectral_q_ward_residual':res_q,'density_time_rows':rows,'Abel_spreading_residual':abs(A-Mlap),'continuous_measure_spreading':sp,'biased_trace':fill,'onsite_moving_resolution':opt,'matrix_geometry_factor':geo,'matrix_contact_residual':res_contact,'verified':'PASS'}
(root/'verified_v8_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
