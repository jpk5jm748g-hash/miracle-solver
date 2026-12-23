"""V18 finite tests and illustrative fixture sizing; no thermodynamic dc simulation."""
import json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad_vec
from scipy.special import expit, roots_hermitenorm
from scipy.linalg import expm
from scipy.stats import qmc, norm

W, beta, mu, t = .8, 1.3, .35, 1.
# independent Gaussian center and difference: center variance W^2/2, difference variance 2W^2
z, w = roots_hermitenorm(48)
mid = W*z/np.sqrt(2)-mu
w = w/np.sqrt(2*np.pi)
outer = np.stack([np.ones_like(mid),mid,mid**2],axis=-1)
def weight(a,b):
    d = b-a
    # derivative at nearly equal energies; stable in our test range
    f = expit(-beta*a); g=expit(-beta*b)
    return np.divide(f-g,beta*d,out=f*(1-f),where=np.abs(d)>1e-8)
f = expit(-beta*mid)
F = 4*t*t/(2*np.sqrt(np.pi)*W)*np.sum((w*f*(1-f))[:,None]*outer,axis=0)
rows=[]
for c in [.5,1.,2.,5.]:
    target=np.pi*c/np.sqrt(c*c+4*t*t)*F
    for lam in [.2,.05,.01,.002]:
        def fun(u):
            gap=lam*np.sqrt(u*u+4*t*t)
            ww=weight(mid-gap/2,mid+gap/2)
            return 4*t*t*c/(u*u+c*c+4*t*t)*np.exp(-(lam*u)**2/(4*W*W))/(2*np.sqrt(np.pi)*W)*np.sum((w*ww)[:,None]*outer,axis=0)
        val,err=quad_vec(fun,-np.inf,np.inf,epsabs=1e-10,epsrel=1e-10)
        rel=float(np.linalg.norm(val-target)/np.linalg.norm(target))
        rows.append(dict(c=c,lam=lam,integral=val.tolist(),target=target.tolist(),relative_error=rel,quad_error=float(err)))
assert max(r['relative_error'] for r in rows if r['lam']==.002)<.015
# one-particle open 2x2x2 cube, finite-volume Sobol ensemble; normalized per direction-one bond
xyz=np.array([(x,y,z) for x in range(2) for y in range(2) for z in range(2)])
K=np.zeros((8,8))
for i in range(8):
    for j in range(i):
        d=np.abs(xyz[i]-xyz[j]);
        if d.sum()==1: K[i,j]=K[j,i]=-[1.,.7,.4][int(np.argmax(d))]
j=1j*K*(xyz[None,:,0]-xyz[:,None,0]); nb=4
N=2**15
v=norm.ppf(qmc.Sobol(8,scramble=True,seed=1801).random_base2(15))*W
sample=[]
for lam in [.1,.04,.02,.01]:
    eta=lam
    sums=np.zeros(3)
    for start in range(0,N,1024):
        vv=v[start:start+1024]; h=lam*K+np.eye(8)[None,:,:]*(vv-mu)[:,:,None]
        E,O=np.linalg.eigh(h); jj=O.transpose(0,2,1)@j@O
        a=E[:,:,None]; b=E[:,None,:]; d=b-a; M=(a+b)/2
        # equal-energy entries have zero current (roundoff only)
        wa=weight(np.broadcast_to(a,d.shape).copy(),np.broadcast_to(b,d.shape).copy())
        y=(2/nb)*np.abs(jj)**2*wa*eta/(eta*eta+d*d)
        sums+=np.array([y.sum(),(y*M).sum(),(y*M*M).sum()])
    val=sums/N; target=np.pi/np.sqrt(5)*F
    sample.append(dict(lam=lam,samples=N,normalized_per_bond=val.tolist(),target=target.tolist(),relative_error=float(np.linalg.norm(val-target)/np.linalg.norm(target))))
# Direct finite normal-form identities; independent check of sign and remainder scaling.
rng=np.random.default_rng(1802); max_unit=0.; max_ratio=0.
for lam in [.1,.03,.01,.003]:
    delta=lam**.75
    for k in range(64):
        vv=rng.normal(0,W,8); gap=vv[:,None]-vv[None,:]; nr=np.abs(gap)>delta
        Kn=K*nr; Kr=K-Kn; S=np.divide(lam*Kn,gap,out=np.zeros_like(K),where=nr)
        U=expm(S); h0=np.diag(vv-mu); hp=U@(h0+lam*K)@U.T
        max_unit=max(max_unit,float(np.linalg.norm(U@U.T-np.eye(8),2)))
        ratio=np.linalg.norm(hp-h0-lam*Kr,2)/(lam**2/delta); max_ratio=max(max_ratio,float(ratio))
        assert np.allclose(S@h0-h0@S,-lam*Kn,atol=1e-12)
assert max_unit<1e-12
# Dimensional fixture calculations, using explicitly illustrative material properties.
d=100e-9; ri,ra,rb,ro=np.array([50,100,200,400])*1e-6; rho=1e-6; I=10e-6; kap=1.; T=20.; kB=1.380649e-23
ell=np.log(ro/ri); Rab=rho*np.log(rb/ra)/(2*np.pi*d); Rio=rho*ell/(2*np.pi*d)
V=I*Rab; P=I*I*Rio; DT=rho*I*I*ell*ell/(8*kap*(2*np.pi*d)**2)
load=Rio*abs(1e-9+1j*2*np.pi*17*100e-12)
fixture=dict(d_m=d,radii_m=[ri,ra,rb,ro],reference_rho_ohm_m=rho,reference_T_K=T,reference_kappa_W_mK=kap,current_rms_A=I,reference_R_ohm=10000,Rab_ohm=Rab,Rio_ohm=Rio,Vab_V=V,P_W=P,max_current_density_A_m2=I/(2*np.pi*ri*d),steady_mean_heating_K=DT,DC_peak_heating_K=2*DT,thermal_conductance_W_K=2*np.pi*d*kap/ell,loading_bound=load/(1-load),noise_relative=5e-9/V,johnson_V_rms=np.sqrt(4*kB*T*Rab))
# Heat solution finite differences in log-radius and sheet inversion algebra.
x=np.linspace(0,ell,101); dx=x[1]-x[0]; profile=rho*I**2/(2*kap*(2*np.pi*d)**2)*x*(ell-x)
res=np.max(np.abs(-kap*np.diff(profile,2)/dx**2-rho*I**2/(2*np.pi*d)**2))
assert res<1e-12
Z0=376.730313668; ns=3.4; G=.001+.002j; tr=(1+ns)/(1+ns+Z0*G); inv=(1+ns)/Z0*(1/tr-1)
assert abs(inv-G)<1e-15
out=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,scope='finite pair quadrature, finite open-cube Sobol estimates, finite unitary identity tests and ideal reference fixture; not dc or external solver',atomic_matrix_entries=F.tolist(),pair_quadrature=rows,finite_cube=sample,normal_form_tests=256,max_unitarity_residual=max_unit,max_sample_remainder_ratio=max_ratio,fixture=fixture,heat_equation_fd_residual=float(res),optical_inversion_residual=float(abs(inv-G)))
Path('verified_v18_results.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps({k:out[k] for k in ['max_unitarity_residual','max_sample_remainder_ratio','fixture','heat_equation_fd_residual','optical_inversion_residual']},indent=2)); print('pair max final error',max(r['relative_error'] for r in rows if r['lam']==.002)); print('finite cube',sample)
