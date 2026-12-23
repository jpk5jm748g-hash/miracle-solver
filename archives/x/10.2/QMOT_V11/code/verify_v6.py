"""V6 independent numerical checks, public figure fit, and exact finite-pump determinants.
Run from any directory. Analytic proofs in manuscript. Local NumPy/SciPy only.
"""
import json, math, platform
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
from scipy.constants import h,k,c as speed_of_light
from fractions import Fraction
P=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261201)
# Verify the cut/noise inequality for smooth continuous-time systems
# by embedding in a finite-dimensional ODE with input pulse and quadrature.
from scipy.integrate import solve_ivp
worst=0.; ledger=0.; ratio_max=0.; speed=0.
for trial in range(40):
 im,io=rng.uniform(.08,.4,2); J=rng.uniform(.2,1.5); T=rng.uniform(.8,4.)
 # Each of two groups has two internal modes; two signal and four loss ports.
 A=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); A=(A+A.conj().T)/2
 B=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); B=(B+B.conj().T)/2
 K=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); K*=J/np.linalg.norm(K,2)
 phases=rng.uniform(-np.pi,np.pi,3); ext=rng.uniform(.3,2,2)
 def pars(t):
  # smooth, bounded time-dependent couplings; independent group-local ports
  Kt=K*np.exp(1j*phases[0]*np.sin(t))
  H=np.block([[A*np.cos(t),Kt],[Kt.conj().T,B*np.sin(t)]])
  L=np.zeros((4,6),complex); L[0,0]=ext[0]*(1+.3*np.sin(t+phases[1])); L[2,1]=ext[1]*(1+.3*np.cos(t+phases[2])); L[:,2:]=np.diag(np.sqrt(2*np.r_[im,im,io,io]))
  return H,L
 # Reverse optical pulse: g(t)=normalized constant over finite window. Then
 # target microwave mode f is normalized constant; get eta and total losses.
 def fun(t,z):
  H,L=pars(T-t); H=-H; L=-L
  x=z[:4]; b=np.zeros(6,complex); b[1]=1/math.sqrt(T)
  out=b-L.conj().T@x
  dx=-(L@L.conj().T/2+1j*H)@x+L@b
  return np.r_[dx,out[0]/math.sqrt(T),sum(abs(out[2:4])**2),sum(abs(out[4:])**2),sum(abs(out)**2),sum(abs(out[[0,2,3]])**2)]
 sol=solve_ivp(fun,(0,T),np.zeros(9,complex),rtol=2e-10,atol=2e-12)
 z=sol.y[:,-1]; eta=abs(z[4])**2; x,y=z[5:7].real; C=J*J/(im*io); s=math.sqrt(1+C); cap=(s-1)/(s+1)
 err=max(0.,(eta+x)**2-C*x*y,eta+x+y-1,eta-cap)
 worst=max(worst,err); ledger=max(ledger,abs(sum(abs(z[:4])**2)+z[7].real-1))
 ratio_max=max(ratio_max,eta/cap)
 speed=max(speed,max(0,eta-math.sin(min(J*T,math.pi/2))**2))
assert worst<1e-8 and ledger<2e-8 and speed<1e-8
# Log-reflection + noise ceiling, homogeneous independent baths.
def joint_bound(C,W,kappa,nm,no,nu):
    if nm==no==0: lo,hi=0.,float('inf')
    elif no==0:
        if nu<=0:return 0.,None
        lo,hi=0.,nu/nm
    else:
        A=nm+no/C; B=nu-2*no/C; D=B*B-4*A*no/C
        if B<=0 or D<0:return 0.,None
        hi=(B+math.sqrt(D))/(2*A);lo=(no/C)/(A*hi)
    r=min(hi,max(lo,1/math.sqrt(1+C)))
    f=1+r+(1+r)**2/(C*r)
    return -math.expm1(-math.pi*kappa/W)/f,r
C=40000.; W=5.; nm=1/math.expm1(h*5e9/(k*.1)); band=[]
for kap in (2.,10.,20.,40.):
 for nu in (.00005,.0001,.0004,.001):
  b,r=joint_bound(C,W,kap,nm,0.,nu);band.append(dict(kappa_external_MHz=kap,noise_budget=nu,upper=b,ratio=r))
# Stored mode loss/time theorem and saturation.
J_Hz=20e6; i_Hz=.1e6; J=2*math.pi*J_Hz; i=2*math.pi*i_Hz
T=math.atan(J/i)/J; stored=math.exp(-2*i*T)*math.sin(J*T)**2
assert abs(abs(expm(-T*(i*np.eye(2)+1j*np.array([[0,J],[J,0]])))[1,0])**2-stored)<1e-14
# Tridiagonal exact cutoff optimum and sine construction.
pump=[]; eigerr=0.; fidelityerr=0.
for M in (1,2,4,10,20,100,1000,10000):
 n=np.arange(M+1); theta=2*math.pi/(2*M+3)
 c=np.sin((n+.5)*theta);c/=np.linalg.norm(c)
 ac=-np.r_[c[0],np.zeros(M)]+np.r_[c[1:],0]+np.r_[0,c[:-1]]
 eigerr=max(eigerr,float(np.max(abs(ac-2*math.cos(theta)*c))))
 eta=1-c[0]**2; coh=np.dot(c[1:],c[:-1]); F=(1+eta+2*coh)/4
 F_opt=(1+math.cos(theta))/2
 fidelityerr=max(fidelityerr,abs(F-F_opt))
 d=np.sin(np.pi*np.arange(1,M+1)/(M+1)); d/=np.linalg.norm(d)
 F_exact_photon=(1+math.cos(math.pi/(M+1)))/2
 pump.append(dict(M=M,optimal_mean=float(np.dot(n,c*c)),max_F=F_opt,eta_at_max_F=float(eta),exact_photon_mean=(M+1)/2,exact_photon_F=F_exact_photon,exact_photon_error=math.sin(math.pi/(2*(M+1)))**2))
assert eigerr<1e-14 and fidelityerr<1e-14
# Vandermonde determinant: exact integer Gaussian elimination (powers n^k).
def det(a):
 a=[[Fraction(x) for x in row] for row in a]; d=Fraction(1)
 for i in range(len(a)):
  p=next(j for j in range(i,len(a)) if a[j][i]);
  if p!=i: a[i],a[p]=a[p],a[i];d=-d
  q=a[i][i];d*=q
  for j in range(i+1,len(a)):
   s=a[j][i]/q
   for k0 in range(i+1,len(a)):a[j][k0]-=s*a[i][k0]
   a[j][i]=0
 return d
for M in range(1,13):
 assert det([[n**k0 for k0 in range(M)] for n in range(1,M+1)])==math.prod(j-i for j in range(1,M+1) for i in range(1,j))
# Source data: weighted nonlinear fit of the seven published thermometry points.
# Published confint halfwidths are treated as 1.96 sigma ONLY for illustrative
# independent-Gaussian WLS, not a claim about original likelihood/covariance.
a=np.loadtxt(P/'data/zhao_fig3c_digitally_extracted_v6.csv',delimiter=',',skiprows=1);v,y,ci=a.T;sig=ci/1.96
model=lambda p: p[0]+p[1]/(1+p[2]*v*v)
fit=least_squares(lambda p:(model(p)-y)/sig,[.2,6.,.005],bounds=(0,np.inf),xtol=1e-14,ftol=1e-14,gtol=1e-12)
chi=float(np.sum(fit.fun**2)); dof=len(v)-3
cov=np.linalg.inv(fit.jac.T@fit.jac)*(chi/dof)
fitdata=dict(parameters=fit.x.tolist(),chi2=chi,dof=dof,reduced_chi2=chi/dof,rmse=float(np.sqrt(np.mean((model(fit.x)-y)**2))),model_predictions=model(fit.x).tolist(),residuals=(model(fit.x)-y).tolist(),scaled_local_standard_errors=np.sqrt(np.diag(cov)).tolist(),threshold_V=float(math.sqrt((fit.x[1]/(1-fit.x[0])-1)/fit.x[2])) if fit.x[0]<1 else None,weighting='95% halfwidth/1.96, independent Gaussian illustrative weights; no underlying raw shots or covariance')
# Exact solid-torus thermal slab benchmark, one fixed-temperature face,
# top insulated, radial sides insulated; nonlinear Fourier law k(T)=k0*T^p.
# Illustrative only, not extracted material property.
R=30e-6; wr=.5e-6; d=.6e-6; area=4*math.pi*R*wr; T0=.02; Pheat=100e-9
thermal=[]
Tcap=h*5e9/(k*math.log(11))
for k0 in (.01,.1,1.):
 p=3.; Tmax=(T0**(p+1)+(p+1)*Pheat*d/(2*k0*area))**(1/(p+1));thermal.append(dict(k0_W_per_m_K4=k0,Tmax_K=Tmax,n_m_at_5GHz=1/math.expm1(h*5e9/(k*Tmax)),heat_budget_at_occupancy_point1_W=2*area/d*k0*(Tcap**4-T0**4)/4))
res=dict(version='V6',scope='analytic model proofs and local floating checks; no fabricated device',temporal=dict(trials=40,max_cut_violation=worst,max_energy_ledger_residual=ledger,max_eta_over_cap=ratio_max,max_speed_violation=speed),band_joint=band,stored_swap=dict(T_s=T,eta=stored),pump=pump,pump_eigenvector_residual=eigerr,pump_fidelity_residual=fidelityerr,exact_vandermonde_cases=12,public_fit=fitdata,thermal_slab=thermal,temperature_cap_K=Tcap,PEC_axial_family_frequency_lower_Hz=speed_of_light/(2*math.sqrt(28)*wr)*math.sqrt((R-wr/2)/(R+wr/2)),environment=dict(python=platform.python_version(),numpy=np.__version__,platform=platform.platform()))
(P/'data/results_v6.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
