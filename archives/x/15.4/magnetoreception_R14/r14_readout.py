"""ABBA drift cancellation, factorial identification and independent public SPICE comparison."""
import json, math, hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.linalg import expm, eig
p=Path('r14_ngspice_original');t=np.loadtxt(p/'transient.txt',skiprows=1);R=np.array([10.,12.,14.]);L0=np.array([.010,.015,.020]);C=np.array([[1,.3,-.2],[.3,1,.1],[-.2,.1,1]]);L=np.sqrt(L0[:,None]*L0[None,:])*C;Li=np.linalg.inv(L);I=np.eye(3);Z=np.zeros((3,3));ta=10e-6;ts=20e-6;kp=2.;ki=500.
A=np.block([[-Li@np.diag(R),Z,Li,Z],[Z,Z,Z,-ki*I],[Z,I/ta,-I/ta,-kp*I/ta],[I/ts,Z,Z,-I/ts]]);b=np.r_[np.zeros(3),np.full(3,ki),np.full(3,kp/ta),np.zeros(3)];assert max(np.linalg.eigvals(A).real)<0
v0=-np.linalg.solve(A,b);w=-np.linalg.solve(A,np.linalg.solve(A,b))*100
# linear ramp 0..0.1 A over 1 ms, then constant; 0.001 <= t <= 0.002
xend=v0*.1+w+expm(A*.001)@(-w);xs=v0*.1
vals,V=eig(A);Vi=np.linalg.inv(V)
def propagated(d,x):return (V@(np.exp(vals*d)* (Vi@x))).real
def ref(s):
 if s<=.001:return np.zeros(12)
 if s<.002:return v0*(100*(s-.001))+w+propagated(s-.001,-w)
 return xs+propagated(s-.002,xend-xs)
refi=np.array([ref(s)[:3] for s in t[:,0]]);err=float(np.max(abs(refi-t[:,1:])));cross=max(float(np.max(abs(propagated(s,xend-xs)-expm(A*s)@(xend-xs)))) for s in np.linspace(0,.498,11))
assert cross<1e-7
# Factorial contrast matrix in signed intervention basis.
H=np.array([[1,r,m,r*m] for r,m in [(-1,-1),(-1,1),(1,-1),(1,1)]],int);assert np.array_equal(H.T@H,4*np.eye(4,dtype=int))
# Numerical check of exact deterministic robustness bound for arbitrary perturbation norm <= .2.
rng=np.random.default_rng(20261214);mins=[];errors=[];bounds=[]
for _ in range(1000):
 E=rng.normal(size=(4,4));E*=.2/np.linalg.norm(E,2);B=H+E;theta=rng.normal(size=4);e=rng.normal(size=4);e*=.01/np.linalg.norm(e);truth=B@theta;est=np.linalg.solve(B,truth+e);mins.append(float(np.linalg.svd(B,compute_uv=False)[-1]));errors.append(float(np.linalg.norm(est-theta)));bounds.append(.01/1.8)
assert min(mins)>=1.8-1e-12 and max(errors)<=.01/1.8+1e-12
h=json.load(open('r13_hardware.json'));delta=F('0.0005430369');bud=[]
# ABBA per-observation bounded [0,1], common drift curvature bias <= d/4;
# Hoeffding exp(-N(d-b)^2/2). Equal priors sign error <= .05 under either hypothesis.
for eta in [F(1),F(1,10),F(1,100)]:
 d=eta*delta;eff=d*F(3,4);N=4*math.ceil(F(6,4)/eff**2);bud.append(dict(gain=float(eta),observed_contrast_lower=float(d),drift_bias_budget=float(d/4),observations_multiple_of_4=N,one_sided_error_bound=math.exp(-N*float(eff)**2/2)))
out=dict(github_commit=(p/'commit.txt').read_text().strip(),run_id=int((p/'run-id.txt').read_text()),artifact_id=16710478944,artifact_sha256='65fd05ad540ff341c1f3d0f0c11be70763432693e1965d88d8b98979596d9125',retention_days=90,expires_at='2027-03-14T02:18:08Z',ngspice_version='45.2',spice_report=json.load(open(p/'result.json')),raw_time_rows=len(t),generic_model_max_abs_current_difference_A=err,independent_expm_check_max_error=cross,factorial_cases=1000,min_sampled_singular_value=min(mins),theoretical_min_singular_value=1.8,max_sampled_reconstruction_error=max(errors),theoretical_error_bound=.01/1.8,abba_budgets=bud,status='generic public benchmark only; ABBA independent bounded observations and calibrated gain; intervention model design not biological data')
Path('r14_readout.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
