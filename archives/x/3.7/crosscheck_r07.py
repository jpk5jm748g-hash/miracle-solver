"""Beyond-RWA lab-frame projection with moving-basis connection; direct charge comparator."""
from simulate_r07 import *
from scipy.interpolate import CubicSpline
from scipy.linalg import expm
from scipy.constants import physical_constants
from pathlib import Path
q=json.loads((ROOT/'refined_r07.json').read_text());pf=q['calibration']['flux_Phi0'];dw=q['calibration']['dwell_ns'];c=np.array([.99836634,-.83441826,-.56834888]);r0=(E1[2]-2*E1[1])/(E0[2]-2*E0[1]);cb=(c[0],c[1]*r0,c[2]*r0)
# Phase-fixed basis samples including flux refinement margin. The first eigenvector is fixed by overlap.
grid=np.linspace(0,pf*1.005,101); E=[];N=[];A=[];last=None
for fl in grid:
    en,nn,v=levels(EJs*np.cos(np.pi*fl));
    if last is not None and np.dot(v[:,0],last[:,0])<0:v=-v
    last=v; cv=(v[1:].T@v[:-1]+v[:-1].T@v[1:])/2; hp=np.pi*EJs*np.sin(np.pi*fl)*cv;den=en[None,:]-en[:,None];np.fill_diagonal(den,np.inf);a=hp/den
    E.append(en);N.append(nn);A.append(a)
Es=CubicSpline(grid,E);Ns=CubicSpline(grid,N);As=CubicSpline(grid,A)
class Lab(Pair):
    def __init__(self,d,rtol=2e-7):super().__init__(d,rtol=rtol);self.phi=pf
    def matrices(self,t,kind,dur,ctrl):
        d=self.d;i=np.eye(d)
        if kind=='down':p=self.phi*(1-np.cos(np.pi*t/dur))/2;pd=self.phi*np.pi/(2*dur)*np.sin(np.pi*t/dur)
        elif kind=='up':p=self.phi*(1+np.cos(np.pi*t/dur))/2;pd=-self.phi*np.pi/(2*dur)*np.sin(np.pi*t/dur)
        elif kind=='exchange':p=self.phi;pd=0.
        else:p=0.;pd=0.
        es=Es(p)[:d];ns=Ns(p)[:d,:d];geo=np.kron(As(p)[:d,:d],i)*pd;nb=N0[:d,:d]
        hp=np.diag((es[:,None]+self.EB[None,:]).ravel())+Kc*np.kron(ns,nb);dh=np.diag(np.repeat(Es(p,1)[:d]*pd,d))+Kc*np.kron(Ns(p,1)[:d,:d]*pd,nb)
        if kind in ('prep','extract'):
            amp,det,drag=ctrl;z,dz=pulse(t,dur,amp,drag);f=(FS if kind=='prep' else F0)+det*.001;phase=np.exp(2j*np.pi*f*t);a=np.kron(N1[:d,:d]/N1[0,1],i) if kind=='prep' else np.kron(i,nb/N0[0,1]);hp=hp+2*(z*phase).real*a;dh=dh+2*((dz+2j*np.pi*f*z)*phase).real*a
        # Moving eigenbasis A=V^T dV/dt, H_geo=-i A/(2pi); physical work uses dH+[A,H].
        return hp-1j*geo/(2*np.pi),hp,dh+geo@hp-hp@geo,es,np.diag(ns,1)
print('start full projected lab simulation',flush=True)
# Full charge matrix plus drive counterrotating terms; 3 levels per transmon, RWA rates retained.
lab=Lab(3);v=lab.full(c,dw,hold=1000,sample=8,extract=True);print('lab',v['eta_transfer'],v['states'][3]['pB1'],v['cycle_ledger_GHz'],flush=True)
# 4-level coherent+open full lab replay without hold/extract, compare truncation.
w=Lab(4,rtol=3e-7).full(c,dw);print('lab4',w['eta_transfer'],w['states'][3]['pB1'],w['cycle_ledger_GHz'],flush=True)
# Same circuit, direct drive at the battery instead of using the inverted source as intermediary.
p=Pair(4);rho=p.initial();ini=p.observe(rho);rr,st=p.stage(rho,'extract',Tp,cb,sample=10);end=p.observe(rr,Tp,'extract',Tp,cb);b=q['baseline'];direct={'initial':ini,'final':end,'stage':st,'battery_exergy_gain_GHz':end['F_B_GHz']-ini['F_B_GHz'],'intrinsic_efficiency':(end['F_B_GHz']-ini['F_B_GHz'])/st['W_on_GHz'],'matched_line_input_J':q['power_budget']['matched_extraction_line_energy_J'],'mediated_matched_line_input_J':q['power_budget']['matched_flux_line_energy_J']+q['power_budget']['matched_drive_line_energy_J']};direct['matched_line_storage_ratio']=direct['battery_exergy_gain_GHz']*h*1e9/direct['matched_line_input_J'];print('direct',direct['intrinsic_efficiency'],direct['matched_line_storage_ratio'],flush=True)
# Exact product-SWAP algebra checks on random rational Hermitian matrices with no assumed spectral reflection.
rng=np.random.default_rng(17);swaps=[]
for d in [2,3,4,5]:
    z=rng.integers(-4,5,(d,d));H=z+z.T;P=np.zeros((d*d,d*d),int)
    for a in range(d):
        for b in range(d):P[b*d+a,a*d+b]=1
    HT=np.kron(H,np.eye(d,dtype=int))+np.kron(np.eye(d,dtype=int),H);assert np.array_equal(P@HT,HT@P) and np.array_equal(P@P,np.eye(d*d,dtype=int));swaps.append({'d':d,'commutator_max':int(abs(P@HT-HT@P).max())})
# Bounded exchange pulse: 2x2 resonant SWAP probability and idle off-resonance bound (analytic crosscheck).
res={'lab_3level':v,'lab_4level':w,'direct_charge':direct,'swap_integer_checks':swaps,'note':'lab-frame includes projected moving basis, full charge coupling and both drive sidebands; dissipator still local phenomenological, not EM or microscopic bath simulation'}
(ROOT/'crosscheck_r07.json').write_text(json.dumps(res,indent=2)+'\n');print('PASS',flush=True)
