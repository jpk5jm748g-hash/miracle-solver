"""R23 local numerical checks. Charge-basis spectra, endpoint circuit, and uniform truncation residual.
No hardware or interval-arithmetic certification. Time unit us, angular frequency rad/us.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
from pathlib import Path
import numpy as np, scipy, scipy.linalg as la, scipy.optimize as opt, scipy.constants as const
import json, math, time, sys, csv
import verify_r22_device as old
ROOT=Path(__file__).resolve().parents[1]
J,g,h,N,T=old.J,old.g,old.h,old.N,old.T
OUT=ROOT/'results/r23_device.json'

def charge(EC,EJ,cut=24,ng=0,lev=8):
    q=np.arange(-cut,cut+1,dtype=float)
    E,V=la.eigh_tridiagonal(4*EC*(q-ng)**2,np.full(2*cut,-EJ/2),select='i',select_range=(0,lev-1))
    mat=V.T@(q[:,None]*V)
    return E,V,mat

def calib():
    # MHz, no quartic expansion. EC fixes overall scale; solve two transition targets.
    def f(x):
        E,_,_=charge(*x);return [E[1]-E[0]-5000,E[2]-2*E[1]+E[0]+250]
    sol=opt.root(f,[250,13781.25],tol=1e-11);assert np.linalg.norm(f(sol.x))<1e-7
    EC,EJ=sol.x;E,V,Q=charge(EC,EJ,32);F=E-E[0];r=np.abs(np.diag(Q,1)/Q[0,1]);m=10;alpha=2*np.pi*(F[2]-2*F[1]);s=np.sqrt(m*m-r[1]**2/2)
    tau=np.pi*(1-m-s)/alpha;e=np.pi/(2*tau);chi=np.pi*(1-m+s)/tau
    raw=[]
    for cut in [12,16,20,24,32,40]:
        E1,V1,Q1=charge(EC,EJ,cut);f1=E1-E1[0];raw.append({'cut':cut,'max_8level_frequency_diff_MHz':float(np.max(abs(f1-F))),'r12':float(abs(Q1[1,2]/Q1[0,1])),'boundary_residual_MHz':float(EJ/2*np.max(np.sqrt(abs(V1[0,:])**2+abs(V1[-1,:])**2)))})
    base=charge(250,13781.25,32)[0]
    d={'EC_MHz':float(EC),'EJ_MHz':float(EJ),'Csum_fF':float(const.e**2/(2*const.h*EC*1e6)*1e15),'Ic_nA':float(2*const.e*2*np.pi*EJ*1e6*1e9),'f01_MHz':float(F[1]),'alpha_MHz':float(alpha/(2*np.pi)),'level_frequencies_MHz':F.tolist(),'adjacent_charge_ratios':r.tolist(),'baseline_f01_MHz':float(base[1]-base[0]),'baseline_alpha_MHz':float(base[2]-2*base[1]+base[0]),'cutoff_check':raw,'m':m,'swap_width_us':float(tau),'exchange_MHz':float(e/(2*np.pi)),'chi_MHz':float(chi/(2*np.pi)),'Q01':float(abs(Q[0,1]))}
    return d

def fusion(periods,delta,defer):
    # A diagonal half-block is represented by the three commuting gate families.
    E=tuple((i,(i+1)%N) for i in range(0,N,2));O=tuple((i,(i+1)%N) for i in range(1,N,2));S=tuple((i,) for i in range(N));seq=[]
    def half(n):return [('Z',S,-n*h*delta),('ZZ',E,-n*J*delta),('ZZ',O,-n*J*delta)]
    def steps(n):
        a=half(1)
        for i in range(n):a += [('X',S,-2*g*delta)]+half(2 if i<n-1 else 1)
        return a
    swaps=[('SWAP',e,np.pi/2) for e in (E,O,E)]
    r=round(T/delta);assert abs(r*delta-T)<1e-10
    if defer:return steps(periods*r)+(swaps if periods%2 else [])
    return (steps(r)+swaps)*periods

def exact_fusion_check(delta,periods):
    # Whole ideal qubit propagators; no state-specific equality.
    def unitary(seq):
        U=np.eye(2**N,dtype=complex)
        for gate,ss,phi in seq:
            for s in ss:
                H=old.local_h(2,gate,phi,old.D['durations_us'][gate]);u=la.expm(-1j*old.D['durations_us'][gate]*H)
                p=list(s)+[i for i in range(N) if i not in s]; inv=np.argsort(p);U=(u@U.reshape([2]*N+[2**N]).transpose(p+[N]).reshape(2**len(s),-1)).reshape([2]*N+[2**N]).transpose(list(inv)+[N]).reshape(2**N,2**N)
        return U
    a=unitary(old.layers(N,delta)*periods);b=unitary(fusion(periods,delta,True));c=unitary(fusion(periods,delta,False));
    # Original ideal Z/ZZ have constant phases; fusion preserves angle sums.
    er=max(la.norm(a-b,2),la.norm(a-c,2));assert er<1e-10;return float(er)

from functools import lru_cache
CAL=calib();dur=dict(old.D['durations_us']);dur['SWAP']=CAL['swap_width_us']

def model(d,gate,phi,tau,case,ss,kind):
    n=np.diag(np.arange(d));I=np.eye(d)
    if kind=='charge':
        a=np.diag(np.array(CAL['adjacent_charge_ratios'][:d-1]),1)
        K=np.diag(2*np.pi*(np.array(CAL['level_frequencies_MHz'][:d])-CAL['f01_MHz']*np.arange(d)))
    else:a=np.diag(np.sqrt(np.arange(1,d)),1);K=2*np.pi*old.D['anharmonicity_MHz']*n@(n-I)/2
    er=.01 if case=='stress' and gate in ('X','ZZ','SWAP') else 0.
    det=[2*np.pi*.02*(-1)**i if case=='stress' else 0. for i in ss]
    if len(ss)==1:
        H=K+det[0]*n+(-phi*n/tau if gate=='Z' else (1+er)*phi*(a+a.T)/(2*tau))
    else:
        ni,nj=np.kron(n,I),np.kron(I,n);H=np.kron(K,I)+np.kron(I,K)+det[0]*ni+det[1]*nj
        if gate=='ZZ':H+=(1+er)*phi/tau*(2*ni@nj-ni-nj)
        else:
            e=(1+er)*np.pi/(2*tau);chi=(1+er)*(2*np.pi*CAL['chi_MHz'] if kind=='charge' else old.D['swap_chi_rad_per_us']);H+=e*(np.kron(a.T,a)+np.kron(a,a.T)-ni-nj)+chi*ni@nj
    F=[];t1,tp=(50,75) if case=='stress' else (100,150) if case=='nominal' else (np.inf,np.inf)
    for i in range(len(ss)):
        for op,rate in [(a,1/t1),(n,2/tp)]:
            if rate:F.append(np.sqrt(rate)*(op if len(ss)==1 else np.kron(op,I) if i==0 else np.kron(I,op)))
    return H,F,a,n

@lru_cache(None)
def gate_channel(d,gate,phi,case,ss,kind):
    tau=dur[gate] if kind=='charge' else old.D['durations_us'][gate];H,F,a,n=model(d,gate,phi,tau,case,ss,kind)
    L=old.lind(H,F);q=len(H);B=np.zeros_like(H)
    # RWA ladder residual: for charge, only next-level ratio is needed, independent of all other new levels.
    rd=(CAL['adjacent_charge_ratios'][d-1] if kind=='charge' else np.sqrt(d))
    p=np.zeros((d,d));p[-1,-1]=1
    if gate=='X':B=(((1.01 if case=='stress' else 1)*phi/(2*tau))*rd)**2*p
    if gate=='SWAP':B=(((1.01 if case=='stress' else 1)*np.pi/(2*tau))*rd)**2*(np.kron(p,a.T@a)+np.kron(a.T@a,p))
    # Exact integral of positive boundary observable in the finite model. No quadrature error.
    aug=np.zeros((q*q+1,q*q+1),complex);aug[:-1,:-1]=L;aug[-1,:-1]=B.T.ravel();ev=la.expm(tau*aug)
    return ev[:-1,:-1],ev[-1,:-1],tau

def run(d,periods,delta,case,defer,kind='charge'):
    tic=time.time();ids=old.embed_indices(N,d);rho=np.zeros((d**N,d**N),complex);rho[0,0]=1
    ideal=old.ideal_states(N,delta,periods)[0][-1];seq=fusion(periods,delta,defer);maxleak=0;err=0;led=0;tc=0.;trerr=0.;by={k:0. for k in ['X','SWAP','Z','ZZ']}
    for gate,ss,phi in seq:
        for s in ss:
            S,I,tau=gate_channel(d,gate,phi,case,s,kind);p=old.red(rho,s,N,d);b=float((I@p.ravel()).real);assert b>-1e-9
            bd=2*np.sqrt(tau*max(0,b));by[gate]+=bd;err+=bd;rho=old.apply(rho,S,s,N,d)
        tc+=tau;maxleak=max(maxleak,1-np.trace(rho[np.ix_(ids,ids)]).real);trerr=max(trerr,abs(np.trace(rho)-1))
    pr=rho[np.ix_(ids,ids)];e0=-J-h;e=old.energy(rho,N,d);over=np.trace(pr@ideal).real;leak=1-np.trace(pr).real
    assert trerr<1e-8 and 0<=over<=1+1e-8
    res=dict(levels=d,periods=periods,delta=delta,case=case,deferred_endpoint=defer,model=kind,physical_us=tc,layers=len(seq),gate_count=sum(len(s) for _,s,_ in seq),overlap=float(over),leakage=float(leak),max_layer_leakage=float(maxleak),energy_error=float(abs(e-e0)),trace_error=float(trerr),truncation_trace_upper_raw=float(err),truncation_trace_upper=float(min(2,err)),truncation_by_gate=by,runtime_s=time.time()-tic)
    print('RUN',res,flush=True);return res

def swap_check():
    tau=dur['SWAP'];out=[]
    for d in [3,4,5,6]:
        H,*_=model(d,'SWAP',np.pi/2,tau,'coherent',(0,1),'charge');p=np.eye(d*d)[:,old.embed_indices(2,d)];err=la.norm(la.expm(-1j*tau*H)@p-p[:,[0,2,1,3]],2);assert err<1e-11;out.append([d,float(err)])
    return out

def main():
    out={'status':'numerical RWA charge-calibrated model; not physical extraction','environment':{'numpy':np.__version__,'scipy':scipy.__version__,'python':sys.version},'calibration':CAL,'swap_exact':swap_check(),'fusion_checks':{},'runs':[]}
    for p in [1,2,3,4]:out['fusion_checks'][str(p)]=exact_fusion_check(.2,p)
    OUT.write_text(json.dumps(out,indent=2));print('CAL',CAL,'fusion',out['fusion_checks'],flush=True)
    # Keep true repeated-routing and endpoint-only separate. Preserve all failed tests.
    for d,p,delta,case,defer in [(3,4,.2,'nominal',False),(3,4,.2,'stress',False),(3,20,.2,'nominal',True),(3,20,.2,'stress',True),(3,20,.2,'nominal',False),(3,20,.4,'nominal',True),(3,20,.1,'nominal',True),(4,1,.2,'nominal',True)]:
        out['runs'].append(run(d,p,delta,case,defer));OUT.write_text(json.dumps(out,indent=2))
    print('PASS numerical only',flush=True)
if __name__=='__main__':main()
