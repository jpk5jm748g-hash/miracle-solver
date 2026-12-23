"""Circuit-design preflight. Units GHz, ns, fF. No fitted experimental data."""
import numpy as np, json
from scipy.constants import elementary_charge as e, h, k
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from pathlib import Path
ROOT=Path(__file__).resolve().parent
EC=.25; F0=5.; FS=5.5; G=.005; T=.05; TEMP_GHZ=k*T/h/1e9

def levels(ej,ncut=24,L=6):
    n=np.arange(-ncut,ncut+1,dtype=float)
    w,v=eigh_tridiagonal(4*EC*n*n,np.full(2*ncut,-ej/2),select='i',select_range=(0,L-1))
    # real phases chosen to make neighboring charge matrix elements positive
    for i in range(1,L):
        if np.dot(v[:,i-1]*n,v[:,i])<0:v[:,i]*=-1
    return w-w[0],v.T@(n[:,None]*v),v

def ej_for(f):return brentq(lambda ej:levels(ej)[0][1]-f,1,100)
EJb,EJs=ej_for(F0),ej_for(FS); phi=np.arccos(EJb/EJs)/np.pi
E0,N0,_=levels(EJb); E1,N1,_=levels(EJs)
Ceff=e*e/(2*h*EC*1e9)*1e15
# Hc/h = 4e^2(C^-1)_12/h * n_s n_b. Match on-resonance exchange.
Kc=G/N0[0,1]**2
r=Kc/(8*EC); Ctot=Ceff/(1-r*r); Cc=r*Ctot; Cg=Ctot-Cc
# flux grid, exact charge basis; align signs between successive basis sets
phis=np.linspace(0,phi,81); es=[]; ns=[]; ad=[]; prev=None
for p in phis:
    ej=EJs*np.cos(np.pi*p); ee,nn,v=levels(ej)
    es.append(ee); ns.append(np.diag(nn,1))
    # H'=pi EJmax sin(pi phi) cos(phase); offdiagonal matrix element / gap^2
    cv=(v[1:].T@v[:-1]+v[:-1].T@v[1:])/2
    hp=np.pi*EJs*np.sin(np.pi*p)*cv
    gap=ee[:,None]-ee[None,:]; np.fill_diagonal(gap,np.inf)
    ad.append(float(np.max(abs(hp/gap**2)))/(2*np.pi))
ES=CubicSpline(phis,es); NS=CubicSpline(phis,ns)
res={'design_assumptions':{'fB_GHz':F0,'fS_idle_GHz':FS,'EC_GHz':EC,'g_on_GHz':G,'bath_K':T,'T1_ns':100000,'Tphi_ns':150000},'circuit':{'EJb_GHz':EJb,'EJsmax_GHz':EJs,'flux_resonance_Phi0':phi,'Ceff_fF':Ceff,'Ccouple_fF':Cc,'Cground_each_fF':Cg,'Cmatrix_diag_fF':Ctot,'Ic_b_nA':4*np.pi*e*EJb*1e9*1e9,'Ic_each_SQUID_junction_nA':2*np.pi*e*EJs*1e9*1e9,'alphaB_MHz':1000*(E0[2]-2*E0[1]),'alphaS_idle_MHz':1000*(E1[2]-2*E1[1]),'g_idle_MHz':1000*Kc*N0[0,1]*N1[0,1]},'charge_convergence_GHz':{str(c):float(max(abs(levels(EJb,c)[0]-E0))) for c in (16,20,24,32)},'adiabatic_indicator_coefficient_ns_per_Phi0':max(ad),'thermal_fB_excited_2level':1/(1+np.exp(F0/TEMP_GHZ)),'source_levels_GHz':E1.tolist(),'battery_levels_GHz':E0.tolist()}
if __name__=='__main__':
    (ROOT/'design_r07.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
