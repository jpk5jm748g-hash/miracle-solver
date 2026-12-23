"""Effective-model design and numerical Lindblad stress test, not hardware data."""
from fractions import Fraction as F
from pathlib import Path
import json, csv, numpy as np
from scipy.integrate import solve_ivp
from scipy.constants import e,h,hbar
from r08_exchange import candidate
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'
cert=json.loads((DATA/'r08_exchange_certificate.json').read_text())
k=[F(x)*F(99,100) for x in cert['best']['knots']]
c=candidate(k); area=F(3,len(k)-1)*sum((a+b)/2 for a,b in zip(k,k[1:])); en=F(c['energy_exact']); gain=F(1,200); t0=F(1,50_000_000); T=3*t0
# Residual frequency bound 20 kHz, pi <= 22/7; two damping and two dephasing jumps.
errH=gain*area/2 + 3*F(22,7)*20000*t0
errD=T*(2*20000+10000)
assert en*(1+gain)**2<=F(43,10)
assert max(k)*(1+gain)<=2 and max(abs(a-b)*F(len(k)-1,3) for a,b in zip(k,k[1:]))*(1+gain)<=2
lower=F(c['lower_exact'])-errH-errD
# Logical Hilbert order R,S,M. Loss rates in dimensionless time.
I=np.eye(2,dtype=complex); Z=np.diag([1.,-1.]); L=np.array([[0.,1.],[0.,0.]])
HX=np.zeros((4,4),complex); HX[1,2]=HX[2,1]=.5
HZ=np.diag([0.,-.5,.5,0.]); HX=np.kron(I,HX); HZ=np.kron(I,HZ)
psi=np.zeros(8,complex);psi[[0,6]]=1/np.sqrt(2);rho0=np.outer(psi,psi.conj()); bell=np.array([1.,0.,0.,1.])/np.sqrt(2)
phase=np.kron(I,np.kron(I,np.diag([1.,1j])))
J=[np.kron(I,np.kron(L,I))*np.sqrt(float(t0)*20000),np.kron(I,np.kron(I,L))*np.sqrt(float(t0)*20000),np.kron(I,np.kron(Z,I))*np.sqrt(float(t0)*5000),np.kron(I,np.kron(I,Z))*np.sqrt(float(t0)*5000)]
D=[a.conj().T@a for a in J]; ks=np.array(list(map(float,k))); ts=np.linspace(0,3,len(k))
def solve(det,g,offset,tol,step):
    def rhs(s,y):
        r=y.reshape(8,8);H=(1+g)*np.interp(s,ts,ks)*HX+(det+offset)*HZ
        dr=-1j*(H@r-r@H)
        for a,b in zip(J,D):dr+=a@r@a.conj().T-(b@r+r@b)/2
        return dr.ravel()
    s=solve_ivp(rhs,[0,3],rho0.ravel(),method='DOP853',rtol=tol,atol=tol/20,max_step=step);assert s.success
    r=s.y[:,-1].reshape(8,8); p=phase@r@phase.conj().T;rm=np.trace(p.reshape(2,2,2,2,2,2),axis1=1,axis2=4).reshape(4,4)
    return float((bell@rm@bell).real),float(abs(np.trace(r)-1)),float(np.linalg.eigvalsh((r+r.conj().T)/2).min())
rows=[]
for d in [0.,.6]:
    for g in [-.005,0.,.005]:
        for f in [-20000,0,20000]:
            off=2*np.pi*f*float(t0);a,tr,mn=solve(d,g,off,1e-9,.025);b,tr2,mn2=solve(d,g,off,1e-11,.0125)
            assert b>=float(lower)-1e-8 and abs(a-b)<1e-6 and tr2<1e-10 and mn2>-1e-10
            rows.append(dict(detuning=d,gain_error=g,offset_Hz=f,fidelity=b,integrator_difference=abs(a-b),trace_error=tr2,min_eigenvalue=mn2))
with (DATA/'r08_device_scenarios.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
with (ROOT/'design/waveform.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['time_ns','nominal_voltage_mV','effective_g_over_2pi_MHz']);w.writerows([(60*i/(len(k)-1),float(u)*10,float(u)/(4*np.pi*float(t0))/1e6) for i,u in enumerate(k)])
# First-order transmon starting point, not extracted device values.
transmons=[]
for f in [5.0,5.0342]:
    ec=.2;ej=(f+ec)**2/(8*ec);transmons.append(dict(frequency_GHz=f,EC_over_h_GHz=ec,EJ_over_h_GHz=ej,C_fF=e*e/(2*h*ec*1e9)*1e15,Ic_nA=2*e*h*ej*1e9/hbar*1e9))
out={'scope':'Effective two-qubit exchange model only; prospective requirements, no fabricated or measured device; physical control transfer, leakage and SPAM are not calibrated. No strict finite Fourier bandlimit asserted.','guardband_scale':'99/100','nominal_certificate':c,'area_exact':str(area),'energy_worst_pJ':float(en*(1+gain)**2/25),'voltage_worst_mV':float(max(k)*(1+gain)*10),'slew_worst_V_per_s':float(max(abs(a-b)*F(len(k)-1,3) for a,b in zip(k,k[1:]))*(1+gain)*500000),'gain_tolerance':float(gain),'residual_detuning_Hz':20000,'T1_min_us':50,'Tphi_min_us':100,'Hamiltonian_probability_error_upper':float(errH),'dissipative_probability_error_upper':float(errD),'robust_lower_exact':str(lower),'robust_lower':float(lower),'numerical_cases':len(rows),'numerical_min':min(r['fidelity'] for r in rows),'numerical_max_integrator_difference':max(r['integrator_difference'] for r in rows),'max_trace_error':max(r['trace_error'] for r in rows),'minimum_numerical_eigenvalue':min(r['min_eigenvalue'] for r in rows),'design_detuning_offset_MHz':.6/(2*np.pi*float(t0))/1e6,'maximum_effective_exchange_MHz':1/(2*np.pi*float(t0))/1e6,'transmon_first_order_starting_values':transmons}
(DATA/'r08_device_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='nominal_certificate'},indent=2))
