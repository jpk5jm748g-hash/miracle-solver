"""Independent 2x2 propagator calibration, full multilevel validation and system power accounting."""
from simulate_r07 import *
from scipy.optimize import root
from scipy.linalg import expm
from scipy.constants import physical_constants
from scipy.integrate import quad
from pathlib import Path
c=np.array([.99836634,-.83441826,-.56834888]);
# one-excitation sector in {|10>, |01>}, traceless Hamiltonian in GHz.
def h2(p):
    delta=ES(p)[1]-F0;g=Kc*NS(p)[0]*N0[0,1];return np.array([[delta/2,g],[g,-delta/2]])
def prop(p,tol=1e-10):
    def fun(t,y):return (-2j*np.pi*h2(p*(1-np.cos(np.pi*t/Tr))/2)@y.reshape(2,2)).ravel()
    return solve_ivp(fun,(0,Tr),np.eye(2,dtype=complex).ravel(),rtol=tol,atol=tol*.01,method='DOP853').y[:,-1].reshape(2,2)
def residual(x):
    p=phi+x[0]*.001;dwell=x[1];U=prop(p);V=U.T@expm(-2j*np.pi*h2(p)*dwell)@U;return [V[0,0].real,V[0,0].imag]
r=root(residual,[1.0,42.6],tol=1e-10);p=phi+r.x[0]*.001;dw=r.x[1];print('root',r.success,p,dw,residual(r.x),flush=True)
pair=Pair(4);pair.phi=p;b=pair.full(c,dw,hold=1000,sample=15,extract=True);print('optimized',b['eta_transfer'],b['eta_preparation_to_storage'],b['states'][3]['pB1'],flush=True)
# 5-level and error test at optimized settings, 3-level corners and lifetime
checks=[]
for d,tol,delta,gscale,t1 in [(5,2e-8,0,1,100000),(4,2e-10,0,1,100000)]+[(3,2e-7,det,g,50000) for det in [-.5,.5] for g in [.98,1.02]]:
    m=Pair(d,rtol=tol,detMHz=delta,gscale=gscale,T1=t1,Tphi=1.5*t1);m.phi=p;o=m.full(c,dw);checks.append({'d':d,'rtol':tol,'delta_MHz':delta,'gscale':gscale,'T1_ns':t1,'eta_transfer':o['eta_transfer'],'pB1':o['states'][3]['pB1'],'leak_total':o['states'][3]['leakS']+o['states'][3]['leakB'],'ledger':max(abs(s['ledger_residual_GHz']) for s in o['stages'])});print(checks[-1],flush=True)
# Independent static full projected charge-coupling spectrum (includes counterrotating and non-neighbor terms).
static=[]
for fl in (0,phi,p):
    eS,nS,_=levels(EJs*np.cos(np.pi*fl));
    for d in (4,6):
        exact=np.diag((eS[:d,None]+E0[None,:d]).ravel())+Kc*np.kron(nS[:d,:d],N0[:d,:d]); nrS=np.diag(np.diag(nS,1)[:d-1],1);nrB=np.diag(np.diag(N0,1)[:d-1],1);rwa=np.diag((eS[:d,None]+E0[None,:d]).ravel())+Kc*(np.kron(nrS,nrB.T)+np.kron(nrS.T,nrB));ee=np.linalg.eigvalsh(exact);er=np.linalg.eigvalsh(rwa);ee-=ee[0];er-=er[0];static.append({'flux_Phi0':fl,'levels':d,'full_first_two_GHz':ee[1:3].tolist(),'rwa_first_two_GHz':er[1:3].tolist(),'difference_MHz':(1000*(ee[1:3]-er[1:3])).tolist()})
# Explicit line-power budget, assumed matched loads and no recovery; not measured hardware efficiency.
Phi0=physical_constants['mag. flux quantum'][0];M=2e-12;Ipk=p*Phi0/M;Z=50.;Eflux=Z*Ipk**2*(dw+2*Tr*3/8)*1e-9
Vfactor=h*1e9/(e*(.05/Ceff)*N1[0,1]);Edrive=Vfactor**2*quad(lambda t:abs(pulse(t,Tp,c[0],c[2])[0])**2,0,Tp)[0]*1e-9/(2*Z)
VfactorB=h*1e9/(e*(.05/Ceff)*N0[0,1]);ratio=(E1[2]-2*E1[1])/(E0[2]-2*E0[1]);Eextract=VfactorB**2*quad(lambda t:abs(pulse(t,Tp,c[0],c[2]*ratio)[0])**2,0,Tp)[0]*1e-9/(2*Z)
pre=b['states'][0];end=b['states'][3];workrec=-b['Wcontrol_signed_GHz'];output=b['battery_exergy_gain_GHz'];Eunit=h*1e9;gp=sum(max(0,x['W_on_GHz']) for x in b['stages']);gn=sum(max(0,-x['W_on_GHz']) for x in b['stages']);net=b['cycle_W_on_GHz'];esgen=(net/TEMP_GHZ)
budget={'combined_storage_plus_signed_flux_recovery_ratio':(output+max(0,workrec))/(pre['F_joint_GHz']+max(0,-workrec)), 'battery_exergy_J':output*Eunit,'net_flux_recoverable_J':workrec*Eunit,'prep_work_J':b['Wprep_GHz']*Eunit,'gross_stroke_input_J':gp*Eunit,'gross_stroke_recovered_J':gn*Eunit,'cycle_net_input_J':net*Eunit,'cycle_entropy_production_model_ledger':esgen,'flux_peak_A':Ipk,'matched_flux_line_energy_J':Eflux,'matched_drive_line_energy_J':Edrive,'matched_extraction_line_energy_J':Eextract,'matched_line_storage_ratio_upper_ignoring_fridge_readout':output*Eunit/(Eflux+Edrive),'matched_line_power_W_at_1kHz':(Eflux+Edrive+Eextract)*1000,'source_effective_two_level_T_K':-(h*FS*1e9/k)/np.log(pre['pS1']/pre['pS0']),'battery_effective_two_level_T_K':-(h*F0*1e9/k)/np.log(end['pB1']/end['pB0']),'max_single_excitation_idle_swap_probability':4*(Kc*N1[0,1]*N0[0,1])**2/((FS-F0)**2+4*(Kc*N1[0,1]*N0[0,1])**2),'max_projected_ramp_adiabatic_indicator':max(ad)*p*np.pi/(2*Tr),'readout_filter_suppression_min_source_if_internal_T1_200us':200/88.41941282883073}
print('budget',budget,flush=True)
res={'calibration':{'success':bool(r.success),'flux_Phi0':p,'dwell_ns':dw,'residual':residual(r.x),'on_detuning_MHz':(ES(p)[1]-F0)*1000},'baseline':b,'sensitivity':checks,'static_counterrotating_crosscheck':static,'power_budget':budget}
(ROOT/'refined_r07.json').write_text(json.dumps(res,indent=2)+'\n')
print('PASS',flush=True)
