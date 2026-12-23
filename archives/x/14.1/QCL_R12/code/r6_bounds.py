"""Finite-footprint Gaussian variance; kinetic entropy/activity bounds;
nonparametric reliability screens and thermal necessary conditions. Local algebra only.
"""
import json, math, numpy as np
from scipy.constants import e,k as kB
from scipy.integrate import quad
from r3 import D,steady,CFG

def gaussian_ratio(L,lc):
    a=lc/L;f=math.sqrt(2*math.pi)*a*math.erf(1/(math.sqrt(2)*a))-2*a*a*(-math.expm1(-1/(2*a*a)))
    # exact integral in one dimension divided by L^2
    ref=2*quad(lambda x:(1-x)*math.exp(-x*x/(2*a*a)),0,1,epsabs=1e-14)[0]
    assert abs(f-ref)<1e-13
    return dict(L_nm=L,correlation_nm=lc,variance_exact_over_delta2=f*f,variance_large_area_over_delta2=2*math.pi*a*a,ratio=f*f/(2*math.pi*a*a),integral_error=abs(f-ref))

def kinetic(v,tag,T,stim):
    edge=np.array(v['edge_table']);a,b=v['chosen']['a'],v['chosen']['b'];E=v['chosen']['gap_eV'];p,j,heat,ent,res,*_=steady(edge,v['nstates'],(a,b,stim) if stim else None);vp=CFG[tag]['field']*sum(CFG[tag]['th']) if tag=='THz' else v.get('field_eV_nm',CFG[tag]['field'])*sum(CFG[tag]['th']);i,k=edge[:,:2].astype(int).T;g=edge[:,3];fw=p[i]*(edge[:,4]+edge[:,6]);bw=p[k]*(edge[:,5]+edge[:,7]);ok=(fw>0)&(bw>0);assert np.all(ok)
    F=float(fw[edge[:,2]==1].sum());B=float(bw[edge[:,2]==1].sum());A=F+B;assert abs(F-B-j)<1e-12 and F>B>0
    phot=stim*(p[a]-p[b]);Pin=vp*j;Popt=E*phot;kb=kB*T/e;entropy=ent
    if stim and p[a]!=p[b]:entropy+=phot*np.log(p[a]/p[b]);ldb=float(np.max(abs(np.log((edge[:,4]+edge[:,6])/(edge[:,5]+edge[:,7]))-g/kb)));entropy_gap=abs(entropy-heat/kb)
    else:ldb=float(np.max(abs(np.log((edge[:,4]+edge[:,6])/(edge[:,5]+edge[:,7]))-g/kb)));entropy_gap=abs(entropy-heat/kb)
    lower=j*math.log(F/B);bound=1-kb*lower/Pin;quadbound=1-2*kb*j*j/A/Pin
    assert abs(Pin-Popt-heat)<1e-10 and entropy_gap<1e-10 and entropy>=lower-1e-12 and bound<=quadbound+1e-12 and Popt/Pin<=bound+1e-12
    return dict(tag=tag,T_K=T,stim_ps=stim,photon_eV=E,net_step_ps=j,stage_activity_ps=A,net_photon_ps=phot,heat_eV_ps=heat,entropy_kB_ps=entropy,logsum_entropy_lower_kB_ps=lower,internal_optical_fraction=Popt/Pin,activity_WPE_upper=bound,quadratic_upper=quadbound,local_detailed_balance_defect=ldb,entropy_balance_defect=entropy_gap)

def zero_test(p,alpha=.05):
    return math.ceil(math.log(alpha)/math.log1p(-p))
if __name__=='__main__':
    ga=[gaussian_ratio(L,c) for L in [50,100,200] for c in [4,8,12]]
    thz=json.loads((D/'r3_opt_cases.json').read_text());mid=[v for v in json.loads((D/'r5_mid_dark.json').read_text()) if v.get('field_eV_nm')==.009 and v.get('ns_m2')==9e14 and v.get('dx_nm',1)<.075][0]
    rows=[kinetic(v,'THz',v['T_K'],s) for v in thz for s in [0,.1,1.,10.]]+[kinetic(mid,'midIR',300.,s) for s in [0,.1,1.,10.]]
    rel=[]
    for N in [60,171,180,369]:
        p=.01/N;rel.append(dict(N=N,per_stage_failure_budget=p,independent_stage_zero_failure_tests=zero_test(p),device_zero_failure_tests=zero_test(.01)))
    thermal=[]
    for v in json.loads((D/'r5_mid_fine.json').read_text()):
        H=v['Pin_area_Wm2']-v['Pout_area_Wm2'];t=60*59.8e-9
        thermal.append(dict(ns=v['ns_m2'],heat_Wm2=H,R_area_max_for_350K_at_300K=50/H,min_k_if_zero_interface_for_350K=t*H/(8*50),fixed_300K_source_rise_K=[H*(t/(8*k)+rb/2) for k,rb in [(6,1e-8),(3,1e-7)]],warning='fixed 300 K heat source, not a temperature-coupled root'))
    o=dict(gaussian=ga,kinetic=rows,reliability=rel,midIR_fixed_source=thermal)
    (D/'r6_bounds.json').write_text(json.dumps(o,indent=2));print(json.dumps(o,indent=2))
