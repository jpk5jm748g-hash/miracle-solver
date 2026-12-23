"""Prospective source-plane calibration, resource bounds, and functional blueprint.
No measured input or full-vector Maxwell model. All generated datasets are model estimates.
"""
from pathlib import Path
from fractions import Fraction as F
import json,math,csv
from verify_r08 import power,point,herald,conditional,bank,B,TARGET
R=Path(__file__).resolve().parent

def zero_count_n(p,alpha):
    n=math.ceil(math.log(float(alpha))/math.log1p(-float(p)))
    while power(1-p,n)[1]>alpha:n+=1
    while n>0 and power(1-p,n-1)[1]<=alpha:n-=1
    assert power(1-p,n)[1]<=alpha<power(1-p,n-1)[0]
    return n

def hbt(n,pA,pB):return 1-(1-pA)**n-(1-pB)**n+(1-pA-pB)**n
# Conditional HBT bound valid for every photon count if independent thinning and
# no saturation-related suppression; all scheduled attempts incl no herald.
pA=pB=F(49,100);f=2*pA*pB
assert all(hbt(n,pA,pB)>=f for n in range(2,101))
alpha=F(1,10000);beta=F(1,2000);nzero=zero_count_n(beta*f,alpha)
# Source-bank model and nominal energy/latency values.
x=json.loads((R/'verification_r08.json').read_text());h=6.62607015e-34;c=299792458.;wl=1550e-9;Epair=2*h*c/wl
rows=[]
for s in x['scenarios']:
    r=s['best'];e=F(str(s['e']));q=F(str(s['q']));t=F(str(s['t']));a=q*t**r['depth'];l=F(r['pump_lambda_exact']);N=r['leaves'];mu=N*float(l/(1-l));others=[F(v['score_upper_exact']) for v in s['depths'] if v['depth']!=r['depth']]+[F(s['all_omitted_score_upper_exact'])]
    assert max(others)<F(r['score_lower_exact']), 'best depth not unique'
    rows.append(dict(mode=s['mode'],e=s['e'],t=s['t'],cap=s['beta_cap'],leaves=N,mean_generated_pairs=mu,generated_pair_energy_j=mu*Epair,best_depth_certified=True,score_lower=r['score_lower'],global_score_upper=s['global_score_upper'],optimistic_score_upper=min(1,s['global_score_upper']+s['beta_cap'])))
# Historical bank and new full-reserve bank are evaluated at fixed settings.
old=[]
for mode in ['threshold','pnr']:
    l=F(1,2) if mode=='pnr' else F(1,4);e=F(49,50);a=F('0.995')*F('0.999')**5
    lo,hi,p1l,p1u,bl,bu,h0=point(l,e,a,32,mode)
    old.append(dict(mode=mode,pump_lambda=float(l),herald=float(h0),single_probability=float(p1l),multiphoton_probability=float(bu),robust_score=float(F(1,2)+lo),bad_budget_pass=bu<=F(1,1000)))
# A selected interior (not maximum) design with reserve below 0.0005.
l=F('.011');e=F('.98');a=F('.995')*F('.999')**9;N=512;r=l*(1-e)
lo,hi,p1l,p1u,bl,bu,h0=point(l,e,a,N,'pnr');assert bu<F('.0005') and F(1,2)+lo>=TARGET
Fz=lambda x:(1-r)**2*(1-a+a*x)/(1-r*(1-a+a*x))**2
hlo,hhi=bank(h0,N);cc=1-Fz(1-pA)-Fz(1-pB)+Fz(1-pA-pB)
pc=hhi*cc;assert pc<F('.000205')
# Predeclared HBT acceptance for nonzero coincidences. Chernoff lower tail,
# Bernstein upper tail; e^10>10^4 certified with positive rational series.
nt=15000000;kt=3330;th=F(kt,nt);null=beta*f;alt=F('.000205')
xnull=nt*(null-th)**2/(2*null);xalt=nt*(th-alt)**2/(2*alt+F(2,3)*(th-alt))
assert min(xnull,xalt)>10 and sum(F(10)**k/math.factorial(k) for k in range(21))>10000
from scipy.stats import binom
interior={'leaves':N,'depth':9,'lambda_exact':str(l),'single_probability_lower':float(p1l),'beta_upper':float(bu),'score_lower':float(F(1,2)+lo),'iid_planning_power_after_003_allowance':float(binom.sf(5642,6000,float(F(1,2)+lo)-.003)),'hbt_coincidence_probability_upper':float(pc),'mean_pairs':N*float(l/(1-l)),'generated_pair_energy_j':N*float(l/(1-l))*Epair}
# Example buffer: published attenuation at 1550 nm, typical group index; no
# connectors/bends/coupling. Not a complete source or PMD qualification.
ng=1.4682;att_db_km=.18;buffers=[]
for guard_ns in (100,250,500,1000):
    L=c*guard_ns*1e-9/ng;db=att_db_km*L/1000;T=10**(-db/10)
    buffers.append(dict(guard_ns=guard_ns,length_m=L,straight_loss_db_at_spec_max=db,straight_transmission_at_spec_max=T,remaining_q_factor_if_q_995=.995/T))
smin=float((TARGET-F(1,2))/B);pair_floor=-math.log1p(-smin)
# With beta cap .0005, p0 upper and .002 slot allowance: old test still valid
# when all other bad events fit remaining .0005. No new test claimed as measured.
result={'scope':'PROSPECTIVE; no measurements, no verified device materials','hbt':{'pA_lower':str(pA),'pB_lower':str(pB),'coincidence_floor_given_multi':str(f),'beta_target':str(beta),'alpha':str(alpha),'zero_coincidence_trials_minimum':nzero,'adjacent_tail_verified':True,'nonzero_acceptance':{'trials':nt,'max_coincidences':kt,'null_coincidence_floor':float(null),'alternative_ceiling':float(alt),'lower_tail_exponent':float(xnull),'upper_tail_exponent':float(xalt),'each_error_bound':0.0001}},'interior_design':interior,'historical_32_leaf_stress':old,'resource_rows':rows,'optical_pair_energy_j_1550nm':Epair,'planning_single_probability_necessary':smin,'generated_pairs_necessary_lower_bound':pair_floor,'generated_energy_necessary_lower_bound_j':pair_floor*Epair,'selector_loss_db_at_t_999':-10*math.log10(.999),'selector_loss_db_at_t_995':-10*math.log10(.995),'router_057dB_transmission':10**(-.057/10),'buffer_scenarios':buffers}
(R/'hardware_r08.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
with (R/'resource_ledger_r08.csv').open('w',newline='') as f0:
    w=csv.DictWriter(f0,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
