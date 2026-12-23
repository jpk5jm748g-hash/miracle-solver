#!/usr/bin/env python3
"""Exact rank-gap energy transfer and selected static m alpha^5 budget."""
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal,getcontext
import json
from gaussian_helium import PI,add,mul,inv,scale
from spectral_r07 import log
from observables_r03 import outward,ru,rl
getcontext().prec=50
load=lambda p:json.loads(Path(p).read_text())
def dec(x):return str(Decimal(x.numerator)/Decimal(x.denominator))
def fl(x,n=10**15):return F((x*n).numerator//(x*n).denominator,n)
def ce(x):return -fl(-x)
def main():
    x=load('energy_r08_trial.json');e,v=map(F,[x['rayleigh'],x['variance_upper']]);b=max(F(a['beta']) for a in load('sector_r09_results.json'));l=e-v/(b-e);C=2*F('3289841960250000')/10**6
    y={'source':'energy_r08_trial.json','beta':str(b),'lower_exact':str(l),'upper_exact':str(e),'endpoints_15_digits':[dec(fl(l)),dec(ce(e))],'exact_width_MHz':dec((e-l)*C),'display_width_MHz':dec((ce(e)-fl(l))*C),'R08_rounded_width_MHz':dec((F(x['upper'])-F(x['lower']))*C),'frozen_replay':'PASS' if '90-digit frozen continuum energy replay PASS' in Path('verify_r08_energy_r09.log').read_text() else 'NOT COMPLETE'};Path('energy_r09_results.json').write_text(json.dumps(y,indent=2)+'\n');print({k:v for k,v in y.items() if k not in ['lower_exact','upper_exact']})
    o=load('observables_r06_results.json');p=load('spectral_r09_results.json');alpha=F('0.0072973525643');goal=F('0.4772');c=tuple(map(F,o['contact_nuclear_exact']));AS=tuple(map(F,o['AS_exact']));fac=alpha**3*C;la=log(alpha)
    def calc(ab):
        l,u=map(F,ab);co=scale(add(add((F(19,30),)*2,scale(la,-2)),(-u,-l)),F(16,3));return scale(add(mul(co,c),mul(scale(inv(PI),-F(7,6)),AS)),fac)
    prior=calc(p['prior']);new=calc(p['interval']);sens=scale(c,fac*F(16,3));w=new[1]-new[0];oldw=prior[1]-prior[0];M=F(x['mass']);a=F(1,2)+1/(2*M)
    out={'prior_interval_MHz':outward(*prior),'new_interval_MHz':outward(*new),'prior_width_MHz':float(oldw),'new_width_MHz':float(w),'width_reduction':float(1-w/oldw),'Bethe_width':float(F(p['interval'][1])-F(p['interval'][0])),'full_budget_Bethe_width':float(goal/sens[1]),'energy_width_MHz':float((e-l)*C),'normalized_force_tail_asymptotic_coefficient':outward(4/ru(a),4/rl(a)),'normalized_integral_tail_asymptotic_coefficient':outward(8/ru(a),8/rl(a)),'scope':'selected static m alpha^5 nonrecoil operator, finite-mass state only'};Path('budget_r09_results.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
