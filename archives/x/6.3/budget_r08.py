#!/usr/bin/env python3
"""Outward interval budget for the selected static nonrecoil operator only."""
import json
from pathlib import Path
from fractions import Fraction as F
from observables_r03 import outward
from gaussian_helium import PI,add,scale,mul,inv
from spectral_r07 import log

def load(p):return json.loads(Path(p).read_text())
def run():
    o=load('observables_r06_results.json');p=load('spectral_tail_r08_results.json');a=load('energy_r08_trial.json');alpha=F('0.0072973525643');conv=2*F('3289841960250000')/10**6;goal=F('0.4772');c=tuple(map(F,o['contact_nuclear_exact']));AS=tuple(map(F,o['AS_exact']));fac=alpha**3*conv;la=log(alpha)
    def calc(ab):
        l,u=map(F,ab);co=scale(add(add((F(19,30),)*2,scale(la,-2)),(-u,-l)),F(16,3));return scale(add(mul(co,c),mul(scale(inv(PI),-F(7,6)),AS)),fac)
    prior=calc(p['prior']);new=calc(p['interval']);l,u=map(F,[a['lower'],a['upper']]);sens=scale(c,fac*F(16,3));oldw=prior[1]-prior[0];w=new[1]-new[0]
    out={'static_nonrecoil_MHz_prior':outward(*prior),'static_nonrecoil_MHz_R08':outward(*new),'width_MHz_prior':float(oldw),'width_MHz_R08':float(w),'width_reduction_fraction':float(1-w/oldw),'energy_width_MHz':float((u-l)*conv),'historical_discrepancy_MHz':str(goal),'energy_width_to_goal_ratio':float((u-l)*conv/goal),'max_Bethe_width_full_goal_budget':float(goal/sens[1]),'Bethe_width_ratio_to_goal':float((F(p['interval'][1])-F(p['interval'][0]))*sens[1]/goal),'scope':'static m alpha^5 nonrecoil operator on finite-mass reference, not a matched full QED interval'}
    Path('budget_r08_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
