#!/usr/bin/env python3
"""Sensitivity and partial leading static QED envelope, no empirical fit."""
from fractions import Fraction as F
import json
from pathlib import Path
from gaussian_helium import PI,add,scale,mul,inv
from observables_r03 import outward
from spectral_r07 import log

def run():
 o=json.loads(Path('observables_r06_results.json').read_text());s=json.loads(Path('spectral_r07_results.json').read_text());alpha=F('0.0072973525643');conv=2*F('3289841960250000')/10**6;goal=F('0.4772');c=tuple(map(F,o['contact_nuclear_exact']));AS=tuple(map(F,o['AS_exact']));z=F(2);fac=alpha**3*conv;la=log(alpha)
 def calc(a):
  lo,hi=map(F,a);coef=scale(add(add((F(19,30),)*2,scale(la,-2)),(-hi,-lo)),8*z/3);E=add(mul(coef,c),mul(scale(inv(PI),-F(7,6)),AS));return scale(E,fac)
 old=calc(s['prior']);new=calc(s['interval']);sens=scale(c,fac*8*z/3);req=goal/sens[1];aswidth=scale(mul(scale(inv(PI),F(7,6)),(AS[1]-AS[0],)*2),fac)[1]
 # Selected static operator evaluated on finite-mass state; excludes matched radiative recoil.
 out={'static_nonrecoil_operator_MHz_R06':outward(*old),'static_nonrecoil_operator_MHz_R07':outward(*new),'log_sensitivity_MHz_per_unit':outward(*sens),'max_log_width_if_full_discrepancy_budget':str(req),'pair_term_width_MHz_upper':str(aswidth),'R07_Bethe_interval':s['interval'],'scope':'selected static m alpha^5 expression evaluated on finite-mass triplet; not full matched finite-mass QED correction or ionization frequency'}
 Path('budget_r07_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({**out,'max_log_width_float':float(req),'pair_term_width_float':float(aswidth),'old_width':float(old[1]-old[0]),'new_width':float(new[1]-new[0])},indent=2),flush=True)
if __name__=='__main__':run()
