#!/usr/bin/env python3
"""Replay rational certificates (no optimization) and check quantization diagnosis.
--energy also reruns the full exact continuum energy integration.
"""
from fractions import Fraction as F
import json,sys
from pathlib import Path
from observables_r03 import outward
import spectral_tail_r08 as t
import spectral_r07 as r

def load(p):return json.loads(Path(p).read_text())
def run():
    a=load('he_r04_32_1_finite.json');b=load('energy_r08_trial.json');assert a['exponents']==b['exponents'];assert all(round(F(x,10**48))==y for x,y in zip(b['coefficients'],a['coefficients']));print('3128 / 3128 coefficient rounding identities PASS',flush=True)
    if '--energy' in sys.argv:
        import helium_r04 as h
        e,v,L=h.certify(b['exponents'],b['coefficients'],F(b['mass']),F(b['zeta']),F(b['beta']));assert e==F(b['rayleigh']) and v==F(b['variance_upper']) and outward(L,e)==[b['lower'],b['upper']];print('90-digit frozen continuum energy replay PASS',flush=True)
    o,g,dl,du,lo,hi,features=t.s.prepare();data=load('spectral_tail_r08_results.json');assert [[k,str(x),str(a),str(b)] for k,x,a,b in features]==data['features'];ys=r.makegrid(g,8);n=0
    for rec in data['results']:
        K=F(rec['K']);L,U=r.log(2*K)
        for c in rec['certificates']:
            sign=c['sign'];co=list(map(F,c['coefficients']));val,shift,splits,gap=t.adaptive(K,ys,features,co,sign);assert str(shift)==c['intercept'] and str(r.rational_floor(val))==c['objective_lower'] and splits==c['splits'] and str(r.rational_ceil(gap))==c['certificate_min_gap_upper'];assert gap<=F(1,10**6)
            if sign==-1:
                u=min([f[3] for f in features if f[0]=='r' and f[1]==K] or [F(1)]);cand=L+val+(-r.log(u)[1] if u>0 else F(0));lo=max(lo,cand);assert str(r.rational_floor(cand))==c['candidate']
            else:
                cand=U-val+r.tail_upper(K,o,du)/dl;hi=min(hi,cand);assert str(r.rational_ceil(cand))==c['candidate']
            n+=1
    assert outward(lo,hi)==data['interval'];print(n,'adaptive spectral dual certificates PASS',flush=True)
    # Exact polynomial inequality at Rellich angular symbols: c=3/4-l(l+1),
    # coefficient of xi^2 = 4-2c positive, |c|>=3/4 for every integer l>=0.
    for l in range(100):
        c=F(3,4)-l*(l+1);assert c*c>=F(9,16) and 4-2*c>0
    print('angular symbol checks 100 PASS; all-l proof in manuscript',flush=True)
if __name__=='__main__':run()
