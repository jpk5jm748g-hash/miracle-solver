#!/usr/bin/env python3
"""Frozen continuum certificate replay and exact finite rank checks, without LP."""
from fractions import Fraction as F
from pathlib import Path
import json, sympy as sp
import spectral_r09 as s
import sector_r06 as sec
import spectral_r07 as r
from observables_r03 import outward

def main():
    g,fs=s.prepare();d=s.inputs();data=s.load('spectral_r09_results.json');assert [[t,str(k),str(a),str(b)] for t,k,a,b in fs]==data['features'];lo,hi=d['prior'];ys=r.makegrid(g,8);n=0
    for row in data['results']:
        K=F(row['K']);L,U=r.log(2*K);tl=s.lower(K,True);tu=s.upper(K,True);assert row['tail_normalized']==[str(s.fl(tl)),str(s.ce(tu))]
        for c in row['certificates']:
            sg=c['sign'];co=list(map(F,c['coefficients']));val,shift,ns,gap=s.prev.adaptive(K,ys,fs,co,sg);assert str(shift)==c['intercept'] and str(s.fl(val))==c['objective_lower'] and ns==c['splits'] and str(s.ce(gap))==c['gap'];assert gap<=F(1,10**6)
            if sg==-1:
                u=min([b for t,k,a,b in fs if t=='r' and k==K] or [F(1)]);j=-r.log(u)[1] if u>0 else F(0);cand=L+val+max(j,tl);lo=max(lo,cand);assert str(s.fl(cand))==c['candidate']
            else:cand=U-val+tu;hi=min(hi,cand);assert str(s.ce(cand))==c['candidate']
            n+=1
    assert outward(lo,hi)==data['interval'];print(n,'frozen continuum dual certificates PASS')
    for a in s.load('sector_r09_results.json'):
        S=sp.Matrix([[F(x) for x in row] for row in a['S']]);U=sp.Matrix([[F(x) for x in row] for row in a['U']]);N=a['N'];beta=F(a['beta']);H=sp.diag(*[(-2-F(2,k*k))*S[i,i] for i,k in enumerate(range(2,N+1))])+S*U.inv()*S
        assert sec.inertia(U)[0]==0 and sec.inertia(H-beta*S)[0]<=1 and beta<=-2-F(2,(N+1)**2);assert list(map(str,sec.inertia(H-beta*S)[1]))==a['pivots']
    print('three frozen rank comparisons PASS')
    # Independent small polynomial checks of the perimetric integration and Breit reduction.
    from tail_force_r09 import angular,integ
    import hylleraas_cert as h
    from breit_r09 import eval_trial
    import mpmath as mp
    with mp.workdps(65):
        def m(f):return mp.mpf(f.numerator)/f.denominator
        for i,j in [(2,0),(1,1),(0,2),(3,2),(6,5),(0,12)]:
            x,y=angular(i,j);v=mp.quad(lambda t:t**i*(1-t)**j/(1+t)**(i+j-1),[0,1]);assert abs(m(x)+m(y)*mp.log(2)-v)<mp.mpf('1e-50')
    print('six independent high-precision perimetric angular spot checks PASS (not proof)')
    den,lap,oo,C=eval_trial({'zeta':'1','exponents':[[0,0,0]],'coefficients':[1]});assert oo==0;print('separable 1s product transverse orbit-orbit integral exactly zero PASS')
if __name__=='__main__':main()
