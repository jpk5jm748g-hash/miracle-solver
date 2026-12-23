#!/usr/bin/env python3
"""Exchange-odd Hardy-Rellich bound for Araki-Sucher (ordinary positive integral).
Evaluate using exact existing frozen trial, tighter spectral gap, and rational intervals.
"""
import json
from pathlib import Path
from fractions import Fraction as F
from observables_r03 import ru,rl,araki,outward
import helium_r04 as r
import hylleraas_cert as h

def transfer(a,beta):
    e=F(a['rayleigh']);var=F(a['variance_upper']);L=max(F(a['lower']),e-var/(beta-e));U=min(F(a['upper']),e);q=min(var/(beta-e)**2,(e-L)/(beta-U));assert 0<=q<1
    A=ru(2*q/(1+rl(1-q)));Y=2*A+ru(4*A*A+e-L);B=ru(var+(e-L)**2)+abs(L)*A
    X=min(((ru(68*A)+ru(68*A+4*B))/2)**2,B+ru(F(68))*Y)
    return L,U,A,Y,X

def run(path,beta):
    a=json.loads(Path(path).read_text());z=F(a['zeta']);r.r3.configure(z);assert a['parity']==1
    f={tuple(k):F(c) for k,c in zip(a['exponents'],a['coefficients']) if c};den=h.I(r.oldmul(r.pmul(f,f),h.dict_poly(h.w)))
    trial,contact=araki(f,den,z);assert contact==(F(0),F(0)) and trial[0]>=0
    L,U,A,Y,X=transfer(a,beta);d2=F(8,15)*Y*X;d=ru(d2)
    bounds=(max(F(0),rl(trial[0])-d)**2,(ru(trial[1])+d)**2)
    err=2*ru(trial[1])*d+d2
    ans={'source':path,'beta':str(beta),'energy_interval':outward(L,U),'L2_distance_upper':str(h.ceil12(A)),'form_distance_upper':str(h.ceil12(Y)),'T_graph_distance_upper':str(h.ceil12(X)),'AS_trial_interval':outward(*trial),'weighted_distance_upper':str(h.ceil12(d)),'AS_interval':outward(*bounds),'AS_error_upper':str(h.ceil12(err))}
    print(ans,flush=True);return ans
if __name__=='__main__':
    import sys
    beta=F(next(q['beta'] for q in json.loads(Path('sector_r06_results.json').read_text()) if q['parity']==1));p=sys.argv[1] if len(sys.argv)>1 else 'he_r04_26_1_finite.json';out=run(p,beta);Path('odd_rellich_r06_'+Path(p).stem+'.json').write_text(json.dumps(out,indent=2)+'\n')
