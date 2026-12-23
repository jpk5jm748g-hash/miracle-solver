#!/usr/bin/env python3
"""Repropagate sharper S-sector lower gap and continuum residuals to trace, current,
Araki-Sucher bounds. All accepted endpoints use rational or enclosed roots.
"""
import json,sys
from pathlib import Path
from fractions import Fraction as F
import helium_r04 as r
import hylleraas_cert as h
from observables_r03 import ru,rl,araki,outward
from observables_r04 import trace,contacts
from gaussian_helium import PI
from odd_rellich_r06 import transfer

def run(path,beta):
    a=json.loads(Path(path).read_text());M=F(a['mass']);z=F(a['zeta']);r.r3.configure(z);assert a['parity']==1
    f={tuple(k):F(c) for k,c in zip(a['exponents'],a['coefficients']) if c};den=h.I(r.oldmul(r.pmul(f,f),h.dict_poly(h.w)))
    L,U,A,Y,X=transfer(a,beta)
    Pnum=r.plus((r.hnum_dict(f,z,F(1)),2),(r.hnum_dict(f,z,None),-2));P2=h.I(r.pmul(f,Pnum))/den;assert P2>0
    # trace inequality ||f(0,.)||² <= ||Delta f|| ||grad f|| / (2*pi).
    traceerr=trace(A,2*X,ru(F(2))*Y);CN0=contacts(f,den,z)
    CN=(max(F(0),rl(CN0[0])-traceerr)**2,(ru(CN0[1])+traceerr)**2)
    m=(max(F(0),rl(P2)-2*Y)**2,(ru(P2)+2*Y)**2)
    D=(8*PI[0]*CN[0],8*PI[1]*CN[1])
    AS,cEE=araki(f,den,z);assert cEE==(F(0),F(0)) and AS[0]>=0
    d2=F(8,15)*Y*X;d=ru(d2);AStrue=(max(F(0),rl(AS[0])-d)**2,(ru(AS[1])+d)**2);err=2*ru(AS[1])*d+d2
    # The older uniform trace and tail constants bound the SAME exact state.
    old=json.loads(Path('observables_r05_results.json').read_text())[0]
    def intersect(x,y):
        a,b=max(x[0],F(y[0])),min(x[1],F(y[1]));assert a<=b;return outward(a,b)
    ans={'source':path,'beta':str(beta),'energy_interval':outward(L,U),'L2_distance_upper':str(h.ceil12(A)),'form_distance_upper':str(h.ceil12(Y)),'T_graph_distance_upper':str(h.ceil12(X)),'contact_nuclear_trial':outward(*CN0),'contact_nuclear_exact':intersect(CN,old['contact_nuclear_exact']),'contact_pair_exact':['0','0'],'current_norm_squared':intersect(m,old['current_norm_squared']),'D_exact':intersect(D,old['D_exact']),'AS_trial_interval':outward(*AS),'AS_exact':intersect(AStrue,old['AS_exact']),'AS_error_upper':str(h.ceil12(err)),'dipole_gap_lower':str(-F(43,20)-U),'TRK_inverse_moment':old['TRK_inverse_moment'],'nuclear_trace_upper':old['nuclear_trace_upper']}
    print(ans,flush=True);return ans
if __name__=='__main__':
    p='he_r04_30_1_finite.json';beta=F(next(q['beta'] for q in json.loads(Path('sector_r06_results.json').read_text()) if q['parity']==1));ans=run(p,beta);Path('observables_r06_results.json').write_text(json.dumps(ans,indent=2)+'\n')
