#!/usr/bin/env python3
"""Nuclear trace-subtracted vector-force tail and combined Bethe-logarithm enclosure."""
import json,math
from pathlib import Path
from fractions import Fraction as F
import helium_r04 as r
import hylleraas_cert as h
from gaussian_helium import PI
from observables_r03 import log_interval,ru,rl,outward
from functools import lru_cache
from response_r05 import m,plus,diff,s,u,t,r1,r2,r12,w,r2u,deriv

@lru_cache(None)
def log(x):return log_interval(x)

def lap1(f,z):
    a,b,c=deriv(f,z);aa,_,ac=deriv(a,z);cc=diff(c,1)
    return plus((m(w,plus((aa,1),(cc,1))),1),(m(r2u,a),2),(m(r12,c),2),(m(m(r2,plus((m(s,t),1),(m(u,u),1))),ac),1))

def run():
    # Independent tighter derivative bound from an already certified degree-22 trial.
    obs0=next(x for x in json.loads(Path('observables_r04_results.json').read_text()) if x['file']=='he_r04_22_1_finite.json')
    rec=json.loads(Path(obs0['file']).read_text());z=F(rec['zeta']);r.r3.configure(z)
    f={tuple(k):F(v) for k,v in zip(rec['exponents'],rec['coefficients']) if v}
    den=h.I(m(r.pmul(f,f),w));lap=ru(h.norm_h2(lap1(f,z))[1]/den)
    # Reconstruct exact graph-distance bound, not rounded floating JSON field.
    M=F(rec['mass']);e=F(rec['rayleigh']);L=F(rec['lower']);U=F(rec['upper']);beta=F(rec['beta']);v=F(rec['variance_upper']);q=min(v/(beta-e)**2,(e-L)/(beta-U));A=ru(2*q/(1+rl(1-q)));Y=2*A+ru(4*A*A+e-L);B=ru(v+(e-L)**2)+abs(L)*A
    X=min(((ru(68*A)+ru(68*A+4*B))/2)**2,B+ru(F(68))*Y)
    deriv_bound=lap+2*X
    print('lap1 trial',float(lap),'exact state upper',float(deriv_bound),flush=True)
    obs=json.loads(Path('observables_r05_results.json').read_text())[0];rr=json.loads(Path('response_r05_results.json').read_text());new=json.loads(Path(obs['file']).read_text())
    Dlo,Dhi=map(F,obs['D_exact']);mlo,mhi=map(F,obs['current_norm_squared']);mi=F(obs['TRK_inverse_moment']);CN=F(obs['contact_nuclear_exact'][1]);UN=F(obs['nuclear_trace_upper']);L,U=map(F,(new['lower'],new['upper']));K0=F(rr['grid_K']);intlo=F(rr['integrated_G_interval'][0]);bestlo=max(F(rr['new_bethe_interval'][0]),F(obs['bethe_log_exact'][0]));besthi=min(F(rr['new_bethe_interval'][1]),F(obs['bethe_log_exact'][1]));best=None
    # Search a finite grid, use certified rational log and radical enclosures for every candidate.
    for ap in [F(1,4),F(3,8),F(7,16),F(15,32),F(31,64)]:
        for j in range(9,19):
            for fac in [F(1),F(5,4),F(3,2),F(7,4)]:
                K=2**j*fac;b=1-(2/(F(1,2)-ap)+U)/K
                if b<=0:continue
                C=16*PI[1]**3*UN**2/rl(ap*b)
                A0=4*ru(4*PI[1]*CN/rl(ap*b));B0=16*deriv_bound/rl(b)
                oldtail=2*C/rl(K);newtail=2*A0*A0/rl(K)+F(8,3)*A0*B0/(rl(K)*rl(rl(K)))+B0*B0/K
                tail=min(oldtail,newtail)
                high=mlo*mlo/mi*(log(1+K*mi/mlo)[0]-log(1+K0*mi/mlo)[1]);low=intlo+high
                hi=log(2*K)[1]-low/Dhi+tail/Dlo
                if hi<besthi:besthi=hi;best={'a':str(ap),'K':str(K),'scalar_tail_upper':str(h.ceil12(oldtail)),'trace_subtracted_tail_upper':str(h.ceil12(newtail)),'integral_G_lower':str(h.floor12(low))}
    result={'laplacian_trial_norm_upper':str(h.ceil12(lap)),'laplacian_true_norm_upper':str(h.ceil12(deriv_bound)),'bethe_interval':outward(bestlo,besthi),'best_parameters':best}
    print(result,flush=True);Path('vector_tail_r05_results.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
