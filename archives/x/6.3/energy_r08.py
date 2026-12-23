#!/usr/bin/env python3
"""Repeat degree-32 proposal at 90 decimal digits of coefficient freezing.
Floating quadrature is a proposal only. Existing trial files remain unchanged.
"""
import inspect,json,time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import helium_r04 as r
from observables_r03 import outward
src=inspect.getsource(r.propose).replace('norms=np.linalg.norm(A,axis=0)','norms=np.sqrt(np.einsum("ij,ij->j",A,A,optimize=False))').replace('10**42','10**90')
assert '10**90' in src
exec(src,r.__dict__)
def run():
    t=time.monotonic();M=F('7294.29954171');z=F(1);beta=-F(2071,1000);p=Path('energy_r08_trial.json')
    if p.exists():
        a=json.loads(p.read_text())
    else:
        ex,co,n,obj,cond=r.propose(32,1,z,M,-2.174930190)
        a={'degree':32,'parity':1,'zeta':str(z),'mass':str(M),'beta':str(beta),'basis_size':n,'objective':obj,'overlap_condition':cond,'exponents':ex,'coefficients':co,'freeze_decimal_digits':90}
        p.write_text(json.dumps(a));print('proposal saved',n,obj,time.monotonic()-t,flush=True)
    e,v,L=r.certify(a['exponents'],a['coefficients'],M,z,beta)
    a.update(rayleigh=str(e),variance_upper=str(v),variance_decimal=float(v),lower=outward(L,e)[0],upper=outward(L,e)[1]);p.write_text(json.dumps(a,indent=2)+'\n')
    print('CERTIFIED',outward(L,e),float(v),time.monotonic()-t,flush=True)
if __name__=='__main__':run()
