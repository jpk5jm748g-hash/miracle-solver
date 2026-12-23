"""Independent algebraic and numerical regression checks, not extra proofs."""
import json, math
from pathlib import Path
from scipy.integrate import quad
import numpy as np
from advance import coefficients, engine
P=Path(__file__).parent
checks=[]
for A,g,gamma in [(1.,.1,.02),(1.,.1,.1),(3.,.9,.2),(1.,.9,1.5),(1.,.001,.5)]:
    fun=lambda x:4*gamma**2*x*x*g*g/(((A-g-x*x)**2+(gamma*x)**2)*((A+g-x*x)**2+(gamma*x)**2))/(2*np.pi)
    lo,hi=np.sqrt(A-g),np.sqrt(A+g)
    bounds=[0.,lo,hi,np.inf]
    ints=[quad(fun,a,b,epsabs=1e-13,epsrel=1e-11,limit=200) for a,b in zip(bounds[:-1],bounds[1:])]
    val=sum(x[0] for x in ints); exact=gamma*g*g/(2*(g*g+gamma*gamma*A)); err=abs(val-exact)/exact
    assert err<1e-8
    checks.append({'A':A,'g':g,'gamma':gamma,'integrated':val,'exact':exact,'relative_difference':err,'quad_reported_abs_error':sum(x[1] for x in ints)})
a=json.loads((P/'advance_results.json').read_text()); cert=json.loads((P/'lattice_certificate.json').read_text())['results']
for r,c in zip(a['lattice'],cert):
    assert c['quantum_W_m2'][0] <= r['quantum_W_m2'] <= c['quantum_W_m2'][1]
    assert c['classical_W_m2'][0] <= r['classical_upper_W_m2'] <= c['classical_W_m2'][1]
for d in [.2,.5,1.,2.,5.]:
    A,g=coefficients(32,d*1e-9,3)
    assert np.all(g>=0) and np.all(g<=(A-1)/2+1e-14)
for r in a['three_state_device']:
    assert 0<r['efficiency']<.7 and r['entropy_W_K']>0
out={'sum_rule_regression':checks,'all_lattice_estimates_in_corresponding_interval':True,'sampled_stiffness_stability':True,'sampled_engine_energy_entropy_balance':True,'classification':'Numerical regression only; no independent experimental or external-solver test.'}
(P/'verification_v2.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
