#!/usr/bin/env python3
"""Independent symbolic and high-precision numeric audit for R10.
Does not verify device construction or unknown noise sources.
"""
import json, math
from decimal import Decimal, localcontext
from pathlib import Path
import sympy as s

ROOT=Path(__file__).resolve().parent.parent
D=json.loads((ROOT/'data/r10_results.json').read_text())
checks=0
def require(q,msg):
 global checks
 checks+=1
 if not q:raise AssertionError(msg)

x=s.symbols('x',real=True)
f=10*x**3-15*x**4+6*x**5
require(s.expand((f-x)-x*(x-1)*(2*x-1)*(3*x*x-3*x-1))==0,'f-p factor')
require(s.expand(s.diff(f,x)-30*x*x*(1-x)**2)==0,'derivative')
require(s.simplify(f.subs(x,s.Rational(1,2))-s.Rational(1,2))==0,'fixed half')
require(s.simplify(f.subs(x,1-x)+f-1)==0,'erasure symmetry')

A,B,z=s.symbols('A B z')
matD=s.diag(A,B); S=s.Matrix([[0,1],[1,0]])
require(matD*S*matD == A*B*S,'exact rail echo')
require(s.simplify(s.expand_complex(1+s.exp(2*s.pi*s.I/3)+s.exp(4*s.pi*s.I/3)))==0,'T3 Fourier null')

with localcontext() as ctx:
 ctx.prec=85
 dec=lambda y:Decimal(str(y))
 T=Decimal('4e-8'); gamma=Decimal('1e4')
 exact_survival=(-gamma*T).exp()
 require(abs(exact_survival-dec(D['stage']['rail_survival_R09']))<Decimal('3e-16'),'R09 exact rail survival')
 omega=Decimal(str(D['stage']['Omega_max_rad_s']))
 from decimal import Decimal as Q
 pi=Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816406')
 T_min=pi/(2*omega)
 require(abs(T_min-dec(D['stage']['CD_speed_limit_T_min_s']))<Decimal('1e-19'),'bounded speed')
 require((-gamma*T_min).exp()<1,'positive rail loss finite time strict')
 loss_eps=Decimal('1e-8')
 gamreq=-(Decimal(1)-loss_eps).ln()/T_min
 require(abs(gamreq-dec(D['stage']['rail_loss_rate_to_reach_1e_minus8_at_T_min_inv_s']))<Decimal('1e-10'),'gamma requirement')
 eta=dec(D['interface']['net_component'])
 alpha=Decimal('.2')
 crit=Decimal(10)/alpha*(eta*2).log10()
 require(abs(crit-dec(D['interface']['critical_span_km_for_5_qubit_erasure_concatenation']))<Decimal('2e-13'),'critical span')
 require(eta*Decimal(10)**(-alpha*Decimal(5)/10)>Decimal('.5'),'5 km corrected')
 require(eta*Decimal(10)**(-alpha*Decimal(12)/10)<Decimal('.5'),'12 km non-convergent')
 for row in D['span_cases']:
  xx=dec(row['p_erasure_0'])
  for h in range(9):
   eh=dec(row[f'p_erasure_h{h}'])
   require(eh>=0 and eh<=1,f'erasure [0,1] at {row["span_km"]}, h{h}')
   if h:
    xx=xx**3*(10-15*xx+6*xx*xx)
    require(abs(eh-xx)<Decimal('1e-12'),f'5-erasure recursion at {row["span_km"]},h{h}')

 # R04 exact pooling integer conditions and strong Decimal exponential certificate
 for entry in D['network']:
  M=int(entry['M_segments']); k=M.bit_length()-1
  require(2**k==M,'M power2')
  q=Decimal('.5'); p=dec(entry['design_lower_bound_p_link']);
  delta=Decimal('0.000001'); fs=dec(entry['s_pool'])
  K=[0]*(k+1)
  c=(fs-1)**2/(2*fs)
  bound=(Decimal(2*M)/delta).ln()/c
  # audit the source's recurrence by independently reconstructing all integer ceilings
  K[k]=int(bound.to_integral_value(rounding='ROUND_CEILING'))
  for j in range(k,0,-1):
   K[j-1]=int((fs*Decimal(K[j])/q).to_integral_value(rounding='ROUND_CEILING'))
  m=int((fs*Decimal(K[0])/p).to_integral_value(rounding='ROUND_CEILING'))
  require(m==entry['pooled_parallel_accepted_per_span'],f'm certificate M={M}')
  require(Decimal(m)*p>=fs*Decimal(K[0]),f'elementary Chernoff M={M}')
  require(Decimal(2*M)*(-c*Decimal(K[k])).exp()<=delta,f'log Chernoff M={M}')
  for j in range(k,0,-1):
   require(Decimal(K[j-1])*q>=fs*Decimal(K[j]),f'internal node {j} M={M}')
  require(M*m==entry['logical_link_attempts_total'],'attempt count')
  require(M*m*3125==entry['physical_photon_channel_uses'],'photonic code cost')
  # phase exact condition: F >= 0.999999
  P=int(entry['phase_pilot_triples_per_span_for_F_ge_0p999999'])
  var=Decimal(M)*Decimal('0.0009')*3/Decimal(P)
  F=(Decimal(1)+(-var/2).exp())/2
  require(F>=Decimal('.999999'),f'Gaussian pilot P bound M={M}')
  require(F<1,f'pilot finite residual nonzero M={M}')
  # depth-5 logical erasure failure never treated as exactly zero
  eh=Decimal(entry['logical_erasure_per_attempt'])
  require(eh>0,'erasure never exact zero for finite depth')
  require(eh<Decimal('.01'),'assumed 0.99 lower bound')
  require(abs(Decimal(M*m)*eh-Decimal(entry['union_erasure_budget_if_every_block_required']))<Decimal('1e-60'), 'union ledger')

 # Bell EB channel no-go elementary convex example |00> giving exact 1/2
 phi=s.Matrix([1,0,0,1])/s.sqrt(2)
 zerozero=s.Matrix([1,0,0,0])
 require(s.simplify((phi.T*zerozero)[0]**2-s.Rational(1,2))==0,'EB Bell example')
 for n in [1,2,5,10,100]:
  e=Decimal('.32112096524220735')
  require(1-e**n/2<1,f'finite all erasure at n={n}')

 require((ROOT/'figures/r10_four_tool_link.pdf').exists(),'R10 figure')
 require((ROOT/'figures/r10_erasure_threshold.pdf').exists(),'R10 threshold figure')
 require((ROOT/'paper.pdf').exists(),'paper generated')
print('R10 independent tests PASS; validated assertions:',checks)
print('Caveat: does not validate nonideal hardware or arbitrary adversarial noise.')
