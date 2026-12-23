"""R06: exact rational and outward interval certificates. No sampling or specialized solver.
Run from any directory; mpmath interval arithmetic verifies declared constants.
"""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
from mpmath import iv
import json, platform, sys, mpmath
iv.dps=100
I=iv.mpf
root=Path(__file__).resolve().parents[1]
def fiv(f):
 f=F(f);return I(f.numerator)/I(f.denominator)
def hi(x):return x.b
def lo(x):return x.a
def enc(x):return str(x)
def dec(x):return float(x.mid)
def pd(a,b,c):
 # Symmetric matrix [[a,b],[b,c]], exact rational Sylvester tests.
 a,b,c=map(F,(a,b,c));d=a*c-b*b
 assert a>0 and d>0
 return {'a':str(a),'b':str(b),'c':str(c),'det':str(d)}
# Certified Gaussian CDF at exact positive decimal arguments (including small interval inputs).
# The Taylor integral alternating tail is decreasing after n >= ceil(x^2/2).
# Explicit interval remainder bounds; no special-function implementation trusted.
def cdf_point(x):
 x=I(x); assert x.a==x.b
 if x.b<0:return 1-cdf_point(-x)
 assert x.b<=I(10)
 N=250; term=x; s=term
 for n in range(1,N+1):
  term=term*(-x*x/2)/n*(2*n-1)/(2*n+1);s+=term
 nxt=abs(term*x*x/2/(N+1)*(2*N+1)/(2*N+3))
 return I('.5')+(s+I([-1,1])*nxt.b)/iv.sqrt(2*iv.pi)
def cdf(x):
 x=I(x);return I([cdf_point(x.a).a,cdf_point(x.b).b])
# Upper endpoints for quantile, verified by interval CDF and strict comparisons.
def qbracket(q,l,u):
 q=I(q);l=I(l);u=I(u)
 assert cdf(l).b<q.a and cdf(u).a>q.b
 return I([l.a,u.b])
a=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2');Ic=I('.0001');beta=I('.5');theta=kb*T/(a*Ic)
K=I('.092825');qq=qbracket('.000812','-3.15156143','-3.15156142');qq2=qbracket('.000141','-3.63129740','-3.63129739');
p=cdf(qq+iv.sqrt(K));p2=cdf(qq2+iv.sqrt(K));assert p.b<I('.002208').a and p2.b<I('.000440').a
# Smooth initial translation, fixed 2 normalized units, exact integrated polynomial norms.
S=I(2);L=I('2.2');
Ax=iv.sqrt(3/S**3+I('1.2')/S)+L*iv.sqrt(13*S/35)
Av=iv.sqrt(1/S+2*S/15-I('.5'))+L*iv.sqrt(S**3/105)
shift=iv.sqrt((Ax**2+Av**2/beta)/(2*theta));assert shift.b<I('55.464').a
rob=[]
for r,delta,limit in [('0','0','.002208'),('.005','0','.005092'),('.005','.005','.013133'),('.01','0','.010947')]:
 z=qq+iv.sqrt(K)+I(r)*shift+I(delta)*iv.sqrt(17/(2*theta)); val=cdf(z);assert val.b<I(limit).a
 rob.append({'initial_weighted_radius':r,'normalized_additive_L2_force_sup':delta,'upper':enc(val),'certified_decimal_upper':limit})
# Idle reset from the strict low-energy sublevel, original 100 uA one-port line.
b=I('.55');p0=iv.atan2(b,iv.sqrt(1-b*b));D=I(1);m=iv.sin(p0+D)-b;bar=iv.cos(p0)-iv.cos(p0+D)-b*D
assert m.a>I('.449').b and bar.a>I('.296').b and (iv.cos(p0)/2).a>I('.296').b
# x,v coordinates; W=E+.05*x*v+.05*x^2. Wlo=[[.346,.025],[.025,.25]]
certs={'W_ge_.338Q':pd('.008','.025','.081'), 'W_le_1.22E':pd('.01512','-.025','.055'), 'drift_minus_.015W':pd('.02065','-.070375','.24625')}
# Verify rational coefficients generated from theorem rather than merely hardcoded determinant.
u,g,Beta,ell,c,L0,H0=map(F,('.296','.1','.5','.7','.015','.338','1.22'))
wlo=(u+g/2,g*Beta/2,Beta/2);wup=(F('1.1')+g/2,g*Beta/2,Beta/2)
assert certs['W_ge_.338Q']==pd(wlo[0]-L0,wlo[1],wlo[2]-L0*Beta)
assert certs['W_le_1.22E']==pd(H0*u-wlo[0],-wlo[1],H0*Beta/2-wlo[2])
assert certs['drift_minus_.015W']==pd(g*F('.449')-ell*g*g-c*wup[0],-ell*g-c*wup[1],1-g*Beta-ell-c*wup[2])
E0=I('.03');h=I(5);r=I('.68');l=I('.7');cc=I('.015');d=iv.exp(-cc*h)
pexit=iv.exp((E0-I('.296'))/theta+6*h)
pret=iv.exp(l*(-I('.338')*r*r+d*I('1.22')*E0)/theta+(6*l/cc)*(1-d)); total=pexit+pret
assert total.b<I('4.776e-13').a
rate=(Ic*I(5)/a)/(17+h)
# Binary path testing: current squared action required for average error <=1e-12.
z=qbracket('1e-12','-7.03448383','-7.03448382');action=8*theta*z*z;assert action.a>I('.697').b
# Dimensionless u(s), and physical integral of squared current in A^2*s.
physical_action=Ic*Ic*a/(Ic*I(5))*action
# Quantum meter: R04 half-flux x_* interval, clipped pointer d=1.5 rad.
x=I(['1.89549426703','1.89549426704']);Dq=I('1.5');u_min=x*x/4+iv.cos(x);gap=Dq*Dq/4+iv.cos(Dq)-u_min
assert gap.a>I('.05403').b
sigma=I('.2');read=cdf(-Dq/sigma);assert read.b<I('3.191e-14').a
hbar=I('6.62607015e-34')/(2*iv.pi);icq=I('.002');Rq=I('.025');C=beta*a/(icq*Rq**2);M=C*a*a
heat=hbar*hbar/(8*M*sigma*sigma);occ=I('.001')/gap;heatbound=heat*occ
assert occ.b<I('.01851').a and heatbound.b<I('4.512e-29').a
# Exact rational binomial dominance and system reliability scenario.
p0r=F('.002208');cells=1637;eps=F('1e-12');rows=[]
for n in range(1,22,2):
 maj=sum(F(comb(n,j))*p0r**j*(1-p0r)**(n-j) for j in range(n//2+1,n+1))
 agg=cells*maj
 lanes=F(30)//(F('.1024')*n);rateG=20*lanes
 rows.append({'copies':n,'exact_majority':str(maj),'majority':float(maj),'cell_union':float(agg),'exact_cell_union':str(agg),'max_lanes_area_scenario':lanes,'max_Gops_s_area_scenario':rateG,'fits_full_1e-12':agg<=eps,'fits_half_1e-12':agg<=eps/2})
assert min(x['copies'] for x in rows if x['fits_full_1e-12'])==13
assert min(x['copies'] for x in rows if x['fits_half_1e-12'])==15
assert all(x['max_Gops_s_area_scenario']<500 for x in rows if x['fits_full_1e-12'])
# For larger odd n area monotonic, n>=13 excluded at required throughput.
voter_budget=eps/(4*cells);cm_budget=eps/4
out={'scope':'Mathematical model certificates; no fabrication, new external execution, or hardware BER claim', 'environment':{'python':sys.version,'mpmath':mpmath.__version__,'platform':platform.platform()}, 'path_transfer':{'K_upper':enc(K),'q_quantile_bracket':enc(qq),'exact_Gaussian_upper_enclosure':enc(p),'external_grid_scenario_upper':enc(p2),'shift_sqrt_action_per_radius':enc(shift),'robust_scenarios':rob,'statistical_scope':'R05 iid-word/arithmetic confidence assumption remains; K deterministic'},'idle_reset':{'m':enc(m),'boundary_potential':enc(bar),'matrix_certificates':certs,'entry_energy_max_EJ':'.03','exit_probability_upper':enc(pexit),'return_probability_upper':enc(pret),'total_upper':enc(total),'return_radius':'.68','idle_duration':5,'cycle_rate_upper_if_17plus5_Hz':enc(rate),'scope':'uniform conditional idle contract only, strict entry not certified by R05 terminal test'},'binary_discrimination':{'required_dimensionless_current_squared_action':enc(action),'required_physical_A2s':enc(physical_action),'scope':'equal-prior complete-path decision; not energy dissipated'},'quantum_meter':{'plateau_rad':'1.5','sigma_rad':'.2','wrong_read_tail_plateau':enc(read),'central_gap_EJ':enc(gap),'excess_energy_example_EJ':'.001','central_occupancy_upper':enc(occ),'linear_meter_added_J':enc(heat),'clipped_meter_added_J_upper':enc(heatbound),'scope':'ideal instantaneous quantum pointer; wrong-well occupation and subsequent dynamics separately required'},'architecture':{'conditional_p':str(p0r),'cells':cells,'minimum_copies_full_budget':13,'minimum_copies_half_budget':15,'voter_per_cell_quarter_budget':str(voter_budget),'common_mode_quarter_budget':str(cm_budget),'rows':rows,'scope':'ideal voter binomial domination; uniform conditional replica p hypothetical, not certified physical JTL; replicated full-lane area proxy and fmax from R02'},}
(root/'data/r06_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS: R06 rational matrix, interval Gaussian, reset, meter, and replication certificates')
print('Gaussian upper',dec(p),'idle bound',dec(total),'meter heat upper',dec(heatbound),'required action',dec(action),'clock scenario Hz',dec(rate))
