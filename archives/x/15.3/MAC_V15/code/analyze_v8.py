"""V8 postprocessing of retrieved Deepnote outputs and conditional model checks.
This script does not run quantum chemistry or claim experimental chemistry data.
"""
from pathlib import Path
import csv, json, math, hashlib, random
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[1]
rec=json.loads((ROOT/'results/deepnote_recovered_v8.json').read_text())
for fn,key in [('deepnote_path_v7.py','path_source_sha256'),('deepnote_excitation_v7.py','excitation_source_sha256')]:
    assert hashlib.sha256((ROOT/'code'/fn).read_bytes()).hexdigest()==rec[key]
EH=2625.4996394799
scan=[dict(r_A=r,gas_kJmol=(eg-rec['scan'][0][1])*EH,continuum_kJmol=(es-rec['scan'][0][2])*EH,gas_S2=sg,continuum_S2=ss) for r,eg,es,sg,ss in rec['scan']]
with (ROOT/'results/rigid_scan_v8.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(scan[0]));w.writeheader();w.writerows(scan)
# Morgan & Kobayashi (1994), Eq.6 and Table 4; all temperatures in K, p in kPa.
def vapor(T):
    tr=T/618.86;x=1-tr
    return 2119.6*math.exp((-8.4291*x+2.0672*x**1.5-3.8215*x**2.5-4.8457*x**5)/tr)
T=341.15
p=vapor(T)
# Conditional bracket assuming published maximum instrument uncertainties and monotone pure-fluid saturation curve.
lo=1.509-(0.0015*1.509+0.0048)
hi=4.050+(0.0015*4.050+0.0048)
assert 333.083+0.03<T<353.088-0.03 and lo<p<hi
# A different pressure scale is not a cavitation threshold. No collapse simulation is implied.
# Measured same-temperature liquid properties (333.15 K, 0.1 MPa), ACS SI table.
rho,c=699.31,1099.6
K=rho*c*c;imp=rho*c
# Exact-rational finite-step ledger regression, not the continuous-time proof.
rng=random.Random(20261128)
# Rates are illustrative units of inverse time; independent rectangular uncertainty.
D=(F(2),F(4)); C=(F(1,4),F(1,2)); E=(F(1),F(2)); A=(F(1),F(3)); L=(F(1,2),F(1))
def yield_inf(d,c,e,a,l): return d/(d+c+e*l/(a+l))
Ylo=yield_inf(D[0],C[1],E[1],A[0],L[1]);Yhi=yield_inf(D[1],C[0],E[0],A[1],L[0]);
assert 0<Ylo<=Yhi<1
# test all 32 rate-box vertices and exact arbitrary discrete control trajectories.
import itertools
for d,c,e,a,l in itertools.product(D,C,E,A,L): assert Ylo<=yield_inf(d,c,e,a,l)<=Yhi
for case in range(64):
    cage,free,y,lc,lf=F(1),F(0),F(0),F(0),F(0)
    for step in range(64):
        d,c,e,a,l=[x[0]+F(rng.randrange(9),8)*(x[1]-x[0]) for x in (D,C,E,A,L)]
        dt=F(1,16)
        jd,jc,je,ja,jl=[dt*z for z in (d*cage,c*cage,e*cage,a*free,l*free)]
        cage+=-jd-jc-je+ja;free+=je-ja-jl;y+=jd;lc+=jc;lf+=jl
        assert min(cage,free,y,lc,lf)>=0 and cage+free+y+lc+lf==1
        assert Ylo*(1-cage-free)<=y<=Yhi*(1-cage)
# Exact rational enclosure for exp(-x) at nonnegative rational x.
def expneg(x,N=80):
    assert x>=0 and x<F(N+2)
    s=t=F(1)
    for i in range(1,N+1): t=t*x/i;s+=t
    tnext=t*x/(N+1);tail=tnext/(1-x/F(N+2))
    return F(1,s+tail),F(1,s)
# Additive generator with independent positive rate contributions: mixed yield is strictly negative.
l,u=expneg(F(1));l0,u0=expneg(F(1,2));
# Y=1-exp[-(1/2+b+a)], b,a from 0 to 1. Delta=-e^-1/2 (1-e^-1)^2.
neglo=-u0*(1-l)**2;neghi=-l0*(1-u)**2;assert neghi<0
# Sequential independently gated stages: only both controls on reach product; 1-2/e at T=1.
poslo=1-2*u;poshi=1-2*l;assert poslo>0
out={'scope':'postprocessing; no new external chemistry or experiment',
 'scan':scan,'max_sampled_gas_kJmol':max(s['gas_kJmol'] for s in scan),'max_sampled_continuum_kJmol':max(s['continuum_kJmol'] for s in scan),
 'max_abs_scan_S2_minus_doublet':max(abs(s[k]-0.75) for s in scan for k in ('gas_S2','continuum_S2')),
 'endpoint_relaxation_vs_v6_kJmol':(rec['optimized_endpoint']['energy_hartree']-(-270.5985209793199))*EH,
 'endpoint_relaxation_caveat':'V6 not density-fitted; not a pure geometry effect',
 'lowest_vertical_singlet_triplet_gap_eV':rec['singlet_eV'][0]-rec['triplet_eV'][0],
 'photon_313nm_eV':1239.8419843320026/313,
 'vapor_fit_341_15_K_kPa':p,'vapor_fit_neighbors_kPa':[vapor(333.083),vapor(353.088)],
 'vapor_conditional_monotonic_bracket_kPa':[lo,hi],
 'sound_measurement_333_15_K':{'density_kg_m3':rho,'sound_speed_m_s':1099.6,'adiabatic_bulk_modulus_Pa':K,'acoustic_impedance_kg_m2_s':imp},
 'robust_example_exact_interval':[str(Ylo),str(Yhi)],'robust_example_decimal_interval':[float(Ylo),float(Yhi)],'exact_vertex_tests':32,'exact_discrete_steps':64*64,
 'negative_mixed_response_interval':[float(neglo),float(neghi)],'positive_mixed_response_interval':[float(poslo),float(poshi)],
 'negative_mixed_response_exact_bounds':[str(neglo),str(neghi)],'positive_mixed_response_exact_bounds':[str(poslo),str(poshi)],
 'exp_arithmetic':'exact rational series with geometric tail; displayed floating conversions are not outward rounded'}
(ROOT/'results/analysis_v8.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
