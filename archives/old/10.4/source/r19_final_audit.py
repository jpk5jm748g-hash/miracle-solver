#!/usr/bin/env python3
"""R19: analyzer-exact double-location census + measured-input readiness checks.

Author: Mr.K. No hardware measurements generated; all material explicitly scoped.
Reproduces finite Pauli combinatorics using exact rational arithmetic.
"""
from __future__ import annotations
import csv,itertools,json,math
from collections import Counter,defaultdict
from fractions import Fraction as F
from decimal import Decimal,localcontext
from pathlib import Path
from statistics import NormalDist

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'; FIG=ROOT/'figures'
DATA.mkdir(exist_ok=True);FIG.mkdir(exist_ok=True)
STAB=('XZZXI','IXZZX','XIXZZ','ZXIXZ')

def syndrome(bits):
    out=[]
    for g in STAB:
        s=0
        for e,op in zip(bits,g):
            if op=='X':s^=bool(e&1)
            if op=='Z':s^=bool(e&2)
            if op=='Y':s^=bool(e&1)^bool(e&2)
        out.append(int(s))
    return tuple(out)

def logical(bits):
    return (sum(bool(x&1) for x in bits)%2,sum(bool(x&2) for x in bits)%2)

SINGLE={}
for i in range(5):
    for err in (1,2,3):
        bits=[0]*5;bits[i]=err
        s=syndrome(bits)
        assert s!=(0,)*4 and s not in SINGLE
        SINGLE[s]=(i,err)
assert len(SINGLE)==15

def decode_error(bits):
    bits=list(bits)
    s=syndrome(bits)
    if s in SINGLE:
        i,err=SINGLE[s];bits[i]^=err
    return logical(bits)

site=[]
for pair in range(5):
    cnot=[(a+b,int(a in 'ZY')+2*int(b in 'XY')) for a,b in itertools.product('IXYZ',repeat=2) if a+b!='II']
    had=[(a,int(a in 'XY')) for a in 'XYZ']
    site.extend([
        dict(pair=pair,kind='CX',name=f'CX_{pair+1}',labels=cnot),
        dict(pair=pair,kind='H',name=f'H_{pair+1}',labels=had),
        dict(pair=pair,kind='MEAS_A',name=f'MA_{pair+1}',labels=[('flip_A',1)]),
        dict(pair=pair,kind='MEAS_B',name=f'MB_{pair+1}',labels=[('flip_B',2)])])
assert len(site)==20

pair_rows=[];malignant_total=0;raw_labels_total=0;malignant_detector_sitepairs=0
for ia,ib in itertools.combinations(range(20),2):
    a,b=site[ia],site[ib]; bad=0;n=0
    for _,ea in a['labels']:
        for _,eb in b['labels']:
            bits=[0]*5;bits[a['pair']]^=ea;bits[b['pair']]^=eb
            logicalbad=decode_error(bits)!=(0,0)
            assert logicalbad==((a['pair']!=b['pair']) and bool(ea) and bool(eb))
            bad+=int(logicalbad);n+=1
    malignant_total+=bad;raw_labels_total+=n
    if a['kind'].startswith('MEAS_') and b['kind'].startswith('MEAS_') and a['pair']!=b['pair']:
        assert bad==n==1
        malignant_detector_sitepairs+=1
    pair_rows.append(dict(first_site=a['name'],second_site=b['name'],pair_relation='different' if a['pair']!=b['pair'] else 'same',fault_label_pairs=n,malignant_label_pairs=bad,malignant_probability_given_both_failed=f'{F(bad,n)}'))
assert len(pair_rows)==190 and malignant_detector_sitepairs==40
assert malignant_total==10*16**2==2560

def pmul(a,b):
    ret=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:ret[i+j]+=x*y
    return ret

def padd(a,b):
    out=[F(0)]*max(len(a),len(b))
    for i,x in enumerate(a):out[i]+=x
    for i,x in enumerate(b):out[i]+=x
    return out

# One physical pair: 4 independent faulty locations, exact Pauli label distributions.
dist={0:[F(1)],1:[F(0)],2:[F(0)],3:[F(0)]}
for s in site[:4]:
    counts=Counter(err for _,err in s['labels'])
    probs={err:[F(int(err==0)), F(counts[err],len(s['labels']))-F(int(err==0))] for err in range(4)}
    newer={k:[F(0)]*(len(next(iter(dist.values())))+1) for k in range(4)}
    for x,px in dist.items():
        for y,py in probs.items():newer[x^y]=padd(newer[x^y],pmul(px,py))
    dist=newer
assert all(len(v)==5 for v in dist.values())
assert sum(poly[0] for poly in dist.values())==1

polynomial=[F(0)]*21
hist=Counter()
for pattern in itertools.product(range(4),repeat=5):
    q=[F(1)]
    for symbol in pattern:q=pmul(q,dist[symbol])
    assert len(q)==21
    if decode_error(pattern)!=(0,0):
        polynomial=padd(polynomial,q)
        hist[sum(bool(x) for x in pattern)]+=1
assert hist==Counter({2:90,3:210,4:270,5:198}),hist
assert polynomial[0]==0 and polynomial[1]==0
exact_lead=polynomial[2]
assert exact_lead==F(5408,45),(exact_lead,F(5408,45))
assert sum(poly[0] for poly in dist.values())==1

def evalpoly(p):
    p=float(p)
    return math.fsum(float(co)*p**i for i,co in enumerate(polynomial))

# Independent binary fault-site model for full R18 270 locations (NOT full two-fault decoder census).
STAGES=[('PREP',90),('VERIFY1',80),('VERIFY2',80),('ANALYZER',20)]
stage_counts=[]
for i,(a,ca) in enumerate(STAGES):
    for j in range(i,len(STAGES)):
        b,cb=STAGES[j]
        stage_counts.append(dict(stage_a=a,stage_b=b,location_pairs=ca*(ca-1)//2 if i==j else ca*cb,quantum_two_fault_classification='EXACT_ANALYZER_ONLY' if a==b=='ANALYZER' else 'NOT_CERTIFIED'))
assert sum(x['location_pairs'] for x in stage_counts)==36315

r=1e-4
p270=1-(1-r)**270-270*r*(1-r)**269
apparent_upper=36315*r*r
lower_detectors=40*r*r*(1-r)**268
lower_exact_analyzer_subset=float(exact_lead)*r*r*(1-r)**268
exact_20=evalpoly(r)
assert 0<lower_detectors<lower_exact_analyzer_subset<exact_20<p270<apparent_upper

# Verified published benchmarks: not measurements on the proposed apparatus.
urban_length=14.35; published_loss_db=10.4; reference_alpha=0.2
urban_eta=10**(-published_loss_db/10)
reference_eta=10**(-reference_alpha*urban_length/10)
qfc_2017=0.30 # published approx for 854 -> 1550 system, separate apparatus
spad_quoted_max=0.25 # vendor ID230 up-to figure, NOT co-certified with above
hypothetical_25km_eta=10**(-0.2*25/10)
hypothetical_benchmark_single=qfc_2017*spad_quoted_max*hypothetical_25km_eta

# Finite-sample zero-failure iid Bernoulli upper confidence bound; never claim robust to drift.
alpha=0.05
samples=[]
for N in (8,40,400,40000):
    target_r=math.sqrt(1e-3/(2*36315*N))
    m=math.ceil(math.log(alpha)/math.log1p(-target_r))
    joint_cap=1e-3/(36315*N)
    simultaneous_zero_m=math.ceil(math.log(alpha/36315)/math.log1p(-joint_cap))
    samples.append(dict(segments=N,distance_km=25*N,per_location_r_target=target_r,
        iid_zero_fault_trials_per_site_95pct=m,per_pair_joint_cap_for_N=joint_cap,
        Bonferroni_zero_cofault_trials_per_pair_95pct=simultaneous_zero_m))

for name,rows in [('R19_ANALYZER_190_LOCATION_PAIRS.csv',pair_rows),('R19_ALL_STAGE_PAIRS.csv',stage_counts),('R19_STATS_READINESS.csv',samples)]:
    with (DATA/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

benchmarks=dict(
  urban_fiber_2024=dict(distance_km=urban_length,measured_insertion_loss_dB=published_loss_db,measured_transmissivity=urban_eta,idealized_alpha_dB_per_km=reference_alpha,idealized_transmissivity=reference_eta,overestimate_factor=reference_eta/urban_eta,citation='doi:10.1038/s41534-024-00886-x'),
  optical_components_cross_experiment_not_same_hardware=dict(QFC_2017_854_to_1550_approx=qfc_2017,ID230_vendor_max_detection=spad_quoted_max,idealized_25km_fiber_transmissivity=hypothetical_25km_eta,optimistic_component_product=hypothetical_benchmark_single,optimistic_two_arm_squared=hypothetical_benchmark_single**2,note='Different source systems; not a rigorous technology-wide upper bound or actual apparatus rate.')
)
res=dict(author='Mr.K',version='R19',scope='Exact 20-site destructive physical Bell analyzer two-fault census; R18 270-site structural pair coverage only',
    exact_analyzer=dict(two_site_location_pairs=len(pair_rows),all_two_fault_label_combinations=raw_labels_total,malignant_label_combinations=malignant_total,malignant_detector_site_pairs=malignant_detector_sitepairs,exact_polynomial_leading_coeff=str(exact_lead),exact_probability_r1e4=exact_20,
        provable_270_bad_accepted_lower_bound_detector_only_r1e4=lower_detectors,
        provable_270_bad_accepted_lower_bound_uniform_pauli_r1e4=lower_exact_analyzer_subset,
        **{'full_270_two_fault_tail_r1e4':p270,'full_270_pair_union_bound_r1e4':apparent_upper},
        polynomial_coefficients=[str(c) for c in polynomial],fault_weight_histogram={str(k):v for k,v in hist.items()}),
    all_270_structural_pairs=dict(total=sum(x['location_pairs'] for x in stage_counts),stage_classification=stage_counts,does_not_claim_all_270_fault_label_simulation=True),
    metrology=benchmarks, iid_finite_stats=samples,
    key_scope='No unconditional success, no arbitrary noise immunity, no infinite-distance finite-time transmission, no composable QKD rate derived.')
(DATA/'R19_RESULTS.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n')

# Optical-block netlist: pins represent functional interfaces; only published realistic wavelength is fixed.
netlist=[
('A:Ca40_ion','A:854nm_collect','optical','854 nm, photon state','Calibrate collection and polarization'),
('A:854nm_collect','A:QFC_PPLN','optical','854 nm, input photon','Pump around 1904 nm per chosen phasematching; verify'),
('A:QFC_PPLN','A:QFC_filters','optical','1550 nm, converted photon','Measure conversion noise, source herald'),
('A:QFC_filters','A:GAUSS_T3_RING','optical','1550 nm','Three rings with tunable phases; measure insertion loss'),
('A:GAUSS_T3_RING','A:MOBIUS_CROSS','optical','two rails','Calibrate reciprocal rail permutation and both rail losses'),
('A:MOBIUS_CROSS','A:FIBER','optical','1550 nm to midpoint BSM','OTDR measured loss incl splices'),
('B:Ca40_ion','B:854nm_collect','optical','854 nm, photon state','Mirror A chain'),
('B:854nm_collect','B:QFC_PPLN','optical','854 nm, input photon','Mirror A chain'),
('B:QFC_PPLN','B:QFC_filters','optical','1550 nm, converted photon','Mirror A chain'),
('B:QFC_filters','B:GAUSS_T3_RING','optical','1550 nm','Mirror A chain'),
('B:GAUSS_T3_RING','B:MOBIUS_CROSS','optical','two rails','Mirror A chain'),
('B:MOBIUS_CROSS','B:FIBER','optical','1550 nm','Mirror A chain'),
('A:FIBER','BSM:50_50_BS','optical','1550 nm','Spectral/temporal/polarization mode match'),
('B:FIBER','BSM:50_50_BS','optical','1550 nm','Spectral/temporal/polarization mode match'),
('BSM:50_50_BS','D1:INGAAS_SPAD','optical','1550 nm','Detector efficiency,dark counts,dead time,afterpulse'),
('BSM:50_50_BS','D2:INGAAS_SPAD','optical','1550 nm','Detector efficiency,dark counts,dead time,afterpulse'),
('D1:INGAAS_SPAD','FPGA:TIME_TAG','digital','TTL timestamps','Synchronized time bins'),
('D2:INGAAS_SPAD','FPGA:TIME_TAG','digital','TTL timestamps','Synchronized time bins'),
('FPGA:TIME_TAG','A:ION_CONTROL','digital','herald,feed-forward','Measure classical delay, sign and buffering'),
('FPGA:TIME_TAG','B:ION_CONTROL','digital','herald,feed-forward','Mirror A'),
('A:ION_CONTROL','A:STABILIZER_FLAGS','digital','8-check syndrome+flags','Run R16-R18 protocol as specified'),
('B:ION_CONTROL','B:STABILIZER_FLAGS','digital','8-check syndrome+flags','Run R16-R18 protocol as specified'),
('A:STABILIZER_FLAGS','BELL:TRANSVERSAL_5PAIR','classical/quantum','decoded Bell measurements','Single-fault guarantee; two-site errors uncorrected'),
('B:STABILIZER_FLAGS','BELL:TRANSVERSAL_5PAIR','classical/quantum','decoded Bell measurements','Single-fault guarantee; two-site errors uncorrected'),
]
with (ROOT/'R19_FUNCTIONAL_NETLIST.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['source_port','target_port','signal_class','interface','acceptance_calibration']);w.writerows(netlist)

readiness=[
('Ca+ source + QFC','854 nm to 1550 nm','Real polarization-preserving conversion available in literature','eta_collection,eta_QFC,noise,process Choi','NOT CALIBRATED'),
('Three SiN rings + Gaussian','1550 nm bus ports','Specified coupling transfer and phase tuning','S21(omega),group delay,loss,mismatch','NOT FABRICATED'),
('Möbius crossed rails','two optical rails','Swap/echo is an implemented optical permutation, not topology proof','full 2x2 scattering vs wavelength/time','NOT FABRICATED'),
('Counterdiabatic A-C bypass','active direct quadrature coupling','Requires an extra controllable interaction and dynamic phase','H_AC(t),loss,bandwidth,drive error','NOT FABRICATED'),
('Fiber + fusion/splice','1550 nm','Connector/splice losses NOT equivalent to alpha per km','OTDR,pol drift,timing drift,noise spectra','NOT MEASURED'),
('BSM InGaAs SPAD','1550 nm APDs (NO SNSPD)','Device choice compatible with no superconductors','eta_d,dark,deadtime,afterpulse,jitter,gate width','PART SPECS ONLY'),
('Trapped-ion logical circuit','5 data qubits per block + ancillas','R18 mathematical Pauli-location model','native process maps,leakage,frame,crosstalk','NOT EXPERIMENTED'),
('Multi-site fault interactions','270 locations','R19 checks 20 analyzer locations exhaustively for pairs','all 36315 circuit-pair faults / alternative certified bound','NOT COMPLETED'),
('Finite-key QKD','Protocol basis/decoy/randomness','Composable security requires protocol data','N_Z,N_X,phase-error upper,leak_EC,epsilon_sec','NO PROTOCOL DATA'),
]
with (ROOT/'R19_TEST_GATES.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['module','ports_or_wavelength','basis','required_measured_input','status']);w.writerows(readiness)

print('PASS R19: 190 analyzer site pairs,',raw_labels_total,'two-fault label combinations;',malignant_total,'malignant')
print('PASS 270-location stage-pair census 36315 locations; 270 multi-site quantum propagation NOT simulated')
print('P_L(r)=', exact_lead,'r^2+O(r^3), p at 1e-4',exact_20)
print('positive lower bound accepted wrong (detector pair) at r=1e-4',lower_detectors)
print('published urban loss: eta=',urban_eta,'vs 0.2 dB/km model',reference_eta)
print('statistical gate-qualification rows',samples)
