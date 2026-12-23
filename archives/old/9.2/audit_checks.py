from simulate import *
from pathlib import Path
import hashlib,zipfile
R=json.load(open('results.json'));C=json.load(open('ci_results.json'));Q=json.load(open('qec_results.json'));F=json.load(open('verified_cat_results.json'));X=json.load(open('extended_snapshot_results.json'));S=json.load(open('spin_results.json'));checks=[]
def ck(name,cond):
 assert cond,name;checks.append(name)
k=np.array([0.,.01,.05,.1]);ck('top Dirichlet',np.max(abs(transfer(k,0)-1))<1e-13);ck('bottom Dirichlet',np.max(abs(transfer(k,160)))<1e-13);ck('decaying transfer',np.all((transfer(k,39)>=0)&(transfer(k,39)<=1)))
a=np.load('hamiltonians.npz');ck('28-state basis',len(a['basis'])==28);ck('37 voltage nodes',len(a['H_meV'])==37)
for i,H in enumerate(a['H_meV']):ck('Hermitian %d'%i,np.linalg.norm(H-H.T)<1e-9)
ck('two orbital counterexample detected',next(r for r in C if r.get('grid_nm')==2 and r['n_orbitals']==2)['exchange_meV']<0)
ck('24 orbital positive exchange',next(r for r in C if r.get('grid_nm')==2 and r['n_orbitals']==24)['exchange_meV']>0)
ck('ideal route identities',Q['ideal_routed_state_checks']==192 and Q['max_state_error']<1e-12);ck('routed circuit non-FT',Q['malignant_faults']>0);ck('verified cat enumerated faults',F['one_fault_cases']==3616 and F['noncorrectable_residual']==0)
ck('Gaussian target transition',S['results'][0]['transition_probability']>1-1e-10);ck('spectator phase retained',abs(S['results'][1]['residual_relative_phase_rad'])>.1)
ck('snapshot unit norm diagnostic',max(r['norm_error'] for r in X['results'])<1e-8);ck('reduced fidelity not certified',max(X['results'][-1]['sampled_residual_integrals'])>.01)
with open('awg_samples.csv') as f: rows=list(csv.DictReader(f))
ck('79 AWG samples',len(rows)==79);ck('AWG range',max(abs(float(r['command_V'])) for r in rows)<.1)
with open('coupler_graph.csv') as f:edges=list(csv.DictReader(f))
ck('44 coupler requirements',len(edges)==44);ck('25 sites',len({r[key] for r in edges for key in ['site_1','site_2']})==25)
T=7.9e-9;p1=1-np.exp(-T/D['benchmark_noise']['T1_s']);pz=(1-np.exp(-T/D['benchmark_noise']['Tphi_s']))/2;Fe=(2-p1+2*np.sqrt(1-p1)*(1-2*pz))/4
noise=dict(T_s=T,T1_probability=p1,dephasing_Z_probability=pz,model_two_qubit_average_fidelity_if_ideal_gate_followed_by_independent_noise=(4*Fe**2+1)/5)
Path('audit_results.json').write_text(json.dumps(dict(checks=checks,count=len(checks),noise=noise,scope='sanity/regression checks, not new formal proofs'),indent=2));print('PASS',len(checks),noise)
