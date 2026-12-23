"""Wall-energy Pareto screen for V9 fixed finite homogeneous pulse family.
Finite sampled optimization, not a global continuum or apparatus optimum."""
from pathlib import Path
import numpy as np
import json
from reproduce_v9 import run
P=Path(__file__).resolve().parent
# Each row is evaluated at the same pair-number constraint. Exact budget identities
# are separate from numerical sampled positive variation and floating-point error.
eta_s,kappa,rho,aux=0.9,0.95,0.95,0.02

def summary(r):
    N,U,Wp,Wm=(r[k] for k in ['pairs','energy','positive_work','returned_work'])
    d=Wp/eta_s-rho*Wm+aux*U
    return {**{k:r[k] for k in ['b','phase','pairs','energy','positive_work','returned_work','eta_net','eta_port','steps']},'wall_net':2*kappa*N/d}

def main():
    b=np.linspace(.10,.46,37); phases=np.linspace(0,np.pi,17,endpoint=False); rows=[]
    # Sign change of A under pi phase leaves mode-summed probabilities/work invariant on periodic symmetric grid.
    for ph in phases: rows += [summary(r) for r in run(b,phase=ph,steps=1200)[0]]
    feasible=[r for r in rows if r['pairs']>=1.5]; best={k:max(feasible,key=lambda r:r[k]) for k in ['eta_port','wall_net']}
    refined=[]
    for key,r in best.items():
        for ph in np.linspace(r['phase']-.12,r['phase']+.12,9):
            refined += [summary(x) for x in run(np.linspace(max(.10,r['b']-.014),min(.46,r['b']+.014),15),phase=ph,steps=2400)[0]]
    candidates=rows+refined; feasible=[r for r in candidates if r['pairs']>=1.5]
    checked={}
    for key in ['eta_port','wall_net']:
        # Independently refine the best few sampled feasible candidates; no exact feasibility certification.
        ordered=sorted(feasible,key=lambda r:r[key],reverse=True)[:8]; rr=[]
        for r in ordered:
            rr.append(summary(run([r['b']],phase=r['phase'],steps=8000)[0][0]))
        checked[key]=[r for r in rr if r['pairs']>=1.5]; assert checked[key]
    result={k:max(v,key=lambda r:r[k]) for k,v in checked.items()}
    ref=summary(run([.212],phase=0.,steps=8000)[0][0]); assert ref['pairs']>=1.5
    # Required return and source conversion fractions at otherwise ideal assumptions.
    N,U,Wp,Wm=(ref[k] for k in ['pairs','energy','positive_work','returned_work']); useful=2*N
    target=[]
    for goal in [.90,.99,.999,.9999]:
        target.append(dict(target=goal,min_recovery_if_source_ideal=(Wp-useful/goal)/Wm,min_source_if_recovery_ideal=Wp/(Wm+useful/goal)))
    out=dict(parameters=dict(eta_source=eta_s,pair_acceptance=kappa,return_recovery=rho,aux_fraction=aux,min_mean_pairs=1.5),coarse_samples=len(rows),refined_samples=len(refined),feasible_samples=len(feasible),sampled_best=result,reference=ref,return_source_requirements=target,coarse_rows=rows,refined_rows=refined,rechecked=checked)
    (P/'control_v10.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k not in ['coarse_rows','refined_rows','rechecked']},indent=2)); print('PASS')
if __name__=='__main__':main()
