#!/usr/bin/env python3
"""QSI-29: independent product-state local density-matrix energy audit.
The exact proof is in the manuscript; no full L=2 ED is asserted.
"""
from pathlib import Path
import itertools as it, json, math
import numpy as np
from qsi_core import Diamond
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(290024)
MATCH=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
Z=np.diag([.5,-.5]); SP=np.array([[0,1],[0,0]],complex); SM=SP.T

def trial(d,J,U,side,m):
    N=len(d.tetra); blocks=(d.Ablocks if side==0 else d.Bblocks)
    bycolor=[{d.edges[e][3]:e for e in tet} for tet in blocks]
    pairs=[(b[a],b[c]) for b in bycolor for a,c in MATCH[m]]
    assert len(pairs)==N and len({e for p in pairs for e in p})==2*N
    js=[J[tuple(sorted((e,f)))] for e,f in pairs]
    jbar=float(np.mean(np.abs(js))); y=min(jbar/U,.5)
    # Stable p=(1-sqrt(1-4y^2))/2.
    p=2*y*y/(1+math.sqrt(max(0.,1-4*y*y)))
    info={}; states=[]
    for k,((e,f),j) in enumerate(zip(pairs,js)):
        z=j if e<f else j.conjugate()
        phase=z.conjugate()/abs(z) if abs(z)>0 else 1
        v=np.array([0,math.sqrt(1-p),phase*math.sqrt(p),0],complex)
        assert abs(np.vdot(v,v)-1)<1e-14
        states.append(v); info[e]=(k,0); info[f]=(k,1)
    I=np.eye(2); ops={'z':Z,'+':SP,'-':SM}
    def one(e,key):
        k,a=info[e]; X=ops[key]; M=np.kron(X,I) if a==0 else np.kron(I,X)
        return np.vdot(states[k],M@states[k])
    means={(e,key):one(e,key) for e in info for key in ops}
    def two(e,f,key1,key2):
        k,a=info[e]; l,b=info[f]
        if k!=l:return means[e,key1]*means[f,key2]
        X,Y=ops[key1],ops[key2]; M=np.kron(X,Y) if a==0 else np.kron(Y,X)
        return np.vdot(states[k],M@states[k])
    charges=np.array([1+2*sum(two(e,f,'z','z').real for e,f in it.combinations(tet,2)) for tet in d.tetra])
    V=-sum(2*(j*two(e,f,'+','-')).real for (e,f),j in J.items())
    e_trial=(.5*U*charges.sum()+V)/N
    residual=max(abs(e_trial-(U*y*y-2*jbar*y)),abs(charges.mean()-2*y*y))
    assert residual<2e-12
    if side==0: assert max(abs(charges[:N//2]))<1e-12 and max(abs(charges[N//2:]-4*y*y))<1e-12
    else: assert max(abs(charges[N//2:]))<1e-12 and max(abs(charges[:N//2]-4*y*y))<1e-12
    return jbar,e_trial,residual

def main():
    cases=[]
    for L in range(2,6):
        d=Diamond(L); bonds=sorted({tuple(sorted(b)) for t in d.tetra for b in it.combinations(t,2)})
        assert len(bonds)==6*len(d.tetra)
        for kind in ['positive','negative','complex','strong']:
            U=1.; J={b:(.13 if kind=='positive' else -.13 if kind=='negative' else .7 if kind=='strong' else .07*(rng.normal()+1j*rng.normal())) for b in bonds}
            j1=float(np.mean(np.abs(list(J.values())))); j2=float(np.sqrt(np.mean(np.abs(list(J.values()))**2)))
            out=[trial(d,J,U,s,m) for s in (0,1) for m in range(3)]
            jb,e,err=max(out,key=lambda row:row[0]); assert jb>=j1-1e-13
            u=U*min(j1/U,.5)**2 if j1<=U/2 else j1-U/4
            assert e<=-u+2e-12
            assert -32*j2*j2/U<=e+2e-12
            cases.append({'L':L,'kind':kind,'tetrahedra':len(d.tetra),'j1':j1,'j2':j2,'best_matching_abs_mean':jb,'trial_energy_per_tetrahedron':e,'upper_envelope':-u,'max_local_rdm_residual':max(r[2] for r in out)})
    out={'trial_cases':len(cases)*6,'parameter_geometry_cases':len(cases),'max_local_rdm_residual':max(c['max_local_rdm_residual'] for c in cases),'cases':cases,'scope':'Product-state expectation checks, not full-volume ground-state diagonalization.'}
    (ROOT/'data/ground_R29_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='cases'},indent=2))
if __name__=='__main__':main()
