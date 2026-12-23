"""Independent V2 diagnostics; finite arithmetic, not interval certificates."""
import json, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
ROOT = Path(__file__).resolve().parent

def bump(s):
    return math.exp(-1/(s*(1-s))) if 0 < s < 1 else 0.0
NORMALIZATION = math.pi / quad(bump, 0, 1, epsabs=1e-14)[0]

def resonant(eps, K=3, tol=2e-10):
    # m=q=1, L=2*pi. Spin-degenerate homogeneous Dirac blocks.
    p = np.array([(i,j,k) for i in range(-K,K+1) for j in range(-K,K+1) for k in range(-K,K+1)], float)
    E=np.sqrt(1+np.sum(p*p,axis=1)); diag=p[:,2]/E; off=np.sqrt(1+p[:,0]**2+p[:,1]**2)/E
    z0=np.zeros((2,len(p)),complex); z0[1]=1
    def rhs(t,z):
        a,b=z.reshape(2,-1)
        u=eps*NORMALIZATION*bump(eps*t)*math.cos(2*t)
        c=u*off*np.exp(2j*E*t)
        return (-1j*np.array([u*diag*a+c*b, np.conj(c)*a-u*diag*b])).ravel()
    sol=solve_ivp(rhs,(0,1/eps),z0.ravel(),method='DOP853',rtol=tol,atol=tol/10,t_eval=[1/eps])
    assert sol.success
    a,b=sol.y[:,-1].reshape(2,-1); f=np.abs(a)**2
    zero=(E==1); N=2*sum(f); W=4*np.dot(E,f)
    return {'epsilon':eps,'K':K,'modes':len(p),'zero_mode_probability':float(f[zero][0]),'nonzero_pairs':float(2*sum(f[~zero])), 'pairs':float(N),'matter_work':float(W),'net_rest_efficiency':float(2*N/W),'max_norm_residual':float(np.max(abs(abs(a)**2+abs(b)**2-1))),'nfev':sol.nfev}

def rotor(R,t=.8):
    # Single square plaquette; four sites and oriented edges. One fermion,
    # static compensating background at site 0. Test of compression theorem.
    hop=.3; plaq=.2; electric=.4
    states=[]
    for site in range(4):
        n=np.eye(4,dtype=int)[site]; b=np.eye(4,dtype=int)[0]
        for base in range(-R,R+1):
            ell=base+np.cumsum(n-b)
            if np.max(abs(ell))<=R: states.append((site,*map(int,ell)))
    ix={s:i for i,s in enumerate(states)}; rows=[]; cols=[]; vals=[]
    def add(i,s,v):
        if s in ix: rows.append(ix[s]);cols.append(i);vals.append(v)
    for i,s in enumerate(states):
        j=s[0]; l=np.array(s[1:]); add(i,s,electric*np.dot(l,l)+.15*(-1)**j)
        for sign in [-1,1]: add(i,(j,*map(int,l+sign)),-plaq)
        l2=l.copy();l2[j]-=1;add(i,((j+1)%4,*map(int,l2)),-hop)
        l2=l.copy();l2[(j-1)%4]+=1;add(i,((j-1)%4,*map(int,l2)),-hop)
        assert np.array_equal(l-np.roll(l,1),np.eye(4,dtype=int)[j]-np.eye(4,dtype=int)[0])
    H=coo_matrix((vals,(rows,cols)),shape=(len(states),len(states))).tocsr(); assert (H-H.T).nnz==0
    v=np.zeros(len(states),complex);v[ix[(0,0,0,0,0)]]=1
    w=expm_multiply(-1j*t*H,v)
    return states,w,{'R':R,'dimension':len(states),'norm_residual':float(abs(np.vdot(w,w).real-1)), 'energy_residual':float(abs(np.vdot(w,H@w).real-.15))}

def dyson_tail(x,R):
    return 2*math.exp((R+1)*math.log(x)-math.lgamma(R+2))/(1-x/(R+2))

def main():
    data={'scope':'finite-mode resonant pulse and finite-lattice quantum electric-flux truncation; no continuum interacting solver', 'resonant':[],'quantum_rotor':[]}
    for eps in [.10,.05,.025,.0125]:
        r=resonant(eps); print(r,flush=True); data['resonant'].append(r)
    r=resonant(.025,4);data['momentum_cutoff_check']=r;print(r,flush=True)
    r=resonant(.025,3,2e-12);data['tolerance_check']=r;print(r,flush=True)
    ss,ww,ref=rotor(12); ix={s:i for i,s in enumerate(ss)}
    for R in [1,2,3,4,5,6]:
        s,w,d=rotor(R); emb=np.zeros_like(ww)
        for j,key in enumerate(s): emb[ix[key]]=w[j]
        d['difference_vs_R12']=float(np.linalg.norm(emb-ww));d['analytic_tail_bound']=dyson_tail(.8,R);d['reference_tail_bound']=dyson_tail(.8,12)
        assert d['difference_vs_R12'] <= d['analytic_tail_bound']+d['reference_tail_bound']+1e-12
        data['quantum_rotor'].append(d); print(d,flush=True)
    assert data['resonant'][-1]['zero_mode_probability']>.99
    assert data['resonant'][-1]['net_rest_efficiency']>.99
    assert max(x['max_norm_residual'] for x in data['resonant'])<1e-7
    assert abs(data['tolerance_check']['pairs']-data['resonant'][2]['pairs'])<1e-7
    assert max(x['energy_residual'] for x in data['quantum_rotor'])<1e-10
    (ROOT/'results_v2.json').write_text(json.dumps(data,indent=2)+'\n')
    print('All V2 diagnostic assertions passed.')
if __name__=='__main__':main()
