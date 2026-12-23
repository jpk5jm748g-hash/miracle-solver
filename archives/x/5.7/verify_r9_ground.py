#!/usr/bin/env python3
"""Finite-cube spectral isolation and untruncated coupled ground candidate.
Binary64 normwise certification with explicit conservative arithmetic allowances.
No thermodynamic extrapolation. Use OPENBLAS_NUM_THREADS=4.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.linalg import cholesky
from scipy.sparse.linalg import eigsh, LinearOperator
from verify_r6 import model,ham
OUT=Path('results'); g=.01; n=8; U=12.; r=math.sqrt(.5)

def matrices(up,dn):
    m=model((2,2,2),up,dn,U=U); K=(m['hc']+m['Tper']).real.tocsr(); assert np.array_equal(K.data,np.rint(K.data)); assert np.max(np.asarray(abs(K).sum(axis=1)))<=96
    H=r*K+m['Hu'].real; return m,H

def positive(H,threshold,v=None,alpha=0.,margin=.02):
    # Desired matrix H-threshold I+alpha vv^T. Factor a matrix with margin subtracted;
    # verify residual directly, not the Cholesky routine's success alone.
    A=H.toarray(); d=len(A); A.flat[::d+1]-=threshold+margin
    if v is not None:A+=alpha*np.outer(v,v)
    L=cholesky(A,lower=True,check_finite=True); observed=0.
    for i in range(0,d,128):
        R=L[i:i+128]@L.T-A[i:i+128];observed=max(observed,float(np.max(np.sum(abs(R),axis=1))))
    # || |L||L|^T ||_2 <= ||L||_F^2; dot-product error gamma_d.
    # Residual row-sum arithmetic inflation and input construction error:
    # |r-exact|<1e-15, ||K||<=96; rank-one construction <= 1e-10
    # (entries |v_i|<=1, alpha<=2, d<=4900). Diagonal error <1e-12.
    frob2=float(np.sum(L*L)); assert d<=4900 and frob2<1e7 and (v is None or (np.max(abs(v))<=1 and alpha<=2))
    gamma=(d+2)*2**-53/(1-(d+2)*2**-53)
    roundoff=gamma*frob2*(1+1e-7)+1e-8
    total=observed*(1+1e-8)+roundoff
    assert total<margin/2
    return dict(threshold=threshold,margin=margin,observed_residual_inf=observed,frobenius_squared=frob2,arithmetic_allowance=roundoff,total_bound=total)

def main():
    m,H=matrices(4,4); d=m['dim']; es,vs=eigsh(H,k=2,which='SA',tol=1e-12,v0=np.random.default_rng(13).normal(size=d)); v=vs[:,0];v/=np.linalg.norm(v)
    iso=positive(H,-4.4,v,alpha=1.,margin=.02)
    el_upper=-4.665; assert float(v@(H@v))<-4.6651
    # rank-one positive update proves E_1 >= -4.4 by min-max. A product
    # trial bounds E_0 above. Full oscillator form H>=Hel+Nph/2-2ng^2.
    # In the product vacuum complement E_0+1/2 >= -4.4: use E0>=-4.7
    el_low=positive(H,-4.7,margin=.02)
    exc_lower=min(-4.4,-4.7+.5)-2*n*g*g
    X=np.array([[(u>>j&1)+(w>>j&1)-1 for j in range(n)] for u,w in m['states']],float)
    def mv(z):
        p=z.reshape(d,9);out=H@p;out[:,1:]+=p[:,1:]+g*X*p[:,0,None];out[:,0]+=g*np.sum(X*p[:,1:],axis=1);return out.ravel()
    ini=np.zeros((d,9));ini[:,0]=v; ep,vec=eigsh(LinearOperator((d*9,d*9),matvec=mv,dtype=np.float64),k=1,which='SA',tol=1e-12,v0=ini.ravel());p=vec[:,0];p/=np.linalg.norm(p);e=float(p@mv(p)); pp=p.reshape(d,9);rproj=float(np.linalg.norm(mv(p)-e*p))+1e-8
    # For P1 -> N=2, exact leakage squared from occupation basis:
    # g^2 [ sum_i 2 |X_i p_i|^2 + sum_{i<j}|X_i p_j+X_j p_i|^2 ].
    leak2=2*np.sum((X*pp[:,1:])**2)
    for i in range(n):
        for j in range(i+1,n):leak2+=np.sum((X[:,i]*pp[:,1+j]+X[:,j]*pp[:,1+i])**2)
    leak=g*math.sqrt(leak2)+1e-8
    res=math.hypot(rproj,leak)+1e-8; assert e+1e-8<exc_lower
    # spectral projection + phase alignment gives distance <= sqrt(2) residual/separation.
    ground_dist=math.sqrt(2)*res/(exc_lower-e-1e-8)+1e-8
    p1=float(np.linalg.norm(pp[:,1:]))+1e-8
    # untruncated dynamics of embedded P1 initial state, versus projected trajectory.
    # d||P1 psi||/dt <= g sqrt(n); P2 creation norm <= g sqrt(2n).
    cut=g*math.sqrt(2*n)*(2*p1+g*math.sqrt(n)*2)+1e-8
    np.save(OUT/'r9_ground_candidate.npy',p)
    charged=[]
    for up,dn in [(4,3),(5,4)]:
        cm,CH=matrices(up,dn);ce,cv=eigsh(CH,k=1,which='SA',tol=1e-11,v0=np.random.default_rng(17).normal(size=cm['dim'])); low=math.floor((float(ce[0])-.04)*100)/100; cert=positive(CH,low,margin=.02);charged.append(dict(sector=[up,dn],electronic_energy=float(ce[0]),electronic_lower=low,certificate=cert))
    # complete square with full Omega gives each charged energy >= E_el - ng^2
    # half-filled full energy <= product trial upper (negative).
    delta=sum(x['electronic_lower'] for x in charged)-2*n*g*g-2*el_upper
    result=dict(electronic_eigenvalues=es.tolist(),electronic_isolation=iso,electronic_ground_lower=el_low,first_excited_full_lower=exc_lower,ground_candidate_energy=e,projected_residual_bound=rproj,boundary_residual_bound=leak,full_residual_bound=res,ground_state_distance_bound=ground_dist,initial_one_phonon_norm_bound=p1,each_evolution_cutoff_state_bound=cut,charge_sectors=charged,finite_cube_full_charge_gap_lower=delta,arithmetic_model='IEEE binary64; explicit normwise allowances; exact integer hopping and sqrt(1/2)',scope='fixed 2x2x2 twisted cube, not bulk')
    assert delta>0 and ground_dist<.005 and cut<.005
    (OUT/'r9_ground.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':main()
