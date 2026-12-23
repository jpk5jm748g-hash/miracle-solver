"""Finite-temperature, number-conserving interacting fermion-bath and oscillator test.
Spinless charge benchmark, not a CISS device. Midpoint baths, pure central initial state,
thermal product reservoir and vacuum oscillator. Direct diagonalization in charge sectors.
"""
from pathlib import Path
import numpy as np, json, math
from scipy.linalg import eigh
from scipy.special import expit
ROOT=Path(__file__).resolve().parents[1]
T=.8; beta=2.; G=.4; coupling=.2; gep=.25; U=.3; Nosc=4
# All energy units model units; choose hbar=1. Both form factors constant on [-1,1].
def run(N):
    nb=2*N; d=2+nb; B=Nosc+1; E=-1+(np.arange(N)+.5)*2/N
    onsite=np.r_[.17,-.13,E,E]; f=expit(beta*(np.r_[np.full(N,.4),np.full(N,-.4)]-np.tile(E,2)))
    hops=[(0,1,.31)]+[(0,2+i,coupling/np.sqrt(N)) for i in range(N)]+[(1,2+N+i,coupling/np.sqrt(N)) for i in range(N)]
    b=np.diag(np.sqrt(np.arange(1,B)),1); X=b+b.T; O=np.diag(.7*np.arange(B))
    init=np.array([np.prod(np.where(((k>>np.arange(nb))&1)>0,f,1-f)) for k in range(1<<nb)])
    # Initial central state |10> (mode 0 filled), product with bath and oscillator vacuum.
    totals=np.zeros(6); maxres=0.; totalprob=0.
    for q in range(1,d+1):
        states=[k for k in range(1<<d) if k.bit_count()==q]; n=len(states); idx={k:j for j,k in enumerate(states)}
        H=np.zeros((n*B,n*B)); occ=[]; initcols=[]; probs=[]
        for j,k in enumerate(states):
            bits=(k>>np.arange(d))&1; occ.append([bits[0],bits[1],bits[0]*bits[1],sum(bits[2:2+N]),sum(bits[2+N:])]); sl=slice(j*B,(j+1)*B)
            H[sl,sl]=(onsite@bits+U*bits[0]*bits[1])*np.eye(B)+O+gep*bits[0]*X
            if k&3==1:initcols.append(j*B);probs.append(init[k>>2])
            for a,c,v in hops:
                if bits[a]!=bits[c]:
                    target=k^(1<<a)^(1<<c);lo,hi=sorted((a,c));sign=(-1)**sum(bits[lo+1:hi]);jj=idx[target];H[jj*B:(jj+1)*B,sl]+=sign*v*np.eye(B)
        if not initcols: continue
        assert np.max(abs(H-H.T))<1e-14
        vals,V=eigh(H,driver='evd'); maxres=max(maxres,float(np.max(abs(H@V-V*vals))))
        psi=V@((np.exp(-1j*vals*T))[:,None]*V[initcols,:].T)
        pop=(abs(psi)**2)@np.array(probs); occ=np.array(occ);t=pop.reshape(n,B)
        totals[:5]+=t.sum(1)@occ;totals[5]+=np.sum(t*np.arange(B));totalprob+=pop.sum()
    initial_charge=1+sum(f); assert abs(totalprob-1)<1e-10 and abs(totals[0]+totals[1]+totals[3]+totals[4]-initial_charge)<1e-10
    return dict(bins=N,time=T,oscillator_cutoff=Nosc,probability=totalprob,central_n0=totals[0],central_n1=totals[1],double_occupation=totals[2],left_charge=totals[3],right_charge=totals[4],oscillator_occupation=totals[5],total_number_error=abs(totals[0]+totals[1]+totals[3]+totals[4]-initial_charge),max_eigenvector_residual=maxres)
rows=[run(N) for N in [1,2,3,4]]
for a,b in zip(rows,rows[1:]):
    bound=min(2.,4*G*(1/a['bins']+1/b['bins'])*(beta*T+T*T));assert abs(a['central_n0']-b['central_n0'])<=bound+1e-12
x=2*gep*T;k=Nosc+1;r=x/math.sqrt(k+1); osc_error=4*x**k/math.sqrt(math.factorial(k))/(1-r)
out=dict(model='interacting spinless two-orbital charge test with two thermal finite-band baths and a quantized oscillator',U=U,g_ep=gep,beta=beta,total_bath_form_factor_norm=G,oscillator_vacuum_trace_bound=osc_error,rows=rows)
(ROOT/'verification'/'r06_interacting.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
