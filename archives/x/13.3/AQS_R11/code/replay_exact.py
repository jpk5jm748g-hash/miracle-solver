"""Recheck archived integer MPS trajectory without running QR/SVD or expm.
All verification calculations use integer/Fraction arithmetic; float fields
in CSV are presentation only. Candidate data are not trusted.
"""
from rigorous_mps import *
from pathlib import Path

def replay(tag,symmetric):
    data=json.loads((DATA/(tag+'.json')).read_text()); n=data['n']; steps=data['steps']; dt=F(3,100); g0=F(17,100); j0=F(31,100)
    # Derive certified angle error from stored Cayley pair, without using tan.
    def verify_gate(vals,x):
        c,s,d=vals; assert c*c+s*s==d*d and d>0 and c>0 and s>=0
        u=F(s,d+c); assert 0<=u<=1
        a=sum(((-1)**j*u**(2*j+1)/F(2*j+1) for j in range(4)),F(0)); err=abs(x-2*a)+2*u**9/9
        return c,s,d,err
    g=verify_gate(data['gate_g'],dt*g0/(2 if symmetric else 1)); j=verify_gate(data['gate_j'],dt*j0)
    a=[(np.array([[[D],[0]]],dtype=object),np.array([[[0],[0]]],dtype=object)) for _ in range(n)]
    na=normobs(a); assert na==1; res=F(0)
    with np.load(DATA/(tag+'_trajectory.npz'),allow_pickle=False) as snap:
        for step in range(1,steps+1):
            b=[tuple(snap[f'{step}_{i}_{r}'].astype(object) for r in range(2)) for i in range(n)]
            nb=normobs(b); ov=overlap(b,a,g,j,symmetric); res+=sqrtup(na+nb-2*ov);a=b;na=nb
    gateerr=steps*(n*g[3]*(2 if symmetric else 1)+(n-1)*j[3]); trotter=steps*dt**3*(16*(n-1)*g0*g0*j0/8+16*(n-1)*g0*j0*j0/12) if symmetric else steps*dt*dt*4*(n-1)*g0*j0/2
    E=res+gateerr+trotter; obs=normobs(a,n//2); rad=(1+sqrtup(na))*E
    assert res==F(data['residual_upper_sum']) and E==F(data['state_bound']) and rad==F(data['observable_bound'])
    lo,hi=map(F,data['observable_interval']);assert lo<=obs-rad and hi>=obs+rad
    return {'steps':steps,'exact_replay':'PASS','state_bound':str(E),'observable_bound':str(rad),'interval':[str(lo),str(hi)]}
if __name__=='__main__':
    out={tag:replay(tag,sym) for tag,sym in [('rigorous_mps',False),('rigorous_strang',True)]}; (DATA/'replay_exact.json').write_text(json.dumps(out,indent=2)); print('Exact replay: 80/80 steps PASS')
