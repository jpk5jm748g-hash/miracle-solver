"""Interacting continuum Fock benchmark, all modes on T^3, bounded smeared cosine.
Exact rational enclosures of compressed matrix entries; numerical propagation is
separately reported as consistency evidence, not a continuum error certificate.
"""
from fractions import Fraction as F
from math import isqrt,factorial
from collections import defaultdict
from pathlib import Path
from functools import lru_cache
import itertools,json
import numpy as np
from scipy.linalg import expm
from r04_field import sqrt_up
P=Path(__file__).parent; S=10**16; L=4; E=F(1,10000); T=F(1); g=F(1,20)
# f_0=1/16, f_{+-k,0,0}=2^{-k-4}, k>=1, all other f=0.
# Exact norm^2 = (1+2/3)/256=5/768. Normal-ordering Gaussian factor includes ALL modes.
fnorm2=F(5,768)

def sqrt_bounds(n):
    r=isqrt(n*S*S);return F(r,S),F(r+(r*r<n*S*S),S)

def exp_neg_bounds(x):
    # alternating exponential series, x in [0,1]
    assert 0<=x<=1
    a=sum(((-x)**j/F(factorial(j)) for j in range(21)),F(0))
    return a-x**21/F(factorial(21)),a

def f(k):return F(1,2**(abs(k[0])+4)) if k[1:]==(0,0) else F(0)

def build_basis():
    modes=sorted((k for k in itertools.product(range(-3,4),repeat=3) if 1+sum(v*v for v in k)<=L*L),key=lambda k:(sum(v*v for v in k),k))
    roots=[sqrt_bounds(1+sum(x*x for x in k)) for k in modes]
    states=[]
    def visit(start,occ,lo,hi):
        if hi<=L:states.append((occ,lo,hi))
        elif lo<=L:raise AssertionError('ambiguous energy boundary')
        else:return
        for i in range(start,len(modes)):
            a,b=roots[i]
            if lo+a>L:break
            visit(i,occ+(i,),lo+a,hi+b)
    visit(0,(),F(0),F(0));assert len(states)==997
    return modes,states

@lru_cache(None)
def mode_terms(a,b,coef):
    # polynomial in imaginary i/sqrt(2): exponent, rational coefficient
    return tuple((a+b-2*r,coef**(a+b-2*r)/F(factorial(r)*factorial(a-r)*factorial(b-r))) for r in range(min(a,b)+1))

def cos_bounds(a,b,coeff):
    if (sum(a)+sum(b))%2:return F(0),F(0)
    pol={0:F(1)}; fac=1
    for n,m,c in zip(a,b,coeff):
        fac*=factorial(n)*factorial(m);np0=defaultdict(F)
        for i,v in pol.items():
            for j,w in mode_terms(n,m,c):np0[i+j]+=v*w
        pol=np0
    q=sum(((-1)**(j//2)*v/F(2**(j//2)) for j,v in pol.items()),F(0))
    rl,rh=sqrt_bounds(fac);el,eh=exp_neg_bounds(fnorm2/4)
    return min(q*rl*el,q*rh*eh),max(q*rl*el,q*rh*eh)

def main():
    modes,states=build_basis();active=[i for i,k in enumerate(modes) if f(k)];coeff=tuple(f(modes[i]) for i in active)
    groups=defaultdict(list)
    for i,(occ,lo,hi) in enumerate(states):
        spectators=tuple(k for k in occ if k not in active);a=tuple(occ.count(k) for k in active)
        groups[spectators].append((i,a,lo,hi))
    # midpoint rounding to exact integer multiples of 1/S, real symmetric
    arrays=[];max_row=F(0);n_entries=0;vac=None;max_size=0
    for spectator,rows in groups.items():
        d=len(rows);max_size=max(max_size,d);M=np.zeros((d,d),float);mat=[[0]*d for _ in rows];rs=[F(0)]*d
        for i,(_,a,lo,hi) in enumerate(rows):
            for j in range(i,d):
                b=rows[j][1];cl,ch=cos_bounds(a,b,coeff);l,h=-g*ch,-g*cl
                if i==j:l+=lo+g;h+=hi+g
                k=round((l+h)*S/2);val=F(k,S);er=max(abs(val-l),abs(val-h));rs[i]+=er
                if i!=j:rs[j]+=er
                mat[i][j]=mat[j][i]=k;M[i,j]=M[j,i]=float(val);n_entries+=1
        max_row=max(max_row,max(rs));arrays.append({'basis_ids':[x[0] for x in rows],'matrix_scaled':mat})
        if not spectator:vac=(M,rows)
    assert max_row<F(1,10**12);assert vac is not None
    # Hermitian row-sum certificate includes all 997-dimensional compressed coefficients.
    data={'scale':S,'basis':[list(x[0]) for x in states],'modes':modes,'blocks':arrays}
    (P/'r05_continuum_matrix.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    M,rows=vac;iv=next(i for i,x in enumerate(rows) if sum(x[1])==0);u=expm(-1j*M*float(T))[:,iv]
    norm=float(np.vdot(u,u).real);assert abs(norm-1)<1e-12
    prob=1-float(abs(u[iv])**2)
    p=E/L;uniform=(1+2*g*T)*sqrt_up(p)+p/2+T*max_row
    # exact fraction may be long; round only upward at scale 1e12.
    def ceil(q):return F(-(-q.numerator*10**12//q.denominator),10**12)
    vac_energy=g*(1-exp_neg_bounds(fnorm2/4)[0]);assert vac_energy<E
    result={'model':'H=H0+g(1-cos Phi(f)), full continuum torus Fock space; real square-summable smearing with infinite support','g':str(g),'f_norm_squared':str(fnorm2),'modes_in_cutoff':len(modes),'active_modes_in_cutoff':len(active),'rank':len(states),'data_qubits':(len(states)-1).bit_length(),'spectator_blocks':len(groups),'largest_block':max_size,'matrix_upper_triangle_entries':n_entries,'matrix_operator_error_upper':str(ceil(max_row)),'uniform_channel_error_upper':str(ceil(uniform)),'uniform_channel_error_decimal':float(ceil(uniform)),'vacuum_energy_upper':str(ceil(vac_energy)),'numeric_vacuum_exit_probability':prob,'numeric_norm_squared':norm,'scope':'matrix compression and ideal finite evolution; simulation of vacuum block only, no device, no renormalized local phi^4; numerical propagation not interval-certified'}
    assert uniform<F(1,100)
    (P/'r05_continuum.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
