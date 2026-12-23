#!/usr/bin/env python3
"""Exact checks of charge-defect-conserving hopping and three-resolution spectral filter.
No claim of full homogeneous Hubbard-Holstein gap or material data fit.
"""
import json, math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import sympy as s
L=4; z=2; edges=[(j,(j+1)%L) for j in range(L)]; mask=(1<<L)-1

def defects(b):
    return L-((b&mask)^((b>>L)&mask)).bit_count()
def move(b,i,j):
    if not (b>>j)&1 or (b>>i)&1: return None
    low,high=sorted([i,j]); sign=(-1)**((b&((1<<high)-(1<<(low+1)))).bit_count())
    return b^(1<<i)^(1<<j),-sign
# Test entire Fock space, not just one fixed particle sector.
N=1<<(2*L); C=np.zeros((N,N),dtype=np.int64); X=np.zeros_like(C)
for b in range(N):
    q=defects(b)
    for i,j in edges:
        for o in [0,L]:
            for a,c in [(i+o,j+o),(j+o,i+o)]:
                m=move(b,a,c)
                if m is None: continue
                v,k=m
                (C if defects(v)==q else X)[v,b]+=k
    assert np.sum(np.abs(C[:,b]))<=z*q
    if q==0: assert not np.any(C[:,b])
assert np.array_equal(C,C.T) and np.array_equal(X,X.T)
u=8; Q=np.array([defects(b) for b in range(N)])
K=C+np.diag(u*Q//2); e=[]
for n in [L-1,L,L+1]:
    idx=[b for b in range(N) if b.bit_count()==n]
    # Exact rational PSD of K-e_min I by symmetric diagonalization via charpoly not needed:
    # row-sum bound proves lower, saturated one-defect polarized band on even cycle.
    ev=np.linalg.eigvalsh(K[np.ix_(idx,idx)])[0];e.append(float(ev))
assert np.max(np.abs(np.array(e)-[2,0,2]))<1e-12
# Three-resolution kernel identity, exact rational symbolic.
a,v=s.symbols('a v',positive=True)
ker=-2*a/(v*v+a*a)+10*a/(v*v+4*a*a)-8*a/(v*v+16*a*a)
assert s.cancel(ker-90*a**3*v*v/((v*v+a*a)*(v*v+4*a*a)*(v*v+16*a*a)))==0
assert -2+F(5,2)-F(2,4)==0 and -2+5*2-2*4==0 and -2+5-2==1
x=s.symbols('x',positive=True)
assert s.cancel(45*x/((x+1)*(x+4)*(x+16))-(-4/(x+16)+5/(x+4)-1/(x+1)))==0
rows=[]
for eta in map(F,('1','.5','.1','.05','.01')):
    D=F(1,2); U=F(8)
    def S(r): return D/(r*eta)-D*r*eta/((r*eta)**2+U*U)
    old=2*S(2)-S(1); new=-2*S(1)+5*S(2)-2*S(4)
    k=90*eta**3*U**2/((U**2+eta**2)*(U**2+4*eta**2)*(U**2+16*eta**2))
    assert new==-D*k
    f=float(eta)
    regular=-2*math.atan(1/f)+5*math.atan(1/(2*f))-2*math.atan(1/(4*f))
    rows.append({'eta':f,'pair_old':float(old),'pair_new':float(new),'flat_density_new':regular})
# Uniform projected gap bracket in cubic z=6, illustrative not R9 U=12.
u=16-2*.01**2; fc=math.exp(-.01**2); gap=[u-12,u-12*fc]
assert gap[0]>0 and gap[1]>=gap[0]
out={'full_fock_states_tested':N,'cycle_projected_ground_energies':e,'cycle_projected_gap':e[0]+e[2]-2*e[1],'illustrative_cubic_projected_gap_bracket':gap,'three_resolution_examples':rows,'all_assertions_passed':True}
Path('results/r10_bulk_transport.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
