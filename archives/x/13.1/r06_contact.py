"""Repulsive periodic point contact, rigorous mean-energy form bound.
Rational certificate and complete logical gate loop. Not relativistic QFT.
"""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
from collections import Counter
import json
import numpy as np
from scipy.linalg import expm
from r04_field import sqrt_up
from r06_field_compile import diagonal,verify_diag,inverse_word,rccx_word,stats,route,grid
P=Path(__file__).parent

def atan_interval(q,n):
    x=F(1,q);p=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0));z=p+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(p,z),max(p,z)
a,b=atan_interval(5,32);c,d=atan_interval(239,12);lo=16*a-4*d;hi=16*b-4*c
assert 3<lo<hi<4
# chosen normalized relative-coordinate benchmark
N=63; dim=128; T=F(1,10); E=g=F(1,100); eps=F(1,100)
# Asymmetric Fourier cutoff [-N,N+1] keeps a power of two; omitted |k|>=N+1.
beta=sqrt_up(g/F(3*N));tail=sqrt_up(4*T*E*beta*(1+beta))+sqrt_up(E)/F(N+1)+E/F(2*(N+1)**2)
coef=F(round(g*10**16/(2*lo)),10**16);coeferr=max(abs(coef-g/(2*lo)),abs(coef-g/(2*hi)))
materr=dim*coeferr
D=[(k-N)**2 for k in range(dim)]
c1=coef*max(sum(abs(x-y) for y in D) for x in D)
c2=coef*max(sum((x-y)**2 for y in D) for x in D)
vnorm=dim*coef
B=T**3*(c2/24+vnorm*c1/6)
# Leave 0.1% margin in ideal error; exact ceiling and exhaustive integer minimum.
margin=F(9,1000)-tail-T*materr;assert margin>0
r=1
while B/r**2>margin:r+=1
assert r==1 or B/(r-1)**2>margin
step=T/r; diag,const=diagonal(D,list(range(7)),step/2)
verify_diag(diag,[step*x/2 for x in D],list(range(dim)),const,n=7)
# |+>^7 -> |0>^7 -> |1>^7, clean AND in six work qubits, phase and uncompute.
pre=[('h',i) for i in range(7)]+[('x',i) for i in range(7)]
chain=[(0,1,7)]+[(k+5,k,k+6) for k in range(2,7)]
assert chain[-1][-1]==12
comp=[w for tri in chain for w in rccx_word(*tri)]
rankone=pre+comp+[('rz',12,-step*vnorm)]+inverse_word(comp)+pre[::-1]
seq=diag+rankone+diag
def write_loop(name,seq,n):
    with (P/name).open('w') as f:
        f.write(f'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[{n}] q;\n')
        f.write(f'for int k in [0:{r-1}] {{\n')
        for w in seq:
            op,k,*z=w
            if op=='cx':f.write(f'  cx q[{k}], q[{z[0]}];\n')
            elif op=='rz':a=F(z[0]);f.write(f'  rz({a.numerator}.0/{a.denominator}.0) q[{k}];\n')
            else:f.write(f'  {op} q[{k}];\n')
        f.write('}\n')
write_loop('contact_r06.qasm',seq,13)
# 2x7 physical grid; site 13 is an idle, restored bridge wire.
placement=list(range(13)); routed=route(seq,placement,7)
assert all((min(x[1],x[2]),max(x[1],x[2])) in grid(14,7) for x in routed if x[0]=='cx')
write_loop('contact_grid_r06.qasm',routed,14)
# numerical finite propagation test; compare ideal logical product, not hardware
M=np.diag(D)+float(coef)*np.ones((dim,dim));phase=np.exp(-.5j*float(step)*np.array(D));U=np.eye(dim)+(np.exp(-1j*float(step*vnorm))-1)*np.ones((dim,dim))/dim;U=phase[:,None]*U*phase[None,:]
err=float(np.linalg.norm(np.linalg.matrix_power(U,r)-expm(-1j*float(T)*M),2));assert err<float(B/r**2)+1e-10
ideal=tail+T*materr+B/r**2
G=r*len(seq); data={'model':'repulsive periodic point contact on relative coordinate, H=-d^2/dx^2+g delta_0; nonrelativistic','N':N,'cutoff_modes':[-N,N+1],'dimension':dim,'data_qubits':7,'clean_work_qubits':6,'g':str(g),'E':str(E),'T':str(T),'tail_form_bound':str(tail),'coefficient':str(coef),'coefficient_operator_error_upper':float(materr),'strang_steps':r,'strang_error_upper':float(B/r**2),'ideal_channel_error_upper':float(ideal),'ideal_channel_error_rational':str(ideal),'logical_gate_count':G,'grid_physical_qubits':14,'grid_edges':grid(14,7),'grid_logical_to_physical':placement,'grid_gate_count':r*len(routed),'grid_per_step':stats(routed,14),'grid_noise_budget_per_gate':float((eps-ideal)/(r*len(routed))),'per_step_counts':stats(seq,13),'noise_budget_per_gate':float((eps-ideal)/G),'numeric_finite_operator_error':err,'scope':'complete parameterized loop, ideal logical connectivity; no hardware, no arbitrary renormalized local QFT; state encoder and decoder ideal'}
(P/'r06_contact.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
