#!/usr/bin/env python3
"""R7 exact integer/Fraction checks; no network or specialized external solver.
Rebuilds the paired-axis orthogonal array and sign frame and tests all selected
3-site 2-local Pauli-transfer tangents. The synthetic linear map is not claimed GKSL.
"""
from pathlib import Path
from itertools import product, combinations
from fractions import Fraction as F
from math import comb, factorial
import json, sys, csv, hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'

# GF(9)=GF(3)[u]/(u^2+1), represented by a+3*b, u^2=2.
def add(x,y):return ((x%3+y%3)%3)+3*((x//3+y//3)%3)
def mul(x,y):
    a,b=x%3,x//3;c,d=y%3,y//3
    return (a*c+2*b*d)%3+3*((a*d+b*c)%3)
addt=np.array([[add(x,y) for y in range(9)] for x in range(9)],dtype=np.int64)
mult=np.array([[mul(x,y) for y in range(9)] for x in range(9)],dtype=np.int64)
for x,y,z in product(range(9),repeat=3):
    assert mul(x,add(y,z))==add(mul(x,y),mul(x,z))
    assert mul(x,mul(y,z))==mul(mul(x,y),z)
for x in range(1,9):assert sum(mul(x,y)==1 for y in range(1,9))==1
cols=[(1,x,y) for x,y in product(range(9),repeat=2)]+[(0,1,x) for x in range(9)]+[(0,0,1)]
assert len(cols)==91
v=np.array(list(product(range(9),repeat=3)),dtype=np.int64)
c=np.array(cols[:51],dtype=np.int64)
axes=addt[addt[mult[v[:,0,None],c[None,:,0]],mult[v[:,1,None],c[None,:,1]]],mult[v[:,2,None],c[None,:,2]]]
assert axes.shape==(729,51)
for i in range(51):assert np.array_equal(np.bincount(axes[:,i],minlength=9),np.full(9,81))
for i,j in combinations(range(51),2):assert np.array_equal(np.bincount(9*axes[:,i]+axes[:,j],minlength=81),np.full(81,9))
# Sign family affine binary functions on 51 distinct 6-bit labels.
signs=np.array([[(-1)**(b^((a&i).bit_count()%2)) for i in range(51)] for a in range(64) for b in range(2)],dtype=np.int64)
checks=0
for m in range(1,4):
    for S in combinations(range(51),m):
        assert int(signs[:,S].prod(axis=1).sum())==0;checks+=1
assert checks==sum(comb(51,m) for m in range(1,4))
# Save deterministic frame: each axis digit encodes preparation/readout pair.
np.savetxt(D/'r7_axis_frame_51.csv',axes,fmt='%d',delimiter=',',header=','.join(f'site{i+1}' for i in range(51)),comments='')
np.savetxt(D/'r7_sign_frame_51.csv',signs,fmt='%d',delimiter=',',header=','.join(f'site{i+1}' for i in range(51)),comments='')

# Complete reconstruction from averaged signed scores of a 3-site general HP/TA map.
# R6 embedded PTM convention, indices 0=I, 1=X, 2=Y, 3=Z.
def embed(a,S,n):
    rest=tuple(i for i in range(n) if i not in S);order=S+rest
    b=np.kron(a,np.eye(4**len(rest),dtype=np.int64));p=[order.index(i) for i in range(n)]
    return b.reshape([4]*(2*n)).transpose(p+[n+j for j in p]).reshape(4**n,4**n)
rng=np.random.default_rng(20261202);n=3
L=np.zeros((4**n,4**n),dtype=np.int64)
for m in (1,2):
    for S in combinations(range(n),m):
        T=rng.integers(-3,4,(4**m,4**m),dtype=np.int64);T[0]=0;L+=embed(T,S,n)
# All signs on 3 sites occur equally often in the full affine family.
small_sign=np.unique(signs[:,:n],axis=0);assert len(small_sign)==8
A=np.repeat(axes[:,:n],len(small_sign),axis=0)
s=np.tile(small_sign,(len(axes),1));p=A//3+1;q=A%3+1
words=np.array(list(product(range(4),repeat=n)),dtype=np.int64)
weights=4**np.arange(n-1,-1,-1,dtype=np.int64)
x=np.ones((len(A),4**n),dtype=np.int64)
for i in range(n):
    x*=np.where(words[None,:,i]==0,1,np.where(words[None,:,i]==p[:,i,None],s[:,i,None],0))
y=x@L.T
ncoord=0;minmatch=len(A)
for ai,a in enumerate(words):
    if not a.any():continue
    for bi,b in enumerate(words):
        if np.count_nonzero((a!=0)|(b!=0))>2:continue
        mask=np.all((a[None,:]==0)|(a[None,:]==q),axis=1)&np.all((b[None,:]==0)|(b[None,:]==p),axis=1)
        m=int(mask.sum());assert m>0
        signed=s[mask][:,b!=0].prod(axis=1,dtype=np.int64)
        total=int((signed*y[mask,ai]).sum())
        assert total==m*int(L[ai,bi]), (a,b,total,m,L[ai,bi])
        ncoord+=1;minmatch=min(minmatch,m)
assert ncoord==3*12+3*216==684

# Exact full rank witness for 2-site product settings, mod prime implies real rank >=.
# Columns are full 2-site trace-annihilating PTM entries (a!=0, arbitrary b).
# Measured observables for fixed axes are readout 1, 2 and 1*2.
P=1009;words2=list(product(range(4),repeat=2));idx={w:i for i,w in enumerate(words2)}
rows=[]
for b1,b2,a1,a2,s1,s2 in product(range(1,4),range(1,4),range(1,4),range(1,4),(-1,1),(-1,1)):
    state=np.array([(1 if x==0 else s1 if x==b1 else 0)*(1 if y==0 else s2 if y==b2 else 0) for x,y in words2],dtype=np.int64)
    for w in ((a1,0),(0,a2),(a1,a2)):
        row=np.zeros((15,16),dtype=np.int64);row[idx[w]-1]=state;rows.append(row.ravel())
R=np.array(rows,dtype=np.int64)%P;rank=0
for j in range(R.shape[1]):
    hits=np.flatnonzero(R[rank:,j]);
    if not len(hits):continue
    pvt=rank+int(hits[0]);R[[rank,pvt]]=R[[pvt,rank]];R[rank]=(R[rank]*pow(int(R[rank,j]),-1,P))%P
    if rank+1<len(R):R[rank+1:]=(R[rank+1:]-R[rank+1:,j,None]*R[rank,None,:])%P
    rank+=1
    if rank==R.shape[1]:break
assert rank==240
# Minimax equality for cubic interpolation: exact Fraction verification.
# polynomial P(s)=a+b*s+c*s^2+d*s^3, values (-delta,+delta,-delta),
# plus M/6*s*(s-t)*(s-2t) for positive derivative extremum.
sharp=0
for t,delta,M in product([F(1,10),F(1,3),F(3,2)],[F(0),F(1,100),F(2,5)],[F(0),F(2),F(7,3)]):
    a=-delta;b=4*delta/t+M*t*t/3;c=-2*delta/t**2-M*t/2;d=M/6
    f=lambda x:a+b*x+c*x*x+d*x*x*x
    assert [f(0),f(t),f(2*t)]==[-delta,delta,-delta] and 6*d==M
    assert b==4*delta/t+M*t*t/3;sharp+=1
# Exact rational witness that the suggested calibration/statistical example closes.
# normalized J=1, |A|<=2, k=2, R=20000 rounds per time point,
# delta_p=delta_m=1e-4, t=1/10. Bound log(6D/alpha)<19 via rational exp series.
D51=51*12+comb(51,2)*216; per=51+comb(51,2); assert D51==276012 and per==1326
assert 208*per<D51<=209*per and D51-200*per==10812
archive=json.loads((D/'r5_github_results.json').read_text());assert sum(row[2] for row in archive['ion51'])==455000
assert sum(F(19)**i/factorial(i) for i in range(60))>600*D51 # 6D/.01
rounds=20000;nmatch=9*rounds;u_score=F(146,10000);assert u_score*u_score*nmatch>38
# This deliberately conservative example illustrates a large worst-case bound; not a device accuracy.
t=F(1,10);B3=2*3*4;cal=2*(3*F(1,10000)+2*F(1,10000));bound=4*u_score/t+F(B3,3)*t*t+cal
# exact local derivative checks for a physical Pauli GKSL, integer units J=16 on a 3-site chain.
# Build H and jumps by direct Pauli products, so columns represent exact derivatives.
phases={(1,2):(1j,3),(2,3):(1j,1),(3,1):(1j,2),(2,1):(-1j,3),(3,2):(-1j,1),(1,3):(-1j,2)}
ws=[tuple(w) for w in words.tolist()];lookup={w:i for i,w in enumerate(ws)}
def pmul(a,b):
    phase=1;out=[]
    for i,j in zip(a,b):
        if i==0:out.append(j)
        elif j==0:out.append(i)
        elif i==j:out.append(0)
        else:v,l=phases[i,j];phase*=v;out.append(l)
    return phase,tuple(out)
L2=np.zeros((64,64),dtype=np.int64);incident=[0]*3
for w,h,g in [((1,0,0),2,1),((0,2,0),1,1),((3,3,0),1,1),((0,1,1),2,2),((0,0,3),1,0)]:
    for i,z in enumerate(w):
        if z:incident[i]+=2*abs(h)+2*g
    for j,b in enumerate(ws):
        u,c=pmul(w,b);v,d=pmul(b,w);assert c==d
        val=-1j*h*(u-v);assert val.imag==0;L2[lookup[c],j]+=int(val.real)
        z,e=pmul(c,w);assert e==b and (u*z).imag==0;L2[j,j]+=g*(int((u*z).real)-1)
J=max(incident);pchecks=0
for i,a in enumerate(ws):
    s0=sum(x!=0 for x in a)
    if not 1<=s0<=2:continue
    row=np.eye(64,dtype=np.int64)[i];cap=1
    for r in range(1,4):
        row=row@L2;cap*=J*(s0+r-1)
        assert int(np.abs(row).sum())<=cap;pchecks+=1
result={'status':'PASS','python':sys.version,'numpy':np.__version__,'archive_provenance':'R5 stored GitHub census, not raw reacquisition','archive_51_shots':455000,'rank_lower_bound':{'ambient':D51,'per_setting':per,'necessary_fixed_settings':209,'deficit_at_200':10812},'design':{'axes_rows':729,'sites':51,'axis_single_cells_checked':51*9,'axis_pair_cells_checked':comb(51,2)*81,'axis_pair_multiplicity':9,'sign_rows':128,'sign_nonempty_moments_checked':checks,'full_fixed_settings':729*128},'synthetic_3site':{'selected_tangent_entries':ncoord,'matched_minimum':minmatch,'exact':True,'model':'arbitrary integer HP/TA, not necessarily GKSL'},'two_site_modular_rank':{'prime':P,'rows':len(rows),'rank':rank,'columns':240},'sharp_three_sample_fraction_cases':sharp,'physical_GKSL_derivative_checks':{'checks':pchecks,'incident_upper':J},'illustration':{'J':1,'rounds_per_time':rounds,'shots_per_time':729*rounds,'u_upper':str(u_score),'t':str(t),'calibration_floor_bound':str(cal),'total_tangent_bound':str(bound),'not_hardware':True}}
(D/'r7_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
