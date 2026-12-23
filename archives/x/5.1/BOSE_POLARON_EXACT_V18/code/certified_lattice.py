#!/usr/bin/env python3
"""Nonperturbative N=2 boson + mobile impurity benchmark on Z_3^3.
P=0 Lee-Low-Pines fiber, hopping t_B=t_I=1, on-site U=3.
Impurity coupling g=36 times normalized 3D graph heat-kernel W(r).
Certified eigenvalue enclosures via rational Collatz-Wielandt on stoquastic H.
SciPy is a TRIAL GENERATOR and not part of the rational verifier.
"""
import json, math, os, sys
from decimal import Decimal, getcontext
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT=os.path.join(ROOT,'verification')
q=3
positions=[(a,b,c) for a in range(3) for b in range(3) for c in range(3)]
idx={p:i for i,p in enumerate(positions)}
K=len(positions)**2

def shifted(p, axis, s):
    t=list(p);t[axis]=(t[axis]+s)%q
    return tuple(t)

def wnum(p):
    n=sum(x!=0 for x in p)
    return 64//(4**n) # W(r)=n(r)/216, n=64,16,4,1

# Lexicographic basis (r_1,r_2); ground state automatically symmetric.
numeric_w=np.array([wnum(p) for p in positions],dtype=np.int64)
neighbor=[]
diag6_0=[];diag6_g=[]; poslist=[]
for i,r1 in enumerate(positions):
  for j,r2 in enumerate(positions):
    id0=27*i+j
    jumps=[]
    for axis in range(3):
      for s in (-1,1):
        jumps.append(27*idx[shifted(r1,axis,s)]+j)
        jumps.append(27*i+idx[shifted(r2,axis,s)])
        jumps.append(27*idx[shifted(r1,axis,-s)]+idx[shifted(r2,axis,-s)])
    assert len(jumps)==18 and len(set(jumps))==18
    neighbor.append(jumps)
    is_same = 1 if r1==r2 else 0
    d0=108+18*is_same
    diag6_0.append(d0)
    diag6_g.append(d0+wnum(r1)+wnum(r2))
    poslist.append((r1,r2))
neighbor=np.array(neighbor,dtype=np.int64)
diag6_0=np.array(diag6_0,dtype=np.int64)
diag6_g=np.array(diag6_g,dtype=np.int64)

def sparse_h(d6):
    rr=np.repeat(np.arange(K),18); cc=neighbor.ravel()
    data=np.full(K*18,-1,dtype=float)
    return coo_matrix((np.r_[data,d6/6],(np.r_[rr,np.arange(K)],np.r_[cc,np.arange(K)])),shape=(K,K)).tocsr()

# Exact integer Barta/Collatz-Wielandt certificate. For a finite stoquastic
# matrix H, positive v implies min(Hv/v)<=E0<=max(Hv/v).
def certify(d6, trial, label, digits=12):
    trial = np.abs(trial) # eigsh ground vector has constant sign
    trial=trial/np.linalg.norm(trial)
    ivec=[int(round(float(t)*10**15)) for t in trial]
    assert min(ivec)>0
    vals=[]
    for row in range(K):
        num = int(d6[row])*ivec[row] - 6*sum(ivec[int(j)] for j in neighbor[row])
        den = 6*ivec[row]
        vals.append(Fraction(num,den))
    low=min(vals); hi=max(vals)
    # exact outward rounding to printed decimal grid
    ten=10**digits
    lo_dec=Fraction((low.numerator*ten)//low.denominator,ten)
    hi_dec=Fraction(-((-hi.numerator*ten)//hi.denominator),ten)
    assert lo_dec <= low <= hi <= hi_dec
    return {
        'label':label,'basis_dim':K,'scale':10**15,'digits':digits,
        'lower':f'{lo_dec.numerator/lo_dec.denominator:.{digits}f}',
        'upper':f'{hi_dec.numerator/hi_dec.denominator:.{digits}f}',
        'exact_min_ratio':f'{low.numerator}/{low.denominator}',
        'exact_max_ratio':f'{hi.numerator}/{hi.denominator}',
        'width':float(hi-low),'trial_integer_sha256':__import__('hashlib').sha256('\n'.join(map(str,ivec)).encode()).hexdigest(),
        '_v':ivec,
        '_exact_l':low,'_exact_u':hi,
    }

h0=sparse_h(diag6_0); hg=sparse_h(diag6_g)
assert (h0-h0.T).nnz==0 and (hg-hg.T).nnz==0
val0,v0=eigsh(h0,k=2,which='SA',tol=1e-13,maxiter=10000)
valg,vg=eigsh(hg,k=7,which='SA',tol=1e-13,maxiter=10000)
assert np.min(val0)<np.max(val0) and np.all(np.diff(valg)>0)
v0=v0[:,0] * (1 if v0[0,0]>0 else -1)
vg=vg[:,0] * (1 if vg[0,0]>0 else -1)
a=certify(diag6_0,v0,'g=0',11)
b=certify(diag6_g,vg,'g=36',11)
shift_l = b['_exact_l']-a['_exact_u'];shift_u=b['_exact_u']-a['_exact_l']
print('N=2 interacting bosons on 3D lattice T3, q=3; scalar P=0 fiber, dim=',K)
print('E0',a['lower'],a['upper'],'width exact',a['width'])
print('Eg',b['lower'],b['upper'],'width exact',b['width'])
print('delta E within',float(shift_l),float(shift_u), '(rigorous)')
print('Universal 2g*minW=',36*2/216,'gN/V=',36*2/27)

# Spectral-response moments within P=0 fiber.
v0=v0/np.linalg.norm(v0);vg=vg/np.linalg.norm(vg)
Vdiag = (diag6_g-diag6_0).astype(float)/6 # equal g * (W(r1)+W(r2))
mu = float(v0 @ (Vdiag*v0))
B = Vdiag-mu
Kpsi = h0 @ (B*v0) - float(val0[0])*(B*v0)
mu2 = float(np.dot(B*v0,B*v0))
mu3 = float(np.sum(v0*v0*B**3)+np.dot(B*v0,Kpsi))
mu4 = float(np.sum(v0*v0*B**4)+np.dot(Kpsi,Kpsi)+2*np.dot(B**2*v0,Kpsi))
# Cross-check using spectral moments (H_g-E0) generated without ansatz
vm=v0.copy(); raw=[]
for order in range(1,5):
    vm=hg @ vm - float(val0[0])*vm
    raw.append(float(v0@vm))
from math import comb
cent=[]
for order in range(1,5):
    cent.append(sum(comb(order,j)*(-mu)**(order-j)*(raw[j-1] if j else 1.0) for j in range(order+1)))
assert abs(mu-36*2/27)<1e-10
assert abs(mu2-cent[1])<1e-9
assert abs(mu3-cent[2])<1e-8
assert abs(mu4-cent[3])<1e-7
residue=float((v0@vg)**2)
lines=[]
for i in range(min(len(valg),7)):
    vv=vg if i==0 else None
    # actual eigenvectors of hg from eigsh stored as columns in vg_full below
    pass
print('first four centered RF moments',mu,mu2,mu3,mu4)
print('finite lattice quasiparticle ground line weight (approx, NOT certified)',residue)

# exact rational certificate vectors, run standard-library-only verifier later
for c in [a,b]:
    with open(os.path.join(OUT,'trial_'+c['label'].replace('=','')+'.txt'),'w') as f:
        f.write('\n'.join(map(str,c['_v']))+'\n')
for c in [a,b]:
    for k in ['_v','_exact_l','_exact_u']:
        del c[k]
result={'schema':'BOSE_POLARON_LATTICE_V4','site_torus_size':3,'spatial_dimension':3,'bosons':2,'impurity_count':1,'translation_fiber':'P=0',
 'onsite_bose_repulsion_U':3,'impurity_coupling_g':36,'boson_hopping':1,'impurity_hopping':1,
 'heat_kernel_numerator_per_coordinate':'(4,1,1)/6',
 'certificate_method':'integer trial vectors; rational Collatz-Wielandt on stoquastic matrix',
 'energy_certificates':[a,b],'shift_low_numeric':float(shift_l),'shift_high_numeric':float(shift_u),
 'moments_numeric_not_certified': {'mu1':mu,'mu2':mu2,'mu3':mu3,'mu4':mu4,'Zground':residue,'excited_energies':valg.tolist()},
 'num_check_max_error':max(abs(mu2-cent[1]),abs(mu3-cent[2]),abs(mu4-cent[3])),}
with open(os.path.join(OUT,'LATTICE_BARTA_SUMMARY.json'),'w') as f:json.dump(result,f,indent=2)
